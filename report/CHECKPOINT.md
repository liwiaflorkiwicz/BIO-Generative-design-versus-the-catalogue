# Generative design versus the catalogue

### Checkpoint summary, CDK2

Our question is whether a generative model proposes better molecules than
simply screening a catalogue of purchasable compounds with the same scoring
function. We work on CDK2 (cyclin-dependent kinase 2, UniProt P24941, ChEMBL
CHEMBL301). Everything runs locally on one laptop with 8 CPU cores and no
GPU. The pipeline is finished from data curation through to the final
comparison.

## The ChEMBL dataset and the scoring function

We started from a ChEMBL export for CDK2 containing 3,692 measured
bioactivities. Not all of these are usable, so we filtered them down in
steps. We kept only binding assays (type B), only measurements against the
single protein rather than cell-based readouts, and only values reported in
nM. We removed rows that ChEMBL flags with a data validity comment, molecules
containing unusual elements, and anything outside a molecular weight range of
150 to 800. Finally we merged duplicate structures by taking the median of
their measurements. That left 1,767 compounds with pIC50 values between 3.92
and 9.52, median 6.60.

One filter mattered more than the rest. ChEMBL records some measurements as
censored, written as ">1000 nM" rather than an exact number. This means the
compound was tested and found inactive, and the experiment could not say how
inactive. There were 701 such rows. An earlier version of this project
converted ">1000 nM" into a pIC50 of 6.0 and trained on it, which quietly
turns inactive compounds into moderately active ones. We removed them
instead. Doing so moved the median of the dataset from 6.08 to 6.60.

On these 1,767 compounds we trained a Random Forest on ECFP4 fingerprints
(radius 2, 2048 bits). We also fit a model that always predicts the mean, as
a floor to check the real model is doing something. Both were evaluated with
scaffold-grouped cross-validation, 5 folds repeated 3 times, so that no
Bemis-Murcko scaffold appears in both the training and the test half. Without
this, closely related analogues end up on both sides of the split and the
scores look better than they are.

| model | R² | RMSE | Spearman |
|---|---|---|---|
| mean prediction | -0.013 ± 0.017 | 1.165 ± 0.046 | - |
| Random Forest | 0.493 ± 0.051 | 0.824 ± 0.059 | 0.717 ± 0.042 |

An RMSE of 0.82 log units is normal for a fingerprint model on ChEMBL data
collected across many laboratories, where variation between labs alone is
around 0.5 log units.

We chose a single Random Forest rather than comparing many model families.
Which regressor performs best is not what this project is asking, and the two
arms are the comparison the assignment calls for. The forest also gives us
something useful for free: the spread of predictions across its trees is a
per-molecule uncertainty estimate, and we need one later. We checked that
this uncertainty is meaningful. Its nominal 95% interval covers 92.8% of
cases, so we apply a correction factor of 1.10 to make it honest. We also
measured how the error grows with distance from the training data: mean
absolute error is 0.54 for molecules with Tanimoto similarity above 0.6 to
the training set, but 0.99 for molecules below 0.3.

Once trained, this model was frozen and saved. Both arms are scored by this
same file, and it is never retrained afterwards.

## Why we kept a set of known inactives

The 701 censored rows we removed were not thrown away. We kept 612 of them,
those measured at 1000 nM or weaker, as a separate holdout set. These
compounds never enter training.

The reason is that we need some way to check how trustworthy our scoring
function is before we let a generative model optimise against it. A model
trained only on active compounds has never seen what inactivity looks like,
and it has no obvious way to recognise it. The holdout set lets us test this
directly, because we know these compounds do not work.

The result was clear. The model predicts a mean pIC50 of 5.96 for them, while
their measured upper bound averages 4.84. In other words it scores 99.7% of
them as more potent than the experiment says they can possibly be. It
overestimates inactive compounds by roughly 1.1 log units. It is not
completely fooled, since only 3.9% are predicted as genuinely potent, but the
gap is real and measurable.

This matters for the rest of the project. A generative model that optimises
this scoring function is free to search exactly in this blind spot, and we
would not notice from the scores alone. Having the holdout set means we can
say how large the blind spot is rather than just suspecting it exists.

## The catalogue arm

The catalogue arm is the simple baseline: take a large set of molecules that
can be bought, score them all, and keep the best.

We used ZINC20, which splits its library into files organised by molecular
weight and logP. Each file is named with letter codes. We initially guessed
what the letters meant and got it wrong by about one step on logP, which gave
us a library capped at logP 3.0 while our training compounds go up to 5.4.
Since kinase inhibitors tend to be fairly lipophilic, that would have given
the catalogue a worse starting position than it deserves. We corrected this
by downloading some files and measuring their actual properties, then
selecting a grid of 8 molecular weight bins by 7 logP bins, 56 files in
total. The resulting library covers the same property range as our training
compounds reasonably well.

That gave 1,520,023 purchasable molecules. We took a random sample of 120,000
of them (with a fixed seed so it can be repeated), standardised them exactly
as we standardised the training data, and removed duplicates, leaving 116,801
unique structures. Of these we scored 30,000 with the frozen model, which was
later reduced to 16,197 to match the generative arm. 95.8% passed our
medicinal chemistry filters. Six molecules were already in the QSAR training
set and were removed, since neither arm is allowed to propose a compound the
scoring function was trained on. From what remained we took the best 50, with
a limit of 3 molecules per scaffold so that one chemical series cannot fill
the whole list.

## The generative arm

For generation we used ChemGPT-19M, a pretrained language model that writes
molecules as SELFIES strings. We did not train it from scratch. It comes
pretrained on 10 million PubChem molecules, and we fine-tuned it on the 706
compounds in our dataset with pIC50 of 7.0 or better, for 10 epochs, which
took 14 minutes.

Before trusting any of this we ran several checks, because an earlier attempt
at this project failed silently here. ChemGPT's vocabulary uses an older
version of the SELFIES format, and newer versions of the library spell the
same chemical tokens differently. The tokenizer does not complain about
unrecognised tokens; it quietly breaks them into fragments. The model then
appears to work while producing nonsense. We pinned the correct library
version and now check that every token is recognised, that molecules survive
a round trip through SELFIES unchanged, and that the pretrained model
produces valid molecules before any fine-tuning. All of these passed, with
500 out of 500 sampled molecules valid.

### Hill climbing

Fine-tuning alone only teaches the model what CDK2 actives look like. It does
not make the model try to score well, so it does not test our actual
question. For that we need the generator to optimise against the scoring
function, and we used hill climbing to do it.

Hill climbing works in rounds. In each round we ask the model for 3,000
molecules, score all of them with the frozen Random Forest, keep the best 20%
by predicted potency, and fine-tune the model for one more epoch on just
those. The idea is that the model gradually shifts towards producing
molecules like the ones that scored well. We ran 10 rounds, which took 73
minutes in total.

It is a simple method, and we chose it for that reason. More sophisticated
approaches such as reinforcement learning exist, but hill climbing is easy to
explain, easy to check, and sufficient to apply real optimisation pressure to
the scoring function, which is what we wanted to study.

One consequence of the design is worth noting. Molecules that the model has
already proposed cost nothing to score again, because we only score new ones.
As the model started repeating itself, it used up its budget more slowly, and
it finished having spent only 16,197 of the 30,000 scoring calls it was
allowed. Since the two arms must spend the same budget for the comparison to
be fair, we reduced the catalogue arm to the same 16,197 calls and reselected
its top 50 from that smaller sample.

## Docking

Both arms were optimised or ranked using the same QSAR model, so we cannot
use that model to decide which arm won. We use docking instead, which neither
arm had access to.

We first had to check that docking works here at all. We took four CDK2
crystal structures and tried to reproduce each one's own ligand position by
docking it back in. Only 1DI8 managed this reliably, matching the
crystal structure within 1.00 to 1.34 Å across six random seeds. Interestingly
1H00, which is the structure DUD-E uses for CDK2 and which we originally
picked, failed every attempt at 6.3 to 6.8 Å.

We then docked the 50 molecules from each arm. We also docked 20 of the most
potent compounds in our dataset and 20 of the known inactives from the
holdout set, so that we would have an idea of what good and bad docking
scores look like for this protein.

## Results

The generative model scores higher on the QSAR than the catalogue, by a clear
margin, and it also scores slightly better on docking.

| | catalogue | generative |
|---|---|---|
| predicted pIC50 | 7.10 | 8.22 |
| docking score (kcal/mol) | -8.46 | -8.93 |
| QED (drug-likeness) | 0.749 | 0.504 |
| SA score (ease of synthesis) | 2.66 | 3.10 |
| similarity to training set | 0.294 | 0.709 |
| different scaffolds out of 50 | 50 | 28 |
| passed medicinal chemistry filters | 95.8% | 37.8% |
| molecules that could not be built in 3D | 0 | 3 |

The docking difference is statistically significant (p = 0.0085) but the
effect size is small (Cliff's delta 0.31).

Looking at what happened during the 10 rounds of hill climbing is more
informative than the final numbers:

| round | new molecules | mean predicted | best predicted | similarity to training |
|---|---|---|---|---|
| 1 | 2,234 | 6.68 | 8.47 | 0.393 |
| 5 | 1,432 | 7.55 | 8.50 | 0.506 |
| 10 | 439 | 8.33 | 8.41 | 0.724 |

The average score rises steadily, which looks like successful optimisation.
But the best molecule found does not improve at all. The model found an 8.47
in the very first round and never beat it. What actually changed is that more
and more of its output clusters near that ceiling. At the same time the
number of new molecules per round dropped by 80%, so by round 10 the model
was mostly repeating itself, and its output drifted closer and closer to the
compounds it was fine-tuned on.

Separately, 193 of the 16,390 molecules it generated were exact copies of
compounds in the QSAR training set, 182 of them from the 706 it was
fine-tuned on. That is about a quarter of the fine-tuning set reproduced
verbatim, so the model has memorised a fair part of it. These were removed
before scoring, which is why the budget came to 16,197 rather than 16,390,
and none of them could reach the top 50. They appear almost entirely in round
1 (167 of them) and stop after round 4, so they tell us about the fine-tuning
rather than about the optimisation.

Finally, the control compounds:

| | mean docking score |
|---|---|
| 20 known actives | -9.381 |
| 20 known inactives | -9.249 |

These two groups are not meaningfully different (p = 0.935). Docking cannot
tell apart compounds that inhibit CDK2 from compounds that were tested and
found not to.

## Discussion

On the surface the generative model won. It produced molecules with higher
predicted potency and marginally better docking scores. We do not think this
conclusion holds.

The problem is the control. The difference between real actives and real
inactives in our docking setup is 0.13 kcal/mol and not statistically
significant, while the difference between the two arms is 0.46. The gap
between the arms is larger than the gap between compounds that work and
compounds that do not. A measurement cannot distinguish two things more
finely than it can distinguish the thing it is supposed to measure, so we
cannot claim the generated molecules bind better. All we can say is that Vina
gives them slightly better numbers. Both arms in fact score worse than both
control groups, which fits the usual explanation that docking scores track
molecular size and lipophilicity more than actual activity, and our ChEMBL
control compounds are larger than typical catalogue molecules.

The hill climbing results point the same way. The optimisation never found a
better molecule than it had after one round. It mostly learned to produce
more copies of what the scoring function already liked, and it paid for that
with diversity and novelty: new molecules per round fell by 80% and average
similarity to the training compounds rose from 0.393 to 0.724. Those two
measurements are what the convergence claim rests on. The 193 memorised
compounds are a separate point about the fine-tuning, since they nearly all
appear in round 1, before optimisation had done anything.

The three molecules that could not be built in 3D are a small but concrete
illustration. All three share the same core, in which a three-atom bridge
spans two benzene carbons that are too far apart for it, producing a
structure that is valid as a SMILES string but cannot physically exist. The
QSAR scored them well because ECFP4 fingerprints describe which atoms are
connected to which, and contain no information about whether the resulting
shape is possible. The catalogue could not produce this kind of error,
because its molecules are real compounds someone can ship.

Everything we can actually verify favours the catalogue. Its top 50 is more
drug-like, easier to synthesise, contains 50 different scaffolds against 28,
is far less similar to the training data, and can be ordered today.

There is one point that works against our own conclusion and we should say
it. Only 38% of the catalogue's top 50 falls inside the applicability domain
of the QSAR, compared with 100% of the generated molecules. The generator
optimised itself into the region where the model is confident, which is
partly why its predicted scores are so much higher. But that also means the
catalogue's predicted scores are the less reliable ones, so the QSAR
comparison between the arms does not really tell us much in either direction.

Our answer at this stage is that the generative model does not demonstrably
propose better molecules than catalogue screening. The project brief
describes the catalogue as the baseline that is cheap and often wins, and on
this target that is what happened.

## Status

All stages run from committed code and write their numbers to files, so
nothing in this document was typed by hand. The environment is pinned and
seeds are fixed. Curation, the QSAR model, both arms, docking and the
comparison are all complete, along with the full report and a notebook.

The one thing we may still do is try a second scoring function for docking
(Vinardo), tested against the same criterion we set in advance: it has to
separate the known actives from the known inactives. We would choose it on
that control only, never on which arm it favours.
