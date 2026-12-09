# Generative design versus the catalogue

**Does a generative model propose better molecules than simply screening a
catalogue with the same scoring function?**

Target: **CDK2** (cyclin-dependent kinase 2, UniProt P24941, ChEMBL CHEMBL301)
Course: Bioinformatics, DEI 2026/27
All results produced on one CPU-only laptop (Ryzen 7 5700U, 8 cores, 15.3 GB).

---

## Summary

We built two arms that compete under identical conditions — the same frozen
scoring function, the same budget of 16,197 scoring calls, the same filters,
the same Top-50 selection rule — and judged them by molecular docking, which
neither arm could optimise against.

**The generative model wins on the surrogate it optimised and loses on
everything that can be independently verified.**

| | catalogue (Arm A) | generative (Arm B) |
|---|---|---|
| QSAR predicted pIC50 | 7.10 | **8.22** |
| Vina affinity (kcal/mol) | −8.46 | **−8.93** |
| QED | **0.749** | 0.504 |
| synthetic accessibility | **2.66** | 3.10 |
| similarity to training set | **0.294** | 0.709 |
| distinct scaffolds (of 50) | **50** | 28 |
| molecules that cannot exist in 3D | **0** | **3** |

Critically, **the docking judge failed its own validation**: it could not
separate 20 known CDK2 actives from 20 known CDK2 inactives (p = 0.935). The
generative arm's docking advantage therefore cannot be read as better
binding. On every criterion that remains interpretable, the catalogue
baseline is better.

**Answer: no — not demonstrably.**

---

## 1. Introduction

Generative models for molecular design are usually evaluated by generating
molecules and scoring them. That procedure has a structural weakness: if the
scoring function is also the optimisation target, a high score may measure
the generator's ability to exploit the scorer rather than to design good
molecules.

This project tests the generative approach against the cheapest possible
alternative — enumerating a purchasable catalogue and ranking it with the
same function — under three conditions that make the comparison meaningful:

1. **The same scoring function**, frozen before either arm runs.
2. **The same budget**, counted explicitly as scoring-function calls.
3. **A verdict from an independent method** (docking), never from the
   optimised objective.

The third condition is what most comparisons omit, and it is where the
interesting result came from.

---

## 2. Data and curation

Source: ChEMBL export for CHEMBL301, 3,692 rows.

| filter | rows after |
|---|---|
| raw export | 3,692 |
| binding assay (type B) | 3,650 |
| single-protein format | 3,226 |
| units nM | 3,141 |
| **exact measurement (`=`)** | **2,440** |
| no validity warning | 2,435 |
| organic elements only | 2,419 |
| MW 150–800 | 2,410 |
| deduplicate by structure | **1,767** |

Final dataset: **1,767 compounds**, pIC50 3.92–9.52, median 6.60
(Q1 5.70, Q3 7.51). 411 compounds had replicate measurements; the median
spread between replicates was 0.00 log units.

### Censored measurements

The single most consequential curation decision was dropping **701 censored
rows** (`Standard Relation` of `>` or `>=`). A measurement of ">1000 nM"
means *"inactive, we could not measure how inactive"*. Treating it as a hard
pIC50 of 6.0 — as a first attempt at this project did — converts inactive
compounds into moderately active training labels. Removing them moved the
dataset median from 6.08 to 6.60.

Those censored rows were not discarded. **612 of them (≥1000 nM) were kept as
a held-out known-inactives set**, never trained on, and used in Section 3 to
measure how exploitable the scoring function is. This turned out to be one of
the most informative pieces of the project.

### Stereochemistry

Stereochemistry and isotopes were stripped from every molecule in every arm.
This is forced by the generator: ChemGPT's vocabulary contains **no
stereochemical tokens at all**. Keeping stereochemistry in the catalogue
while the generator could not express it would make the arms incomparable.

This is a genuine loss — enantiomers differ in potency, sometimes by orders
of magnitude — and is carried as a limitation throughout.

---

## 3. The scoring function

**Random Forest** (500 trees, `max_features=0.3`, `min_samples_leaf=2`) on
**ECFP4** fingerprints (radius 2, 2048 bits), against a mean-prediction
floor.

Deliberately one model, not a model-selection study: which regressor wins is
not this project's question, and the brief's "compare at least two methods"
is satisfied by the two arms. The forest was chosen for a specific reason —
**the spread across its trees is a free per-molecule uncertainty estimate**,
and the entire exploitation analysis depends on having one.

### Accuracy

Repeated **scaffold-grouped** cross-validation, 5 folds × 3 repeats. No
Bemis-Murcko scaffold appears in both training and test, so analogue series
cannot leak across the split.

| | R² | RMSE | Spearman ρ |
|---|---|---|---|
| mean baseline | −0.013 ± 0.017 | 1.165 ± 0.046 | — |
| **Random Forest** | **0.493 ± 0.051** | **0.824 ± 0.059** | **0.717 ± 0.042** |

An RMSE of 0.82 log units is ordinary for a fingerprint QSAR on multi-source
ChEMBL IC50 data, where inter-laboratory variation alone is ≈0.5 log units.

The model's characteristic weakness is visible in its predictions: they span
roughly 5–8 while measurements span 4–9.5. **It compresses toward its
training mean**, ranking compounds reasonably (ρ = 0.72) while understating
how good the best are and how bad the worst are.

### Uncertainty is calibrated

| predicted sd | observed RMSE |
|---|---|
| 0.432 | 0.549 |
| 0.623 | 0.643 |
| 0.764 | 0.726 |
| 0.900 | 0.979 |
| 1.068 | 1.077 |

Nearly monotonic, with magnitudes that match. The nominal 95% interval covers
92.8%; the factor making it honest is **1.102**, which is applied downstream
rather than merely noted.

### Applicability domain

| Tanimoto to training set | n | MAE |
|---|---|---|
| 0.60–1.00 | 1146 | 0.542 |
| 0.45–0.60 | 346 | 0.689 |
| 0.30–0.45 | 184 | 0.944 |
| **< 0.30** | 91 | **0.990** |

Error nearly doubles for molecules unlike anything in training — the regime a
generative model can wander into at will.

### How exploitable is it?

The 612 held-out known inactives, never seen in training:

| | |
|---|---|
| mean predicted pIC50 | **5.96** |
| mean measured upper bound | **4.84** |
| **predicted above their own measured bound** | **99.7%** |
| predicted as potent (>7.0) | 3.9% |

**The model cannot recognise an inactive compound.** Trained only on actives,
it collapses toward its training mean of 6.60 and overestimates inactives by
≈1.1 log units. It is not trivially gameable — only 3.9% are called potent —
but the gap is real and measured, and it is precisely what a generator
optimising this function can walk into.

---

## 4. Arm A — the catalogue

ZINC20 2D tranches from `files.docking.org`, restricted to drug-like,
purchasable chemistry.

The tranche bin letters were **decoded empirically** rather than taken from
documentation, after an initial guess proved wrong by about one step on logP
and capped the library at cLogP 3.0 while the training actives reach 5.4.
Since kinase inhibitors are typically lipophilic, that would have handed the
contest to the generative arm before it started. The corrected grid is
**8 MW bins × 7 logP bins = 56 tranches**.

| | p5 | median | p95 |
|---|---|---|---|
| catalogue MW | 309 | 363 | 475 |
| training MW | 279 | 417 | 550 |
| catalogue cLogP | 1.33 | 2.91 | 4.59 |
| training cLogP | 1.4 | 3.6 | 5.4 |

```
1,520,023  molecules available
  120,000  sampled uniformly at random (seed 42)
  116,801  unique after standardisation
   30,000  scored, later cut to 16,197 for budget matching
   28,738  passed med-chem filters (95.8%)
       50  Top 50 under a 3-per-scaffold cap
```

Six molecules already present in the QSAR training set were removed: neither
arm may propose a molecule the scoring function was trained on.

---

## 5. Arm B — the generative model

`ncfrey/ChemGPT-19M` (GPT-Neo, 24 layers, hidden 256, 684-token vocabulary),
pretrained on PubChem10M as SELFIES.

### The silent failure that had to be fixed first

ChemGPT's vocabulary uses the **SELFIES v1.0** alphabet (`[Branch1_1]`,
`[O-expl]`, `[Expl=Ring1]`). Version 2.x renamed all of these. Because the
tokenizer is **WordPiece over SELFIES tokens**, an unrecognised token is not
flagged as unknown and does not raise — it is silently shredded into subword
fragments. Calling `resize_token_embeddings()` then assigns random vectors to
core grammar tokens, destroying the pretrained chemistry while the pipeline
runs to completion and reports confident nonsense.

The fix: pin `selfies==1.0.4`, strip stereochemistry, never resize
embeddings, and tokenise by **explicit vocabulary lookup** so an unknown
token is a hard error.

### Validation gates

| gate | result |
|---|---|
| vocabulary | 706 molecules, **0 unknown tokens** |
| round-trip | **706/706 = 100%** lossless |
| validity, pretrained model | **500/500 = 100%** |
| validity, fine-tuned model | **500/500 = 100%** |
| distribution shift | Tanimoto to actives 0.165 → 0.483, p = 1.2 × 10⁻¹⁰⁴ |
| novelty (diagnostic) | 83.2% |

The pretrained-validity gate is the cheap check that would have caught the
original bug in five minutes: a correctly wired ChemGPT makes real molecules
unaided.

### Fine-tuning and optimisation

706 actives (pIC50 ≥ 7.0), 10 epochs, 230 steps, 14 minutes; loss 1.49 → 0.26.

Then ten rounds of hill-climbing against the frozen QSAR: sample 3,000 →
score → keep the top 20% → retrain.

| round | new molecules | mean pred | **max pred** | Tanimoto to train |
|---|---|---|---|---|
| 1 | 2234 | 6.68 | **8.47** | 0.393 |
| 3 | 2504 | 7.01 | 8.41 | 0.376 |
| 6 | 1864 | 8.02 | 8.48 | 0.620 |
| 8 | 1497 | 8.24 | 8.41 | 0.705 |
| 10 | **439** | **8.33** | **8.41** | **0.724** |

Validity stayed at 100.0% throughout. Three things happen simultaneously, and
together they are the central finding of this project:

**The mean rises; the maximum does not.** Mean predicted potency climbs from
6.68 to 8.33, but the best molecule found was **8.47 in round 1** and 8.41 in
round 10. The optimiser **never found a better molecule**. It reached the
QSAR's ceiling immediately and spent nine rounds producing more molecules
that sit at it. What looks like optimisation is concentration, not discovery.

**Novelty is traded for score.** Similarity to the training set rises from
0.39 to 0.72 in lockstep with the mean. The generator walks back toward the
actives it was fine-tuned on, because that is where the surrogate pays.

**Diversity collapses.** New molecules per 3,000 sampled falls from 2,234 to
439 — an 80% drop. By round 10 the model re-proposes known output five times
out of six.

### Memorisation of the fine-tuning set

Separately from the trajectory above, **193 of the 16,390 molecules generated
were exact copies of QSAR training compounds**, 182 of them from the 706 used
for fine-tuning. That is **25.8% of the fine-tuning set reproduced
verbatim**, and it is why the budget is 16,197 rather than 16,390: molecules
already in the training set are removed before scoring, so none could reach
the Top 50.

Their timing matters for how they may be read:

| round | new molecules | exact training compounds | rate |
|---|---|---|---|
| 1 | 2,234 | 167 | 7.48% |
| 2 | 2,500 | 18 | 0.72% |
| 3 | 2,504 | 6 | 0.24% |
| 4 | 1,700 | 2 | 0.12% |
| 5–10 | 7,452 | 0 | 0% |

The duplicates are concentrated in round 1 and stop entirely after round 4,
i.e. **before optimisation had done much of anything**. They therefore
measure how much of its training set the *fine-tuned* model has memorised —
a real and quotable finding — but they are **not** evidence that optimisation
drove the model back onto its training data. That claim rests on the two
measurements above: similarity rising 0.393 → 0.724 and novel output falling
80%.

One caveat: each molecule is recorded once, in the round it first appeared,
so a training compound re-emitted later is not counted again. The table shows
when duplicates were first produced and cannot rule out later repetition.

Computed by `scripts/analyse_memorisation.py` into
`results/04_memorisation.json`.

A free control falls out of the design: round 1 was sampled before any
optimisation pressure, i.e. the **fine-tuned-only** model. Its Top 50
averages 8.015 predicted pIC50 at similarity 0.678, against the optimised
arm's 8.220 at 0.709. **Nine rounds of optimisation bought +0.2 log units of
predicted potency and cost 80% of the diversity.**

### Budget matching

The collapse meant Arm B could spend only **16,197 of its 30,000** scoring
calls, since re-proposed molecules cost nothing to score. Comparing a
30,000-call catalogue with a 16,197-call generator would confound the arms
with their budgets, so Arm A was cut to Arm B's actual spend over a seeded
subset and its Top 50 re-derived. Its mean predicted pIC50 moved 7.205 →
7.104 and 25 of its 50 molecules survived the cut; the headline gap was
unaffected.

---

## 6. Docking

### Receptor selection

Four CDK2 co-crystal structures were tested by **re-docking the native
ligand** — the only honest way to choose. Each seed varied both the input
conformer and Vina's search.

| structure | seeds passing < 2.0 Å | range |
|---|---|---|
| 1H00 / FAP | **0/4** | 6.28–6.84 Å |
| 1KE7 / LS3 | 1/4 | 1.93–6.57 Å |
| 1OIT / HDT | 2/4 | 0.97–2.80 Å |
| **1DI8 / DTQ** | **3/4** | 1.00–3.62 Å |

1H00 — DUD-E's choice for CDK2 and our original default — **fails every
seed**. 1DI8 was confirmed at exhaustiveness 64: **6/6 seeds, 1.00–1.34 Å**,
which is why 64 rather than Vina's default 8 is the production setting.

PDBFixer repair is mandatory: Meeko's `--allow_bad_res` would silently delete
Glu12 (4.2 Å from the ligand) and Lys9 (5.8 Å) from the pocket wall, and
Lys89 (2.1 Å) and Asp145 (2.9 Å, the catalytic DFG aspartate) carry alternate
locations.

### Production run

140 ligands, exhaustiveness 64, 208 minutes. Redock control **1.00 Å**.

| group | docked | mean | best |
|---|---|---|---|
| catalogue | **50/50** | −8.463 | −10.71 |
| generative | **47/50** | −8.926 | −10.74 |
| known actives | 20/20 | −9.381 | −11.95 |
| known inactives | 20/20 | −9.249 | −10.76 |

### Three molecules that cannot exist

Three generative molecules failed 3D embedding, all sharing one core:

```
CC(C)COC(=O)c1cc2ccc1NC(=O)C2=CNc1ccc(S(N)(=O)=O)cc1
CC(C)CC(C)OC(=O)c1cc2ccc1NC(=O)C2=CNc1ccc(S(N)(=O)=O)cc1
CC(C)CC(=O)c1cc2ccc1NC(=O)C2=CNc1ccc(S(N)(=O)=O)cc1
```

`c1cc2ccc1NC(=O)C2=` places a three-atom bridge across two non-adjacent
benzene carbons: a severely strained bridged aromatic that RDKit's ETKDG
cannot embed. These are **valid SMILES for molecules that cannot exist in
three dimensions**. The QSAR scored them highly because ECFP4 encodes 2D
connectivity and knows nothing about geometry.

The catalogue lost none — its molecules are purchasable compounds that
physically exist. That all three failures share one scaffold also fits the
mode collapse measured above.

---

## 7. Results

### 7.1 The judge failed its own validation

| | mean | best |
|---|---|---|
| known actives (n=20) | **−9.381** | −11.95 |
| known inactives (n=20) | **−9.249** | −10.76 |

**p = 0.935, Cliff's delta = +0.018 (negligible).**

Docking cannot distinguish compounds that inhibit CDK2 from compounds
measured as inactive against CDK2.

The governing consequence: **the active/inactive gap is 0.13 kcal/mol and not
significant, while the gap between the arms is 0.46 kcal/mol.** The
difference between molecules that work and molecules that do not is *smaller
than the difference between the arms*. No docking gap in this study can be
interpreted as a difference in binding.

This is not an anomaly. Docking's "scoring power" — ranking actives above
property-matched inactives — is its weakest documented ability, distinct from
its "pose prediction" power, which our redock control confirmed at 1.00 Å.
The setup is sound; the scoring function simply does not resolve activity on
this target.

### 7.2 Head-to-head

Difference **−0.46 kcal/mol** in favour of the generative arm, 95% CI
[−0.79, −0.14], **p = 0.0085**, Cliff's delta +0.31 (small).

Statistically significant, small, and — given 7.1 — **not interpretable as
potency**. The defensible statement is *"Vina scores Arm B's molecules
slightly better"*, not *"Arm B's molecules bind better"*.

Both arms dock **worse than both controls**:

| comparison | difference | p | Cliff's delta |
|---|---|---|---|
| generative vs known actives | +0.46 | 0.067 | −0.28 (small) |
| generative vs known inactives | +0.32 | 0.100 | −0.26 (small) |
| catalogue vs known actives | +0.92 | 0.0003 | −0.56 (large) |
| catalogue vs known inactives | +0.79 | 0.0009 | −0.51 (large) |

The catalogue is significantly worse than even the known *inactives*. This
fits the diagnosis: Vina rewards size and lipophilicity, and ChEMBL compounds
— active or not — are larger and greasier than screening-library stock.

### 7.3 Surrogate exploitation

```
Arm B advantage on the QSAR it optimised:   +1.12 log units
Arm B advantage on docking:                 +0.46 kcal/mol

Spearman(QSAR, docking)    catalogue:  -0.031
                           generative: +0.277
```

Within the catalogue arm the QSAR score has **no relationship whatsoever**
with docking. The surrogate and the physics-based method are essentially
uncorrelated — a deeper problem than 7.1 alone: it is not only that docking
cannot rank actives, but that the two scoring functions do not measure the
same property.

### 7.4 Multi-criteria profile

| | catalogue | generative |
|---|---|---|
| QSAR predicted pIC50 | 7.104 | **8.220** |
| Vina affinity | −8.463 | **−8.926** |
| QED | **0.749** | 0.504 |
| SA score | **2.66** | 3.10 |
| similarity to training | **0.294** | 0.709 |
| scaffold diversity | **50/50** | 28/50 |
| fraction in applicability domain | 0.38 | **1.00** |
| failed 3D embedding | **0** | **3** |

![Comparison](../results/06_comparison.png)

---

## 8. Discussion

**The generative model did not propose better molecules.** It proposed
molecules that score better on the function it was optimising, which is a
different and much weaker claim.

Three lines of evidence support this:

1. **The optimiser never improved its best molecule.** Round 1 produced an
   8.47; round 10 produced an 8.41. It found the surrogate's ceiling
   immediately. All subsequent "improvement" is the *mean* rising as
   diversity collapses: an 80% fall in novel output, and mean similarity to
   the training set climbing from 0.393 to 0.724.
2. **Its advantage does not survive an independent method.** +1.12 log units
   on the QSAR becomes +0.46 kcal/mol on docking, and that residual cannot be
   trusted because the judge fails its control.
3. **Three of its fifty proposals are geometrically impossible.** A 2D
   fingerprint model cannot see this; a catalogue of real compounds cannot
   produce it.

Meanwhile the catalogue's shortlist is more drug-like, easier to synthesise,
**twice as diverse** (50 distinct scaffolds vs 28), far more novel relative
to the training data, purchasable today, and contains nothing impossible.

The brief described catalogue screening as *"the baseline that is cheap and
often wins"*. On this target, under this scoring function and budget, it won.

### The fairness caveat

Only **38%** of the catalogue's Top 50 lies inside the QSAR's applicability
domain, against **100%** of the generator's. Part of Arm B's QSAR lead is
simply that it optimised *into* the region where the model is confident. That
is high confidence in familiar chemistry rather than better chemistry — but
it also means the catalogue's QSAR scores are the less reliable ones, and the
+1.12 log-unit gap overstates the true difference in both directions. An
honest reading is that the QSAR comparison is largely uninformative, not that
the generator convincingly won it.

### What this says about the method, not just this run

The failure mode demonstrated here is general. Any optimiser pointed at a
fixed surrogate will find that surrogate's blind spots, because finding
extremes is exactly what optimisation does. The defences used here — a
held-out inactive set to measure exploitability, an applicability domain to
flag extrapolation, an independent judge, and controls to validate that judge
— are cheap relative to the compute they protect.

---

## 9. Limitations

1. **The docking judge failed its control.** The central limitation: the
   independent arbiter could not separate actives from inactives, so the
   head-to-head rests on multi-criteria evidence rather than a single
   decisive number.
2. **Stereochemistry was stripped** from all molecules, forced by ChemGPT's
   vocabulary. Enantiomers differ in potency; this discards real information.
3. **One target, one scoring function, one generator, one seed.** CDK2 is
   well-populated in ChEMBL; a sparser target would likely behave
   differently. No repeats, so there are no error bars on the optimisation
   trajectory.
4. **Hill-climbing is a simple optimiser.** REINVENT-style policy gradient
   or genetic algorithms might exploit the surrogate differently or less.
5. **The QSAR is trained on actives only**, because censored measurements
   cannot carry a regression label. This is why it cannot recognise an
   inactive.
6. **Rigid-receptor docking**, one conformation, no explicit water, single
   top pose per ligand.
7. **The catalogue is a random 120,000-molecule slice** of 1.5 M drug-like
   ZINC20 tranches, not all of ZINC, and "purchasable" is ZINC's claim.
8. **Budget matching cut Arm A** from 30,000 to 16,197 calls. This is the
   correct comparison, but it means Arm A was not run at its best.

---

## 10. Reproducibility

Every number in this report was produced by committed code and written to a
file under `results/`. None was typed by hand.

```bash
conda env create -f environment.yml
conda env create -f environment-pdbfix.yml
conda activate bioinf-cdk2
python scripts/fetch_vina.py

python scripts/run_curation.py      # stage 01
python scripts/run_qsar.py          # stage 02
python scripts/run_catalogue.py     # stage 03  (Arm A)
python scripts/run_generate.py      # stage 04  (Arm B, ~73 min)
python scripts/match_budget.py      # equalise budgets
python scripts/run_docking.py       # stage 05  (~3.5 h)
python scripts/run_compare.py       # stage 06
```

| artefact | contents |
|---|---|
| `results/01_curation_report.json` | every filter, with counts |
| `results/02_qsar_report.json` | CV, calibration, applicability domain, exploitability |
| `results/docking_validation.json` | receptor selection, all seeds |
| `results/03_catalogue_report.json` | Arm A |
| `results/04_generative_report.json` | gates, fine-tuning, all 10 rounds |
| `results/06_budget_matching.json` | budget equalisation |
| `results/05_docking_report.json` | all 140 ligands |
| `results/06_comparison.json` | every statistic in Section 7 |

Stage documentation is in `docs/00` through `docs/07`. Seeds are fixed
(`SEED = 42`); the environment is pinned.

---

## 11. Conclusion

Under matched budgets and a shared scoring function, the generative model
produced molecules the surrogate rated a full log unit higher than the
catalogue's. That advantage did not survive examination: the independent
judge failed its own validation and so cannot confirm it, while every
verifiable measure of molecular quality — drug-likeness, synthesisability,
scaffold diversity, novelty, and physical realisability — favours the
catalogue.

The generative arm's optimisation never discovered a better molecule; it
concentrated its output against the surrogate's ceiling while losing 80% of
its diversity and drifting back toward the compounds it was fine-tuned on.

**For this target, under these conditions, screening a catalogue was the
better strategy — and the generative result would have looked like a win to
anyone who had not validated the judge.**
