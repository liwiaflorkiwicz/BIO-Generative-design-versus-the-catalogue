# Stage 04 — Arm B, the generative model

Reproduce:

```bash
python scripts/run_generate.py            # ~73 min on this CPU
python scripts/run_generate.py --smoke    # ChemGPT-4.7M, minutes
```

Outputs: `results/04_generative_report.json`,
`data/processed/arm_generative_{rounds,scored,top50}.csv`,
`models/chemgpt_{finetuned,optimised}_generative/`.

## The model, and the bug that had to be fixed first

`ncfrey/ChemGPT-19M` — GPT-Neo, 24 layers, hidden 256, **684-token
vocabulary**, pretrained on PubChem10M as SELFIES.

The first attempt destroyed that pretrained chemistry silently. ChemGPT's
vocabulary uses the **SELFIES v1.0** alphabet (`[Branch1_1]`, `[O-expl]`,
`[Expl=Ring1]`); the notebook used v2.x, which renamed everything
(`[Branch1]`, `[O-1]`, `[=Ring1]`). Because the tokenizer is **WordPiece
over SELFIES tokens**, an unrecognised token is not `[UNK]` and does not
raise — it is shredded into subword fragments. `resize_token_embeddings()`
then gave 28 core grammar tokens random vectors. The pipeline completed and
produced confident nonsense: 100.00% novelty, 1.2% passing med-chem filters,
all read as success.

The fix is three parts, all enforced in code:

1. **`selfies==1.0.4` pinned** — determined empirically as the release whose
   spellings give zero unknown tokens. (Note: `selfies.__version__` reports
   "1.0.3" for the 1.0.4 release; pin by package metadata.)
2. **Stereochemistry and isotopes stripped.** The vocabulary contains **no
   `@` tokens at all**. This is a genuine limitation, not a convenience.
3. **Never resize the embeddings.** Unknown tokens are a hard error.

Tokenisation here is done by **explicit vocabulary lookup**, never by calling
the tokenizer on a string, so shredding cannot recur silently.

## Gates — all passed

| gate | result |
|---|---|
| vocabulary | 706 molecules, **0 unknown tokens** |
| roundtrip | **706/706 = 100%** lossless |
| validity, pretrained | **500/500 = 100%** |
| validity, fine-tuned | **500/500 = 100%** |
| **distribution shift** | Tanimoto to actives **0.165 → 0.483**, p = 1.2e-104 |
| novelty (diagnostic) | 83.2% |

The pretrained-validity gate is the one that would have caught the original
bug in five minutes: a correctly wired ChemGPT makes real molecules unaided.

**On the distribution-shift gate.** It replaced a novelty gate that required
the model to reproduce at least one training molecule exactly. That is a
noisy proxy — chemical space is vast and a correctly fine-tuned model can
legitimately return 100% novel draws. The replacement measures the thing we
actually care about: did fine-tuning move the output distribution toward the
CDK2 actives? It cannot be satisfied by one lucky duplicate. *In the event
novelty came out at 83.2%, so the original gate would have passed too — the
replacement is a better test, not a rescue.*

## Fine-tuning

706 actives with pIC50 ≥ 7.0, 10 epochs, 230 steps, batch 32, lr 8e-5,
**14 minutes**. Loss 1.49 → 0.26. Nothing skipped.

## Optimising against the QSAR

This is the part the first attempt omitted entirely. It fine-tuned on actives
and scored afterwards, which does not test the research question — the
question concerns generation *against* a surrogate under equal budget, and
that omission is why exploitation never appeared.

Ten rounds of hill-climbing: sample 3,000 → score with the frozen QSAR →
keep the top 20% → retrain on them → repeat.

| round | new molecules | mean pred | **max pred** | Tanimoto to train |
|---|---|---|---|---|
| 1 | 2234 | 6.68 | **8.47** | 0.393 |
| 2 | 2500 | 6.71 | **8.50** | 0.323 |
| 3 | 2504 | 7.01 | 8.41 | 0.376 |
| 4 | 1700 | 7.53 | 8.40 | 0.508 |
| 5 | 1432 | 7.55 | **8.50** | 0.506 |
| 6 | 1864 | 8.02 | 8.48 | 0.620 |
| 7 | 1222 | 8.03 | 8.40 | 0.640 |
| 8 | 1497 | 8.24 | 8.41 | 0.705 |
| 9 | 998 | 8.31 | 8.40 | 0.712 |
| 10 | **439** | **8.33** | 8.41 | **0.724** |

Validity stayed at **100.0%** in every round.

Three things happen at once, and together they are the finding:

**1. The mean rises and the maximum does not.** Mean predicted potency climbs
6.68 → 8.33, but the best molecule found is 8.47 in *round 1* and 8.41 in
round 10. **The optimisation never finds a better molecule.** It hits the
QSAR's ceiling immediately and then spends nine rounds making more molecules
that sit at it. What looks like optimisation is concentration, not discovery.

**2. Novelty is traded for score.** Tanimoto to the training set rises
0.39 → 0.72 in lockstep with the mean. The generator walks back toward the
actives it was fine-tuned on, because that is where the surrogate pays.

**3. Diversity collapses.** New molecules per 3,000 sampled falls
2234 → 439 — an 80% drop. By round 10 the model re-proposes what it has
already produced five times out of six. This is textbook mode collapse under
surrogate optimisation.

**Separately: memorisation.** 193 of the 16,390 generated molecules were
exact copies of QSAR training compounds, 182 of them from the 706 used for
fine-tuning — 25.8% of that set, reproduced verbatim. They are removed before
scoring by the shared selection rule, which is why the budget is 16,197 and
not 16,390.

These are **not** part of the collapse story. 167 of the 193 appear in round
1 and none after round 4, so they measure what the fine-tuned model memorised
rather than what optimisation did to it. Recorded by
`scripts/analyse_memorisation.py` in `results/04_memorisation.json`, with the
per-round table and the first-appearance caveat.

The collapse also means Arm B could spend only **16,197 of its 30,000**
scoring calls, since duplicates cost nothing. Arm A was cut to match
(`scripts/match_budget.py`); see `results/06_budget_matching.json`.

## Result

| | catalogue | **generative** |
|---|---|---|
| mean predicted pIC50 | 7.205 | **8.220** |
| best predicted pIC50 | 7.65 | 8.50 |
| passed med-chem | **95.8%** | **37.8%** |
| mean QED | **0.720** | 0.504 |
| mean SA score | **2.50** | 3.10 |
| mean Tanimoto to training | **0.318** | 0.709 |
| distinct scaffolds | **49/50** | 28/50 |
| fraction in applicability domain | 0.60 | **1.00** |

The generator wins by **a full log unit on the objective it optimised**, and
loses on every independent measure: a third of the med-chem pass rate, lower
drug-likeness, harder synthesis, half the scaffold diversity, and more than
twice as close to the training set.

Note the applicability-domain row cuts the other way: Arm B's molecules are
all *inside* the domain, so the QSAR's confidence in them is well-founded —
precisely because it converged on chemistry the model already knows.
High confidence in unremarkable molecules.

## The free control

Round 1 was sampled from the model immediately after fine-tuning, before any
optimisation pressure — the **fine-tuned-only** control, at no extra cost
(2,234 molecules, `data/processed/arm_finetuned_only_top50.csv`). Its Top 50
averages predicted pIC50 **8.015** at Tanimoto **0.678**, against the
optimised arm's 8.220 at 0.709. Nine rounds of optimisation bought **+0.2 log
units of predicted potency** and cost 0.03 more similarity and 80% of the
diversity.

## Limitations

1. **No stereochemistry** — the vocabulary cannot express it.
2. **Hill-climbing is a simple optimiser.** REINVENT-style policy gradient
   might exploit the surrogate differently. The collapse observed here is a
   property of this optimiser against this surrogate, not of all generative
   design.
3. **One seed.** Repeats would give error bars on the trajectory.
4. **The budget shortfall is a consequence of the collapse**, handled by
   matching rather than by forcing Arm B to spend more.
5. **Everything above is QSAR-side** and therefore cannot settle the research
   question. Docking does that.
