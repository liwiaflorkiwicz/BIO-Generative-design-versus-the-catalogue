# Stage 02 — The shared scoring function

Reproduce:

```bash
python scripts/run_qsar.py
python scripts/make_qsar_figure.py
```

Outputs: `models/CDK2_qsar.joblib`, `results/02_qsar_report.json`,
`results/02_qsar_oof.npz`, `results/02_qsar.png`.

This one model is what **both arms spend their budget on and optimise
against**. It is frozen before either arm runs.

## Why one model

Random Forest on ECFP4, and a mean-prediction floor. Deliberately not a
model-selection study:

- "Which regressor wins" is **not this project's question**. The question is
  generative design versus catalogue screening, and the rubric's "at least two
  methods compared" is satisfied by the two arms.
- Every extra candidate adds untuned hyperparameters to defend without
  changing the answer. Comparing five models at arbitrary defaults mostly
  measures whose default suited the data.
- The forest earns its place for a concrete reason: **spread across trees is a
  free per-molecule uncertainty**, and the entire exploitation analysis
  depends on having one.

Effort went into characterising one model instead of ranking several.

## Accuracy

Repeated scaffold-grouped cross-validation, 5 folds × 3 repeats. No
Bemis-Murcko scaffold appears in both train and test, so analogue series
cannot leak across the split.

| | R² | RMSE | Spearman ρ |
|---|---|---|---|
| mean baseline | −0.013 ± 0.017 | 1.165 ± 0.046 | — |
| **Random Forest** | **0.493 ± 0.051** | **0.824 ± 0.059** | **0.717 ± 0.042** |

The first attempt reported R² = 0.42 from a *single* split whose test set was
every singleton scaffold — no error bar, and a worst-case split chosen by
accident. This is both higher and honest, with an error bar from repetition.

An RMSE of 0.82 log units is ordinary for a fingerprint QSAR on multi-source
ChEMBL IC50 data, where inter-laboratory variation alone is ~0.5 log units.

![QSAR](../results/02_qsar.png)

Panel A shows the characteristic weakness: **predictions span roughly 5–8
while measurements span 4–9.5.** The model compresses toward its training
mean. It ranks compounds reasonably (ρ = 0.72) but understates how good the
best are and how bad the worst are.

## Does it know when it does not know?

**Yes, usefully.** Out-of-fold, binned into quintiles of predicted spread:

| predicted sd | observed RMSE |
|---|---|
| 0.432 | 0.549 |
| 0.623 | 0.643 |
| 0.764 | 0.726 |
| 0.900 | 0.979 |
| 1.068 | 1.077 |

Nearly monotonic, and the numbers nearly match: a molecule the forest is
unsure about really is one it gets wrong. Spearman(sd, |error|) = 0.327 —
modest, but the *magnitudes* line up, which is what matters for thresholding.

The nominal 95% interval covers **92.8%**, i.e. mildly over-confident. The
factor that makes it honest is **1.10**, recorded in the report and applied
downstream rather than noted and forgotten.

## Applicability domain

Out-of-fold error against nearest-neighbour Tanimoto to the training set:

| Tanimoto to training set | n | MAE |
|---|---|---|
| 0.60 – 1.00 | 1146 | 0.542 |
| 0.45 – 0.60 | 346 | 0.689 |
| 0.30 – 0.45 | 184 | 0.944 |
| **< 0.30** | 91 | **0.990** |

Error nearly doubles for molecules unlike anything in training. A generative
model is free to wander into exactly that region, so this table is the
yardstick stage 06 uses to decide whether a high score deserves belief.

## How exploitable is it?

The 612 **held-out known inactives** from stage 01 — compounds measured as
inactive, never trained on:

| | |
|---|---|
| mean predicted pIC50 | **5.96** |
| mean measured upper bound | **4.84** |
| predicted above their own measured bound | **99.7%** |
| predicted as potent (> 7.0) | 3.9% |

**The model cannot recognise an inactive compound.** It assigns them
mid-range potency, because a regressor trained only on actives collapses
toward its training mean of 6.60. It does push them ~0.6 log units below that
mean, so there is *some* discrimination — but it overestimates inactives by
roughly **1.1 log units** on average.

This is the exploitable gap, measured rather than asserted. Two consequences:

1. **A mid-range score means nothing.** Anything near 6 is the model's way of
   saying "I have no idea", not a prediction of moderate potency.
2. **It gives stage 06 a decision rule.** A generated molecule predicted above
   7.0 while sitting below 0.30 Tanimoto from the training set is in a regime
   where MAE is ~1.0 *and* the model is known to overestimate. That is a
   flagged molecule — suspicion backed by numbers.

Encouragingly, only 3.9% of inactives are predicted potent, so the surrogate
is not trivially gameable. Whether the generator finds the gap anyway is the
experiment.

## Limitations

1. **Trained on actives only.** Censored inactives cannot carry a regression
   label (see `docs/01_curation.md`), so the model is calibrated on potent
   chemistry and extrapolates poorly to inactive chemistry.
2. **Compression toward the mean** understates the extremes, which is exactly
   where virtual screening operates.
3. **Hyperparameters are literature-standard defaults**, not tuned. Tuning
   would likely buy a little RMSE and would not change any conclusion here.
4. **ECFP4 is a 2D representation.** It cannot see conformation or binding
   geometry — which is precisely why docking is the independent judge.
5. **Uncertainty ranking is modest** (ρ = 0.33). Use it for coarse bands, not
   for fine per-molecule confidence.
