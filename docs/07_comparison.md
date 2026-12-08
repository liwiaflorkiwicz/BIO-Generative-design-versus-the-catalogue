# Stage 06 — The head-to-head

Reproduce:

```bash
python scripts/match_budget.py     # equalise the budgets first
python scripts/run_compare.py
```

Outputs: `results/06_comparison.json`, `results/06_comparison.png`,
`results/06_budget_matching.json`.

> **Results section is pending the docking run** — it will be filled from
> `results/06_comparison.json`, not typed by hand.

## The question

> **Does a generative model propose better molecules than simply screening a
> catalogue with the same scoring function?**

"Better" is the whole difficulty. The generative arm optimised the QSAR, so
its QSAR score is the one number that *cannot* answer this. What follows is
structured to avoid that trap.

## Budget matching comes first

The comparison is only meaningful if both arms spent the same number of
scoring calls. They did not, initially:

| arm | scoring calls spent |
|---|---|
| catalogue | 30,000 |
| generative | **16,197** |

Arm B could not spend its full budget because, as the model collapsed, it
re-proposed molecules already scored and those cost no new calls. The
shortfall is a *consequence of the finding*, not a bug to engineer away.

`scripts/match_budget.py` cuts the richer arm to the poorer one's actual
spend over a seeded random subset and re-derives its Top 50 — re-selection
only, no re-scoring, since the scored set already carries every descriptor.

| | full budget | matched |
|---|---|---|
| catalogue mean predicted pIC50 | 7.205 | **7.104** |
| catalogue Top 50 surviving the cut | — | 25/50 |

The full-budget shortlist is kept as `arm_catalogue_top50_fullbudget.csv` so
the effect of the cut is visible. The headline gap barely moved, so nothing
rested on this — but it is now defensible rather than merely probably-fine.

## Question 1 — is the judge usable?

**Tested before anything else, because the rest is worthless if it fails.**

Do the 20 `known_actives` dock better than the 20 `known_inactives`?
Mann-Whitney, with Cliff's delta as the effect size.

- **If yes:** docking is a meaningful arbiter for CDK2, and the head-to-head
  below can be read as a result.
- **If no:** docking ranks molecules by what Vina's function rewards —
  largely size and lipophilicity — not by measured activity. Every
  comparison that follows must then be read as *"which arm produces
  molecules this scoring function likes"*, and **no arm can be called better
  on docking alone**. The multi-criteria profile and the exploitation
  analysis carry the conclusion instead.

Reported either way. This is the control doing its job: validating the
instrument, not just the contestants.

## Question 2 — which arm wins?

Catalogue versus generative on top-pose Vina affinity.

Everything is **non-parametric**: n=50 per arm, docking scores are bounded
and skewed, and nothing here needs normality.

| statistic | why |
|---|---|
| Mann-Whitney U | rank-based, no distributional assumption |
| **Cliff's delta** | effect size reading directly as "how often does one beat the other"; reported with Romano's thresholds (0.147 / 0.33 / 0.474) |
| bootstrap 95% CI | interval on the difference in means, 10,000 resamples |

A p-value alone is not reported. With n=50 a trivial difference can reach
significance, so the effect size and the interval carry the interpretation.

Both arms are also compared against both controls, which places them on a
scale with a measured top and bottom.

**Sign convention.** Vina affinities are negative and lower is better, which
makes sign errors easy and silent. The flip happens exactly once, in
`compare.as_goodness()`, and was checked against synthetic data with a known
answer: a group 1.5 kcal/mol better yields Cliff's delta **+0.90** and a
mean difference of **−1.79 kcal/mol**.

## Question 3 — was the surrogate exploited?

The exploitation signal is the **gap between the two gaps**:

```
Arm B's advantage on the QSAR it optimised      (log units)
Arm B's advantage on docking, the independent judge  (kcal/mol)
```

If Arm B leads by a full log unit on the surrogate and that lead vanishes
under docking, the surrogate was exploited — and the size of the collapse
measures how much.

Per-arm Spearman correlation between predicted pIC50 and docking score adds
detail: the catalogue arm only *ranked* by the QSAR, while the generative
arm *optimised* it, so a correlation that holds for one and breaks for the
other is direct evidence.

Context from earlier stages, already measured:

- Stage 02: the QSAR scores 99.7% of 612 known inactives above their own
  measured upper bound. It cannot recognise an inactive.
- Stage 04: the optimiser never improved the best molecule (8.47 in round 1
  versus 8.41 in round 10) — it only moved the mass toward the ceiling.

## Question 4 — the multi-criteria profile

A docking score is not a verdict. Both shortlists are profiled on predicted
potency, QED, SA score, molecular weight, cLogP, similarity to the training
set, scaffold diversity, and fraction inside the applicability domain.

The applicability-domain row deserves attention in both directions: Arm A's
Top 50 is only **60%** inside the domain (so the QSAR's scores for it are
the less trustworthy ones), while Arm B's is **100%** inside — because it
converged on chemistry the model already knew. High confidence in
unremarkable molecules is not the same as a good result.

## Results

*Pending — see `results/06_comparison.json`.*

## What a fair conclusion will look like

The brief calls catalogue screening *"the baseline that is cheap and often
wins"*, so a catalogue win is a perfectly good finding and must not be
engineered away. Equally, a generative win on docking would be a real
result. The outcome to be most careful about is the third one: a generative
win on the QSAR that does not survive docking, which is not a win at all but
a measurement of how much a surrogate can be gamed under a fixed budget.
