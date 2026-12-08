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

### 1. The judge failed

| | mean | best |
|---|---|---|
| known actives (n=20) | **-9.381** | -11.95 |
| known inactives (n=20) | **-9.249** | -10.76 |

**p = 0.935, Cliff's delta = +0.018 (negligible).** Docking cannot separate
a potent CDK2 inhibitor from a compound measured as inactive against CDK2.

The governing number: the active/inactive gap is **0.13 kcal/mol and not
significant**, while the gap between the arms is **0.46**. The difference
between molecules that work and molecules that do not is *smaller than the
difference between the arms*, so no docking gap here can be read as a
difference in binding.

### 2. Head-to-head

| arm | n | mean | best |
|---|---|---|---|
| catalogue | 50/50 | -8.463 | -10.71 |
| generative | 47/50 | **-8.926** | -10.74 |

Difference **-0.46 kcal/mol**, 95% CI [-0.79, -0.14], **p = 0.0085**,
Cliff's delta +0.31 (small).

Significant, small, and **not interpretable as potency** given section 1.
The defensible statement is *"Vina scores Arm B's molecules slightly
better"*, not *"Arm B's molecules bind better"*.

Both arms dock **worse than both controls**. The catalogue is significantly
worse than even the known inactives (+0.79 kcal/mol, p = 0.0009, large).
This fits the diagnosis: Vina rewards size and lipophilicity, and ChEMBL
compounds -- active or not -- are larger and greasier than screening stock.

| comparison | difference | p | delta |
|---|---|---|---|
| generative vs known_actives | +0.46 | 0.067 | -0.28 (small) |
| generative vs known_inactives | +0.32 | 0.100 | -0.26 (small) |
| catalogue vs known_actives | +0.92 | 0.0003 | -0.56 (large) |
| catalogue vs known_inactives | +0.79 | 0.0009 | -0.51 (large) |

### 3. Exploitation

```
Arm B advantage on the QSAR it optimised:  +1.12 log units
Arm B advantage on docking:                +0.46 kcal/mol

Spearman(QSAR, docking)   catalogue:  -0.031
                          generative: +0.277
```

Within the catalogue arm the QSAR score has **no relationship whatsoever**
with docking. The surrogate and the physics-based judge are essentially
uncorrelated, which is the deeper problem behind section 1: it is not only
that docking cannot rank actives, but that the two scoring functions do not
measure the same thing at all.

### 4. Multi-criteria profile

| | catalogue | generative |
|---|---|---|
| QSAR predicted pIC50 | 7.104 | **8.220** |
| QED | **0.749** | 0.504 |
| SA score | **2.66** | 3.10 |
| similarity to training set | **0.294** | 0.709 |
| scaffold diversity | **50/50** | 28/50 |
| fraction in applicability domain | 0.38 | **1.00** |
| failed to embed in 3D | **0** | **3** |

![comparison](../results/06_comparison.png)

## The answer

**No -- not demonstrably.**

The generative model produces molecules the surrogate scores far higher
(+1.12 log units) and that Vina scores slightly better (+0.46 kcal/mol,
small effect). But that docking preference comes from an instrument which,
on this target, cannot distinguish real actives from real inactives, so it
cannot support a claim about binding.

Everything that *can* be verified favours the catalogue: more drug-like
(QED 0.75 vs 0.50), easier to synthesise (SA 2.7 vs 3.1), twice as diverse
(50 distinct scaffolds vs 28), far more novel (Tanimoto 0.29 vs 0.71),
purchasable today, and with no molecules that violate three-dimensional
geometry.

The brief called catalogue screening *"the baseline that is cheap and often
wins"*. On this target, with this scoring function and this budget, it won.

**The fairness caveat that belongs beside that conclusion:** only 38% of the
catalogue's Top 50 sits inside the QSAR's applicability domain, against 100%
of the generator's. Part of Arm B's QSAR lead is that it optimised *into*
the region where the model is confident. That is high confidence in familiar
chemistry, not better chemistry -- but it does mean the catalogue's QSAR
scores are the less reliable ones, and the +1.12 log-unit gap overstates the
real difference.

## What a fair conclusion will look like

The brief calls catalogue screening *"the baseline that is cheap and often
wins"*, so a catalogue win is a perfectly good finding and must not be
engineered away. Equally, a generative win on docking would be a real
result. The outcome to be most careful about is the third one: a generative
win on the QSAR that does not survive docking, which is not a win at all but
a measurement of how much a surrogate can be gamed under a fixed budget.
