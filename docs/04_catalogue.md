# Stage 03 — Arm A, the catalogue

Reproduce:

```bash
python scripts/run_catalogue.py
```

Outputs: `results/03_catalogue_report.json`,
`data/processed/arm_catalogue_{scored,top50}.csv`.

The brief calls catalogue screening *"the baseline that is cheap and often
wins"*. This arm is that baseline, and it is given every fair advantage: the
same scoring function, the same budget, the same filters, the same Top-50
rule.

## Source and the tranche grid

ZINC20 2D tranches from `files.docking.org`, which splits the purchasable
library into files named by molecular weight, logP, reactivity and
purchasability — e.g. `HFAA.smi`.

**The bin letters were decoded by measurement, not from documentation.** The
first attempt guessed them, and the guess was wrong by about one step on
logP. Measured from the downloaded files:

| MW letter | range | | logP letter | range |
|---|---|---|---|---|
| E | 325–350 | | D | 1.0–2.0 |
| F | 350–375 | | E | 2.0–2.5 |
| G | 375–400 | | F | 2.5–3.0 |
| H | 400–425 | | G | 3.0–3.5 |
| I | 425–450 | | H | 3.5–4.0 |
| J | 450–500 | | I | 4.0–4.5 |
| K | 500+ | | J | 4.5–5.0 |

The first grid used logP D–F only, capping the catalogue at **cLogP 3.0**
while the training actives reach **5.4**. Kinase inhibitors are typically
lipophilic, so Arm A was being screened over a systematically less
lipophilic space than the chemistry the QSAR had learned — handing the
contest to the generative arm before it started. The grid is now
**8 MW bins × 7 logP bins = 56 tranches**, all of which downloaded.

Suffix `AA` throughout: the least reactive, most readily purchasable
combination ZINC offers.

### Does it bracket the training set?

| | p5 | median | p95 |
|---|---|---|---|
| catalogue MW | 309.3 | 363.4 | 474.6 |
| training MW | 279 | 417 | 550 |
| catalogue cLogP | 1.33 | **2.91** | 4.59 |
| training cLogP | 1.4 | **3.6** | 5.4 |

Close, and no longer truncated. The catalogue still sits a little lower on
both axes, which is a real property of purchasable screening space rather
than a selection error: optimised kinase inhibitors are larger and greasier
than typical catalogue stock. Worth stating in the report as a residual
asymmetry, not hidden.

## Processing

```
1,520,023  raw lines across 56 tranches
  120,000  sampled uniformly at random (seed 42)
  116,801  unique after standardisation
   30,000  scored  (budget)
   28,738  passed the shared med-chem filters  (95.8%)
       50  Top 50 under the scaffold cap
```

Two choices worth defending:

**Sampling before standardising.** Standardising all 1.5 M molecules would
cost hours and buy nothing — only `SCORING_BUDGET` are ever scored. A
uniform random slice is both cheaper and an honest description of what the
arm does: *screen a random slice of the purchasable catalogue*. Seeded, so
it is reproducible.

**Identical standardisation to the training data, stereochemistry stripped.**
The catalogue could keep stereochemistry; ChemGPT cannot express it. Keeping
it on one side only would make the arms incomparable. This loses real
information — enantiomers differ in potency — and is recorded as a
limitation.

**6 molecules were already in the QSAR training set** and were removed. Both
arms are forbidden from proposing a molecule the scoring function was
trained on; otherwise the catalogue could "win" by rediscovering the actives
the model was fitted to.

## Result

| | |
|---|---|
| mean predicted pIC50 (Top 50) | **7.205** |
| best predicted pIC50 | 7.65 |
| mean QED | **0.720** |
| mean SA score | **2.50** |
| mean Tanimoto to training set | 0.318 |
| distinct scaffolds | **49/50** |
| fraction inside applicability domain | **0.60** |

A strong, diverse, synthesisable shortlist: 49 distinct scaffolds out of 50,
QED 0.72, SA 2.5. This is what makes it a serious baseline rather than a
straw man.

**The one number that needs care: only 60% of the Top 50 lies inside the
applicability domain.** Stage 02 measured the QSAR's MAE at ~1.0 log units
below 0.30 Tanimoto to the training set, so for two in five of these
molecules the predicted potency is barely better than a guess. This cuts
*against* Arm A in the comparison — its scores are the less trustworthy
ones, not because its molecules are worse but because the model knows them
less well. Any conclusion drawn from the QSAR-side gap must say so.

## Limitations

1. **Not all of ZINC.** 56 drug-like tranches, randomly sampled; a different
   grid or a larger budget would find different molecules.
2. **Stereochemistry stripped** for parity with the generator.
3. **"Purchasable" is ZINC's claim**, not independently verified.
4. **The catalogue is slightly less lipophilic than the training actives**
   even after the fix — a real feature of catalogue space.
5. **40% of the shortlist sits outside the applicability domain**, where the
   scoring function is weakest.
