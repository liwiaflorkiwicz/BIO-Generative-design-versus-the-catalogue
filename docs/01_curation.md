# Stage 01 — Curating the CDK2 bioactivity data

Input: `data/raw/CDK2_chembl.csv`, a ChEMBL web-interface export, 3692 rows,
49 columns, committed to the repository.

Reproduce:

```bash
python scripts/run_curation.py
python scripts/make_dataset_figure.py
```

Outputs: `data/processed/CDK2_curated.csv`,
`data/processed/CDK2_inactives_holdout.csv`,
`results/01_curation_report.json`, `results/01_dataset_check.{json,png}`.

## The filter cascade

Every filter records how many rows it removes, so the cascade can be argued
rather than assumed. From `results/01_curation_report.json`:

| filter | rows | removed | why |
|---|---|---|---|
| raw export | 3692 | — | as downloaded |
| target is CDK2 (CHEMBL301) | 3692 | 0 | guards against a mixed export |
| human target | 3692 | 0 | |
| IC50 endpoint | 3692 | 0 | Ki/Kd are not comparable |
| binding assay (type B) | 3650 | 42 | exclude functional and ADMET assays |
| single-protein format | 3226 | 424 | direct inhibition, not cell-based readouts |
| units are nM | 3141 | 85 | µg/mL cannot be converted without MW |
| **exact measurement** | **2440** | **701** | **drop censored `>` `<` `>=` `<=`** |
| no validity warning | 2435 | 5 | "Outside typical range", transcription errors |
| value and structure present | 2435 | 0 | |
| structure parses | 2435 | 0 | |
| organic elements only | 2419 | 16 | exclude metals and exotic elements |
| MW 150–800 Da | 2410 | 9 | small-molecule range |
| deduplicate by structure | **1767** | 643 | median of repeats |

**1767 compounds** for modelling, plus **612 held-out known inactives**.

## The decision that matters: censored measurements

701 rows carry a `Standard Relation` of `>`, `<`, `>=` or `<=`. A row reading
`IC50 > 1000 nM` means *"we tested this and it did not work well enough to
measure"*. The compound is **inactive**; its true pIC50 is somewhere **below**
6.0, not equal to it.

The first attempt converted these to hard labels, teaching the model that
inactive compounds have mid-range potency. The visible consequence:

| | first attempt | this curation |
|---|---|---|
| compounds | 2825 | 1767 |
| median pIC50 | 6.08 | **6.60** |

The median moves by half a log unit purely because ~760 inactives are no
longer being asserted as pIC50 ≈ 6.

## Turning the discard into an experiment

Dropping the inactives is right for regression but creates a problem specific
to this project: the scoring function then trains almost entirely on actives
(median 6.60, IQR 5.70–7.51). **A QSAR model that has never seen a bad
molecule is easier to exploit** — and exploitation is what we are measuring.

So the censored rows are not thrown away. The 612 whose limit is ≥ 1000 nM are
kept as `CDK2_inactives_holdout.csv`: real experimental evidence of
*non*-activity, never trained on. In stage 02 the scoring function must rank
them low. If it does not, the model is exploitable and we can say so with a
number rather than an opinion.

Alternatives considered: training on censored values with `>1000 nM → 6.0`
(what the first attempt did by accident — more data, corrupted labels); and a
two-stage classifier-plus-regressor, which is more rigorous but too much for
the remaining schedule.

## Other choices

- **pChEMBL preferred.** ChEMBL's own standardised −log10(molar) value is used
  where present (2725 of 3692 raw rows); pIC50 is derived from
  `Standard Value` only where it is absent. This keeps us consistent with the
  database rather than re-deriving a slightly different number.
- **Median for repeats**, with the spread retained in `pIC50_std` and the count
  in `n_measurements`. 411 compounds were measured more than once; the median
  spread between repeats is 0.00 log units.
- **Standardisation**: largest covalent fragment (drops salts), isotopes
  cleared, stereochemistry removed, canonical SMILES. Stereochemistry removal
  is forced by ChemGPT's vocabulary — see `docs/00_environment.md` — and is
  applied to **both** arms so the comparison stays fair.

## Dataset check

![dataset check](../results/01_dataset_check.png)

| | |
|---|---|
| compounds | 1767 |
| held-out inactives | 612 |
| distinct Bemis-Murcko scaffolds | 804 |
| scaffolds appearing once | 585 |
| largest scaffold series | 68 compounds |
| median pIC50 (IQR) | 6.60 (5.70–7.51) |
| median MW / cLogP | 417.3 Da / 3.57 |

**585 of 804 scaffolds are singletons, but the largest series holds 68
compounds.** That imbalance is why stage 02 must split by scaffold: a random
split would scatter near-identical analogues across train and test and inflate
R² by letting the model memorise cores instead of learning transferable
structure–activity relationships.

Panel C shows the dataset sitting mostly inside Lipinski space, with a tail of
large lipophilic compounds — the region a generator is most likely to drift
into when exploiting a fingerprint model.

## Limitations

1. **Stereochemistry is discarded**, so enantiomers collapse to one record.
   Kinase binding is stereospecific; this is a real loss, forced by the
   pretrained generator.
2. **IC50 values come from many labs and assay formats.** Even restricted to
   biochemical single-protein assays, inter-laboratory variation of ~0.5 log
   units is normal and sets a floor on achievable model accuracy.
3. **The export is a frozen snapshot**, not a live API query. It is committed
   so results are reproducible, but it is not dated by ChEMBL release.
4. **Censored data is excluded from training**, so the model is calibrated on
   actives and extrapolates poorly to inactive chemistry — which is precisely
   the weakness the held-out inactives are there to quantify.
