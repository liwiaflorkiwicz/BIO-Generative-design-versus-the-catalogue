# Generative design versus the catalogue — checkpoint

**Question:** Does a generative model propose better molecules than simply
screening a catalogue with the same scoring function?
**Target:** CDK2 (UniProt P24941, ChEMBL CHEMBL301). All results on one
CPU-only laptop. Status: **pipeline complete end to end.**

---

## 1. Data used

| source | what | size |
|---|---|---|
| **ChEMBL** CHEMBL301 | CDK2 IC50 bioactivities | 3,692 rows → **1,767 compounds** |
| — held-out inactives | censored `>` ≥1000 nM, never trained on | **612 compounds** |
| **ZINC20** 2D tranches | purchasable catalogue, 56 tranches | 1,520,023 → **30,000 scored** |
| **PDB 1DI8** (chain A) | receptor, ligand DTQ | 1 structure (4 tested) |
| **PubChem10M** | ChemGPT pretraining corpus (not re-trained) | via `ncfrey/ChemGPT-19M` |

**Curation (3,692 → 1,767):** binding assays only (−42), single protein
(−424), nM units (−85), **exact measurements only (−701)**, validity warnings
(−5), organic elements and MW 150–800 (−25), deduplicate by structure (−643).

The decisive step is dropping **701 censored measurements**. ">1000 nM" means
*inactive*; treating it as pIC50 = 6.0 turns inactive compounds into
moderately active training labels. Dataset median moved 6.08 → 6.60. Those
rows were kept as a held-out inactive set instead of discarded.

Final data: pIC50 3.92–9.52, median 6.60. Stereochemistry stripped from all
molecules in both arms (ChemGPT's vocabulary has no stereo tokens).

---

## 2. Models trained

| # | model | data | purpose |
|---|---|---|---|
| 1 | `DummyRegressor` (mean) | 1,767 | floor — does the QSAR beat guessing? |
| 2 | **Random Forest** ECFP4 (2048 bit) | 1,767 | **the shared scoring function** |
| 3 | **ChemGPT-19M fine-tuned** | 706 actives (pIC50 ≥ 7) | generative prior / control arm |
| 4 | **ChemGPT-19M optimised** | 10 hill-climbing rounds vs model 2 | **Arm B** |

Models 1–2 evaluated by **scaffold-grouped CV** (5 folds × 3 repeats), so no
Bemis-Murcko scaffold appears in both train and test.

| model | R² | RMSE | Spearman ρ |
|---|---|---|---|
| mean baseline | −0.013 ± 0.017 | 1.165 ± 0.046 | — |
| **Random Forest** | **0.493 ± 0.051** | **0.824 ± 0.059** | **0.717 ± 0.042** |

One model, not a zoo: which regressor wins is not the question, and the
forest was chosen because **spread across its trees gives free per-molecule
uncertainty**. Calibration checked (95% interval covers 92.8%; scale 1.10
applied). Applicability domain measured: MAE 0.54 at Tanimoto > 0.6, rising
to **0.99 below 0.3**.

**Exploitability of the scoring function**, on the 612 held-out inactives:
mean predicted pIC50 **5.96** vs mean measured upper bound **4.84** —
**99.7% are scored above their own measured bound.** The model cannot
recognise an inactive. This is the gap a generator can exploit.

---

## 3. Experimental design

Both arms get the **same frozen scoring function**, the **same budget**
(16,197 scoring calls each, matched), the same filters, the same Top-50 rule,
and neither may propose a molecule the QSAR was trained on.

The verdict comes from **docking**, which neither arm could optimise against.
Receptor chosen by re-docking the native ligand: of four CDK2 structures,
only **1DI8** reproduces its crystal pose (**6/6 seeds, 1.00–1.34 Å**). 1H00,
DUD-E's choice, fails every seed at 6.3–6.8 Å.

---

## 4. Results

### The generator's optimisation trajectory

| round | new molecules | mean pred | **best pred** | Tanimoto to train |
|---|---|---|---|---|
| 1 | 2,234 | 6.68 | **8.47** | 0.393 |
| 5 | 1,432 | 7.55 | 8.50 | 0.506 |
| 10 | **439** | **8.33** | **8.41** | **0.724** |

**The best molecule never improved** (8.47 → 8.41). The optimiser hit the
QSAR's ceiling in round 1, then spent nine rounds concentrating output
against it: diversity fell **80%**, similarity to training nearly doubled,
and **193 generated molecules were exactly training molecules**.

### Head to head

| | catalogue (A) | generative (B) |
|---|---|---|
| QSAR predicted pIC50 | 7.10 | **8.22** |
| Vina affinity (kcal/mol) | −8.46 | **−8.93** |
| QED (drug-likeness) | **0.749** | 0.504 |
| SA score (synthesis) | **2.66** | 3.10 |
| similarity to training | **0.294** | 0.709 |
| distinct scaffolds (of 50) | **50** | 28 |
| passed med-chem filters | **95.8%** | 37.8% |
| **failed 3D embedding** | **0** | **3** |

### The control that changes the interpretation

| | mean affinity |
|---|---|
| 20 known CDK2 actives | **−9.381** |
| 20 known CDK2 inactives | **−9.249** |

**p = 0.935, Cliff's delta +0.018 (negligible).** Docking cannot separate
compounds that inhibit CDK2 from compounds measured as inactive against it.

The active-vs-inactive gap is **0.13 kcal/mol**; the gap between the arms is
**0.46**. The arms differ **3.5× more** than "works" differs from "doesn't
work" — so **no docking difference here can be read as a difference in
binding.**

---

## 5. Discussion

The generative model wins by **+1.12 log units** on the surrogate it
optimised and by **+0.46 kcal/mol** on docking (p = 0.0085, small effect).
Neither constitutes better molecules:

1. **The docking judge failed its own validation**, so its verdict cannot
   support a claim about binding. Both arms in fact dock *worse* than both
   controls — Vina is rewarding size and lipophilicity, not activity.
2. **The optimiser never discovered a better molecule**, only more copies of
   what the surrogate already liked, at the cost of 80% of its diversity.
3. **Three of fifty proposals cannot exist in three dimensions** — a strained
   bridged aromatic the QSAR rated highly because ECFP4 encodes connectivity,
   not geometry.

Everything independently verifiable favours the catalogue: more drug-like,
easier to synthesise, **twice as diverse**, far more novel, purchasable
today, nothing impossible.

**Fairness caveat:** only **38%** of the catalogue's Top 50 lies inside the
QSAR's applicability domain against **100%** of the generator's. Part of Arm
B's QSAR lead is that it optimised *into* the region where the model is
confident — high confidence in familiar chemistry, not better chemistry. The
QSAR comparison is therefore largely uninformative in both directions.

**Conclusion: no — not demonstrably.** The brief called catalogue screening
"the baseline that is cheap and often wins". On this target, under this
scoring function and budget, it won.

---

## 6. Status and reproducibility

All six stages run from committed code; every number is written to
`results/*.json` and none is typed by hand. Pinned environment, fixed seeds.

| stage | state |
|---|---|
| 00 environment, 01 curation, 02 QSAR | complete |
| 03 catalogue, 04 generative | complete |
| 05 docking (140 ligands), 06 comparison | complete |
| report, defence notebook | complete |

**Open option:** the docking judge failed its control. One documented
alternative (Vinardo rescoring) could be tried against the *same*
pre-specified criterion — chosen on the control, never on the arms' results.
