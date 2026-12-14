# Generative design versus the catalogue

**Does a generative model propose better molecules than simply screening a
catalogue with the same scoring function?**

Target: **CDK2** (cyclin-dependent kinase 2, UniProt P24941, ChEMBL CHEMBL301)
Bioinformatics project, DEI 2026/27 — Livia, Max, Mika

---

## The answer

**No — not demonstrably.**

Two arms compete under identical conditions: the same frozen scoring function,
the same budget of 16,197 scoring calls, the same filters, the same Top-50
rule. The verdict comes from molecular docking, which neither arm could
optimise against.

| | catalogue (Arm A) | generative (Arm B) |
|---|---|---|
| QSAR predicted pIC50 | 7.10 | **8.22** |
| Vina affinity (kcal/mol) | −8.46 | **−8.93** |
| QED | **0.749** | 0.504 |
| synthetic accessibility | **2.66** | 3.10 |
| similarity to training set | **0.294** | 0.709 |
| distinct scaffolds (of 50) | **50** | 28 |
| molecules that cannot exist in 3D | **0** | **3** |

The generative model **wins on the surrogate it optimised and loses on
everything that can be independently verified**.

Critically, the docking judge **failed its own validation**: it could not
separate 20 known CDK2 actives from 20 known CDK2 inactives (p = 0.935). The
active/inactive gap is 0.13 kcal/mol, while the gap between the arms is 0.46 —
so no docking gap here can be read as a difference in binding.

Full write-up: **[`report/REPORT.md`](report/REPORT.md)**.
Per-stage reasoning: **[`docs/`](docs/)**.

---

## Running it

```bash
conda env create -f environment.yml
conda env create -f environment-pdbfix.yml      # PDBFixer needs its own env
conda activate bioinf-cdk2
python scripts/fetch_vina.py                    # AutoDock Vina binary

python run_all.py                               # the whole pipeline, ~5 h
```

`run_all.py` runs the seven stages in order and stops at the first failure.
Useful flags:

```bash
python run_all.py --list        # show the stages
python run_all.py --from 5      # resume at stage 5
python run_all.py --only 2      # run one stage
```

Or run the stages by hand — each one reads the files the previous one wrote:

| # | command | what it does | cost |
|---|---|---|---|
| 1 | `python scripts/run_curation.py` | curate the ChEMBL export | seconds |
| 2 | `python scripts/run_qsar.py` | train the shared scoring function | ~2 min |
| 3 | `python scripts/run_catalogue.py` | Arm A: screen ZINC20 *(internet)* | ~20 min |
| 4 | `python scripts/run_generate.py` | Arm B: fine-tune ChemGPT, hill-climb | ~75 min |
| 5 | `python scripts/match_budget.py` | cut Arm A to Arm B's actual spend | seconds |
| 6 | `python scripts/run_docking.py` | dock 140 ligands against 1DI8 | ~3.5 h |
| 7 | `python scripts/run_compare.py` | the head-to-head and the figures | seconds |

All results in this repository were produced on one CPU-only laptop
(Ryzen 7 5700U, 8 cores, 15.3 GB, no CUDA). Seeds are fixed (`SEED = 42`) and
the environment is pinned.

**Stage 6 can be run from a clean clone**, without stages 1–5: both Top-50
shortlists are committed under `data/processed/`.

---

## Layout

| folder | what is in it |
|---|---|
| `scripts/` | the seven stages you run, plus helpers. Thin entry points. |
| `src/` | the library they call. All the logic lives here. |
| `results/` | what each stage wrote — JSON numbers and PNG figures. |
| `data/` | `raw/` is the ChEMBL export going in; `processed/` is what comes out. |
| `docs/` | one file per stage: what was decided, what was rejected, and why. |
| `report/` | the written report, in Markdown and PDF. |
| `notebooks/` | `01_results.ipynb` — every table and figure, rendered live. |
| `tests/` | the SELFIES gate, so the stage-00 bug cannot come back silently. |

**Every number in the report came from a file under `results/`.** None was
typed by hand.

| artefact | contents |
|---|---|
| `results/01_curation_report.json` | every filter, with counts |
| `results/02_qsar_report.json` | CV, calibration, applicability domain, exploitability |
| `results/docking_validation.json` | receptor selection, all seeds |
| `results/03_catalogue_report.json` | Arm A |
| `results/04_generative_report.json` | gates, fine-tuning, all 10 rounds |
| `results/04_memorisation.json` | regenerated training molecules |
| `results/06_budget_matching.json` | budget equalisation |
| `results/05_docking_report.json` | all 140 ligands |
| `results/06_comparison.json` | every statistic in the results section |

---

## Branches

`rebuild-pipeline` holds the project. `chemgpt-generation` holds the first
attempt — the notebook whose silent SELFIES-alphabet failure is diagnosed in
[`docs/00_environment.md`](docs/00_environment.md) — and is kept deliberately,
as the before to that fix.
14th Dec 2026 -> 'main' branch updated with the full project code
