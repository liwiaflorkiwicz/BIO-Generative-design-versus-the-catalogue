# CLAUDE.md — Generative design versus the catalogue (CDK2)

## 1. The question

**Does a generative model propose better molecules than simply screening a
catalogue with the same scoring function?**

Course: Bioinformatics, DEI 2026/27. Final evaluation **15 Dec 2026** (report +
defence). This rebuild started **8 Dec 2026** — 7 days.

Everything in this repo must trace back to that one sentence. If a step does not
help answer it, it does not go in.

## 2. Non-negotiables

From the assignment brief (`bioing-project-cut.pdf`) and from flaws found in the
first attempt. Violating one is a bug, not a style choice.

1. **Both arms, same scoring function, same budget.** A generative arm and a
   catalogue arm, scored by the *identical* QSAR model object, given an equal
   and explicitly counted number of scoring calls. The comparison is the
   deliverable; neither arm alone is.
2. **Decide by docking, SA and novelty** — never by the QSAR score the arms were
   optimised against. Judging on the optimised objective is the exact error this
   project exists to expose.
3. **No silent fallbacks.** Never substitute a different dataset, target or
   model when something is missing. Fail loudly. (The first attempt silently
   fell back to the BACE dataset — a different protein — still labelled CDK2.)
4. **Repo-relative paths only.** No absolute paths, no Google Drive, no
   `Path("..").resolve()`. The examiner must be able to clone and run.
5. **Every number in the report is produced by committed code**, written to a
   file under `results/`, reproducible from a seed. No number is ever typed by
   hand or carried over from an older run.
6. **Pinned environment.** `environment.yml` with exact versions. An unpinned
   dependency is what broke the first generator.
7. **Open-access data only**, with the query or accession recorded in code.

## 3. Settled decisions

- **Target: CDK2** (UniProt P24941, ChEMBL CHEMBL301) — the dataset the group
  already selected and defended.
- **Fully local.** Ryzen 7 5700U, 8 cores, 15.3 GB RAM, no CUDA, CPU-only torch.
  No Colab, no Docker, no GPU.
- **Clean rebuild** on branch `rebuild-pipeline` off `main`. The `data` and
  `chemgpt-generation` branches stay untouched as history.
- **Generator: `ncfrey/ChemGPT-19M`, pretrained, fine-tuned** (see §5).
- **Reuse `CDK2_chembl.csv`** (manual ChEMBL export, 3692 rows) as the primary
  input, re-curated correctly from scratch.
- **Report is out of scope for now.** Build and verify the pipeline first, review
  together, then write. The `results/` discipline in rule 5 applies throughout.

## 4. Pipeline

Each stage is a module in `src/` driven by a thin runner in `scripts/`.
Stages communicate through files, never through in-memory state. Each runs
standalone.

**Notebooks are not the pipeline** (decided 8 Dec). The runners are the
reproducible unit: each writes its numbers to `results/`, which is what rule 5
requires. Stage narration belongs in `docs/` and in the report.

**Exception, added 8 Dec at Luisa's request:** `notebooks/01_results.ipynb` is
a presentation notebook for the defence. It recomputes nothing -- it loads the
committed `results/*.json` and renders the headline numbers and figures. It is
committed **with its outputs**, deliberately breaking the strip-outputs rule,
so it renders on GitHub without anyone having to run it. That rule exists to
keep diff noise down in notebooks that are edited repeatedly; this one is
generated once from committed results. It must still execute top to bottom
from a clean clone, verified with nbconvert before each commit.

```
00_setup       environment.yml, seeds, path config
01_curate      CDK2_chembl.csv -> curated pIC50 dataset + dataset check
02_qsar        scoring function: >=2 model families, scaffold-grouped CV
03_catalogue   ZINC20 subset -> score -> Top 50           [ARM A, baseline]
04_generate    ChemGPT-19M -> fine-tune -> optimise       [ARM B, main]
05_dock        PDB receptor, redock control, dock both Top 50s
06_compare     head-to-head tables and figures
```

### 01 — Curation

- Keep only `Target ChEMBL ID == CHEMBL301`, `Assay Type == B`,
  `Standard Type == IC50`, `Standard Units == nM`.
- **Drop censored measurements** (`Standard Relation` `>` or `<`). The first
  attempt turned `>1000 nM` — an *inactive* — into a hard pIC50 of 6.0.
- Drop rows carrying a `Data Validity Comment`.
- Prefer ChEMBL's curated `pChEMBL Value`; recompute only where absent.
- Standardise: largest fragment, neutralise, canonicalise, deduplicate by median
  with measurement count retained.
- Emit a dataset-check figure and a written provenance note.

### 02 — Scoring function

- Features: ECFP4 (2048 bit) via `rdFingerprintGenerator`, **defined once** in
  `src/features.py` and imported everywhere. Never re-implemented downstream —
  the first attempt used a different fingerprint call in notebook 2 than in
  notebook 1, which would silently corrupt every generated-molecule score.
- **Scaffold-grouped cross-validation**, 5 folds, repeated — not the single
  degenerate split of the first attempt, which placed every singleton scaffold
  in test and produced an unstable R² = 0.42 with no error bar.
- **One model plus a floor**, not a model zoo: a Random Forest against a
  mean-prediction baseline. Revised from "at least two families" on 8 Dec.
  Which regressor wins is not this project's question, and the brief's "two
  methods" is satisfied by the two *arms*. The forest earns its place for a
  concrete reason: spread across trees is a free per-molecule uncertainty, and
  the whole exploitation analysis depends on having one. Effort goes into
  characterising one model, not ranking five at arbitrary defaults.
- **Uncertainty and applicability domain are mandatory**: per-prediction RF
  variance plus Tanimoto distance to the training set. Without these, model
  exploitation can be asserted but not demonstrated.
- Freeze the chosen model to `models/`. Never retrain it downstream.

### 03 / 04 — The two arms, budget-matched

**Budget = number of QSAR scoring calls, equal for both arms.**
**30,000 per arm**; each returns a Top 50 under a shared diversity cap.
Revised down from 100,000 on 8 Dec after measuring generation at 268 ms/molecule
on this CPU: 100k would be 7.4 h of sampling alone, ~13 h for the stage. The
budget is almost entirely a cost on the generative arm (the catalogue scores
100k in minutes). What the comparison needs is an *equal* budget, not a large
one, so 30k buys a one-night run and costs nothing in validity.

- **Arm A, catalogue:** a ZINC20 drug-like, purchasable subset, scored.
- **Arm B, generative:** ChemGPT-19M fine-tuned on CDK2 actives, then
  **optimised against the QSAR** (iterative sample → keep top slice → retrain).

> **Conceptual fix.** The first attempt never optimised against the scoring
> function — it fine-tuned on actives and scored afterwards. That does not test
> the research question, which concerns generation *against* a surrogate under
> equal budget, and it is why exploitation never appeared. The fine-tuned-only
> generator is retained as a **control arm**, not as the generative arm.

The generator's training data must be **disjoint from the catalogue**, or Arm B
is recalling Arm A's molecules. Enforced by assertion.

### 05 — Docking

- Receptor **PDB 1DI8**, chain A, reference ligand DTQ. Chosen because it is
  the only one of four CDK2 co-crystals tested whose crystal pose Vina
  reproduces on the top pose. **At exhaustiveness 32 it passes only 3 of 4
  seeds** (1.00, 1.13, 1.09, 3.62 A); at **exhaustiveness 64 it passes 6 of 6**
  (0.98-1.34 A), which is why 64 is the production setting. Each seed varies
  the ETKDG input conformer *as well as* Vina's search -- varying the search
  alone understates the spread badly. 1H00 was the original default and
  **fails** at 6.3-6.8 A. See docs/02_docking.md.
- Native-ligand coordinates define the box.
- **Re-dock the native ligand as a positive control; accept the setup only if
  RMSD < 2 Å.** Record the value. An uncontrolled docking setup is indefensible.
- Dock Top 50 from each arm, plus known potent actives and decoys, so both arms
  sit on a scale with a known top and bottom.
- Stack (proven on this machine, no Docker): AutoDock Vina 1.2.7 Windows
  binary via subprocess, Meeko 0.8 for receptor and ligand PDBQT, RDKit ETKDGv3
  for conformers, PDBFixer in a separate `pdbfix` env for missing side chains.
- **Never** silence Meeko with `--allow_bad_res`/`--default_altloc` without
  first measuring the flagged residues' distance to the ligand: on 1H00 that
  would have deleted Glu12 (4.2 A) and Lys9 (5.8 A) from the pocket wall.

### 06 — Comparison

Per arm: docking score distribution, SA score, QED, novelty, nearest-neighbour
Tanimoto to the training set, scaffold diversity, fraction inside the
applicability domain, and **QSAR-vs-docking disagreement** (the exploitation
signal). Report effect sizes, not only means.

## 5. The generator, and the bug that must not recur

`ncfrey/ChemGPT-19M` — GPT-Neo, 24 layers, hidden 256, **684-token vocabulary**.
`ChemGPT-4.7M` (hidden 128, identical vocabulary) is the **smoke-test profile**:
validate the whole pipeline on it in minutes, then run 19M overnight.
Measured cost on this machine: fine-tune ~1.5–3 h, generate 10k ~2–5 h.

**Root cause of the first failure.** ChemGPT's vocabulary uses the SELFIES v1.0
alphabet — `[Branch1_1]`, `[Ring1]`, `[Expl=Ring1]`, `[O-expl]`, `[NHexpl]`.
The notebook used `selfies` v2.x, which renamed everything to `[Branch1]`,
`[=Ring1]`, `[O-1]`, `[NH1]`. 28 core grammar tokens were reported "unseen",
`resize_token_embeddings()` gave them random vectors, and the pretrained
chemistry was discarded. Symptoms, all misread as success: 100.00% novelty,
nonsense molecules, 1.2% passing med-chem filters.

**It failed silently because the tokenizer is WordPiece over SELFIES tokens**
(note the `##ch`, `##1_`, `##expl]` pieces). An unknown token is not `[UNK]` and
does not raise — it is shredded into subword fragments. The pipeline completes
and produces confident, wrong numbers.

**The fix, three parts:**

1. **Pin `selfies` to the 1.0.x release whose spellings match the 684-token
   vocabulary.** Determined empirically — install candidates, encode a sample,
   choose the version yielding zero unknown tokens — then pinned.
2. **Strip stereochemistry and isotopes** (`isomericSmiles=False`). The
   vocabulary contains **no `@` tokens at all** and no `[2H]`; PubChem10M was
   flattened before pretraining. Matching that distribution is required. The
   loss of chirality is a genuine limitation and goes in the report.
3. **Never resize the embeddings.** Assert zero unknown tokens and abort
   otherwise.

**Gates, so it cannot recur undetected:**

- **Vocabulary gate** — unknown tokens across the training set must be exactly 0.
- **Round-trip gate** — SMILES → SELFIES → SMILES must return the identical
  canonical SMILES for ≥99% of the training set.
- **Pretrained-model gate** — sample 500 molecules from ChemGPT *before any
  fine-tuning* and measure validity. A correctly wired pretrained model produces
  sensible molecules unaided. This check costs minutes and would have caught the
  original bug immediately.
- **Post-fine-tune gate** — **distribution shift**: nearest-neighbour Tanimoto
  to the fine-tuning set, measured on samples drawn *before* and *after*
  fine-tuning, must rise by >= 0.03 with Mann-Whitney p < 0.01.
  *Revised 8 Dec, approved by Luisa.* The original gate required novelty below
  100%, i.e. that the model reproduce at least one training molecule exactly.
  That is a noisy proxy: chemical space is vast and a correctly fine-tuned
  model can legitimately return 100% novel draws, so the gate could fail a
  working run. The replacement tests the same concern -- did fine-tuning
  actually take effect -- directly and more strictly: it cannot be satisfied
  by a single lucky duplicate. Novelty is still computed and reported as a
  diagnostic.

A gate failure stops the pipeline. It is never worked around.

## 6. Repository layout

```
src/            importable modules, the real logic
notebooks/      thin: call src, render figures, narrate
data/raw/       inputs, read-only, provenance documented
data/processed/ generated, reproducible
models/         frozen scoring function and fine-tuned generator
results/        every number and figure
report/         deliverable (later)
environment.yml pinned
```

`.gitignore` excludes bulky intermediates; anything a claim rests on is
committed.

## 7. Working agreement

- **Branch:** work only on `rebuild-pipeline`. Never commit to `main`, `data` or
  `chemgpt-generation`; never rewrite their history.
- **Commit per working stage**, with the reproducing command in the message.
  Small and verifiable beats one large drop.
- **Strip notebook outputs before commit**, should notebooks ever return (the
  first attempt committed 430 KB of embedded output per notebook).
- **Run it, don't assume it.** Every runner must exit clean before its stage
  is committed, and the numbers in `docs/` come from that run. A stage is not
  done because the code looks right. Compile-check any scripted patch
  (`py_compile`) before running it.
- **Report honestly.** Failed steps, weak results and failed controls go in as
  limitations. Negative results answer the question too — the brief itself calls
  the catalogue "the baseline that is cheap and often wins", so a catalogue win
  is a perfectly good finding and must not be engineered away.
- **Luisa has to defend this on 15 Dec.** Every non-obvious choice gets a
  one-paragraph plain-language justification beside it in the notebook. Code
  that cannot be explained in the defence is a liability regardless of quality.
- **Ask before:** force-pushing, touching other branches, deleting data, or
  starting a long unattended run.

## 8. Defaults chosen without instruction — override freely

| item | default | why |
|---|---|---|
| Budget | 30,000 QSAR scoring calls per arm | equal budget is what matters, not a large one; 100k would be a 13 h generative run (measured) |
| Catalogue | ZINC20 drug-like, in-stock subset, sampled to budget | the brief names ZINC20 |
| Receptor | PDB 1DI8 / DTQ | the only CDK2 structure of four tested that passes the redock control |
| Generator | ChemGPT-19M (4.7M for smoke tests) | largest ChemGPT that runs overnight on this CPU |

## 9. Definition of done

- [ ] `environment.yml` reproduces the environment from clean
- [ ] Every stage runner executes from a fresh clone, no manual steps
- [ ] Curation filtered, documented, provenance recorded
- [ ] Scoring function: ≥2 families, grouped CV with error bars, uncertainty
- [ ] All four generator gates pass and are recorded
- [ ] Both arms run at an equal, explicitly reported budget
- [ ] Docking positive control passes, RMSD recorded
- [ ] Head-to-head comparison with figures and statistics
- [ ] Limitations stated plainly, including lost stereochemistry
- [ ] Pipeline verified end to end on this machine
