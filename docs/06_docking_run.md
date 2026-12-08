# Stage 05 — Docking both arms

Reproduce:

```bash
python scripts/run_docking.py --smoke    # 12 ligands, ~25 min
python scripts/run_docking.py            # 140 ligands, ~3 h
```

Outputs: `results/05_docking_report.json`,
`data/processed/docking_results.csv`, poses under `docking/poses/`.

Receptor selection and the redock validation are in
[`02_docking.md`](02_docking.md); this document covers the production run.

> **Results section is pending the run** — it will be filled from
> `results/05_docking_report.json`, not typed by hand.

## Why docking decides, and not the QSAR

Both arms were scored and ranked by the same QSAR, and Arm B *optimised
against* it directly. Deciding the contest on that score would reward
whichever arm gamed the surrogate harder — the exact error this project
exists to expose. Stage 02 measured how gameable the surrogate is: on 612
held-out known inactives it predicted a mean pIC50 of 5.96 against a mean
measured upper bound of 4.84, scoring **99.7% of them above their own
measured bound**.

Docking does not share those failure modes. It never saw the training
labels, and it evaluates 3D shape and complementarity to the real pocket
rather than 2D fingerprint similarity. It is an *independent* judge — which
is not the same as a *reliable* one, hence the controls below.

## Setup

| | |
|---|---|
| receptor | **PDB 1DI8**, chain A, repaired with PDBFixer |
| reference ligand | DTQ (4-anilinoquinazoline) |
| box | native-ligand extents + 4 Å padding |
| engine | AutoDock Vina 1.2.7, `--exhaustiveness 64`, `--cpu 8`, 9 modes |
| conformers | RDKit ETKDGv3, seed 42 |
| ligand prep | Meeko 0.8, explicit Hs added with coordinates |

**Exhaustiveness 64, not Vina's default 8 or the usual 32.** At 32 the
redock control reproduced the crystal pose on only 3 of 4 seeds, one landing
at 3.62 Å; at 64 it passes 6 of 6 (1.00–1.34 Å). The cost is roughly
1.3 min/ligand on 8 cores.

**PDBFixer is mandatory.** Meeko's `--allow_bad_res` would silently delete
Glu12 (4.2 Å from the ligand) and Lys9 (5.8 Å) from the pocket wall, and
Lys89 (2.1 Å) and Asp145 (2.9 Å — the catalytic DFG aspartate) carry
alternate locations that must be resolved rather than dropped.

## The positive control runs first

Before any arm is docked, the crystal ligand is re-docked from SMILES — new
conformer, full search — and the stage **aborts** unless the top pose is
within 2.0 Å of the crystallographic pose. An uncontrolled docking setup is
indefensible: without this, a systematically wrong box or a mis-protonated
receptor produces confident numbers that mean nothing.

Measured in this run: **1.00 Å**, affinity −8.99 kcal/mol.

## Four groups, not two

| group | n | role |
|---|---|---|
| `catalogue` | 50 | Arm A |
| `generative` | 50 | Arm B |
| `known_actives` | 20 | most potent curated compounds — the **ceiling** |
| `known_inactives` | 20 | held-out censored inactives — the **floor** |

The controls are not decoration. A difference between the arms is
uninterpretable without them: nothing tells you whether −9 kcal/mol is good
for this pocket, or whether the gap between the arms is large or trivial on
the scale the method can resolve.

More importantly, they test **the judge itself**. Docking's "scoring power"
— ranking actives above property-matched inactives — is famously its
weakest aspect. If `known_actives` do not dock better than `known_inactives`,
then docking cannot separate the arms either, and the head-to-head must be
reported with that caveat rather than as a verdict. Stage 06 tests this
first, before looking at the arms.

The 12-ligand smoke run gave an early warning: 3 known inactives averaged
−9.63 kcal/mol against 3 known actives at −9.12. At n=3 that is noise, but
it is the right thing to be nervous about.

## Robustness

- **Resumable.** Every ligand's result is cached to
  `docking/docking_cache.json` after it completes; re-running skips what is
  already done. Delete the cache to force a clean re-dock.
- **A failed ligand is data.** Molecules that will not embed or prepare are
  recorded with their error and reported as attrition per group — never
  dropped silently from the denominator. Generated molecules are the likely
  source, since strained rings and unusual valences defeat ETKDG more often
  than catalogue stock does.
- **Offline after the first run.** The only network call is a one-time RCSB
  fetch, cached in `docking/raw/`.

## Results

208 minutes of compute for 140 ligands. Redock control **1.00 A**.

| group | docked | mean | median | best |
|---|---|---|---|---|
| catalogue | **50/50** | -8.463 | -8.37 | -10.71 |
| generative | **47/50** | -8.926 | -8.90 | -10.74 |
| known_actives | 20/20 | -9.381 | -9.44 | -11.95 |
| known_inactives | 20/20 | -9.249 | -9.33 | -10.76 |

### Attrition

**Three generative molecules could not be docked**, all with the same core
and all failing at `3D embedding failed`:

```
CC(C)COC(=O)c1cc2ccc1NC(=O)C2=CNc1ccc(S(N)(=O)=O)cc1
CC(C)CC(C)OC(=O)c1cc2ccc1NC(=O)C2=CNc1ccc(S(N)(=O)=O)cc1
CC(C)CC(=O)c1cc2ccc1NC(=O)C2=CNc1ccc(S(N)(=O)=O)cc1
```

`c1cc2ccc1NC(=O)C2=` puts a three-atom bridge across two non-adjacent
benzene carbons: a severely strained bridged aromatic that RDKit's ETKDG
cannot embed. These are valid SMILES for molecules that **cannot exist in
three dimensions**. The QSAR scored them highly because ECFP4 fingerprints
encode 2D connectivity and know nothing about geometry.

The catalogue lost none — its molecules are purchasable compounds that
physically exist. That all three failures share one scaffold also fits the
mode collapse measured in stage 04.

Arm B is therefore compared at n=47 against the catalogue's n=50, reported
rather than hidden.

### A note on timing

Generative ligands took ~2.4 min each against the catalogue's ~1.3. Vina's
cost scales with rotatable bonds and molecular size, so the docking clock
independently corroborates what the descriptors said: Arm B's molecules are
larger and floppier.

## Limitations

1. **Docking scores are not binding free energies.** Vina's function is an
   empirical approximation; ±1–2 kcal/mol error against experiment is
   normal.
2. **Rigid receptor.** One conformation of a flexible kinase; CDK2's
   activation loop moves.
3. **No explicit water, no entropy** beyond Vina's implicit terms.
4. **Scoring power is the weak axis** — see the judge validation in stage 06.
5. **A single pose per ligand** is taken as its score (the top mode), which
   discards information about pose uncertainty.
