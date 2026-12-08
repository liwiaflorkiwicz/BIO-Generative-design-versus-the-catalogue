# Stage 05 (spike) — Docking setup and receptor validation

Date: 8 Dec 2026. Machine: Ryzen 7 5700U, 8 cores, Windows 11, no CUDA.

Docking is the **independent judge** in this project. Both arms are optimised
against the QSAR surrogate, so the surrogate cannot decide which arm won.

## Toolchain — native Windows, no Docker

| step | tool | note |
|---|---|---|
| receptor repair | PDBFixer 1.x + OpenMM 8.6.1 | separate `pdbfix` conda env |
| receptor → PDBQT | Meeko 0.8.0 (`mk_prepare_receptor`) | needs `gemmi` |
| ligand 3D | RDKit ETKDGv3 + MMFF | |
| ligand → PDBQT | Meeko (`mk_prepare_ligand`) | needs explicit Hs with coordinates |
| docking | **AutoDock Vina 1.2.7**, official Windows binary | `scripts/fetch_vina.py` |
| RMSD | RDKit `rdMolAlign.CalcRMS` | symmetry-corrected, **no superposition** |

Docker turned out to be unnecessary. The only wrinkle is that OpenMM needs its
`Library/bin` on PATH, so the repair step is invoked through `conda run`
(a bare `python.exe` path exits 127 with a DLL load failure).

## Receptor preparation

1. Keep protein `ATOM` records for chain A; drop waters, ligands and the ACE cap.
2. PDBFixer rebuilds **missing side-chain heavy atoms** and adds hydrogens at pH 7.4.
3. Missing *residues* (disordered loops) are reported but **not** rebuilt —
   inventing an unresolved activation loop next to the binding site would be
   fabricating structure.
4. Meeko writes the rigid receptor PDBQT and a box enclosing the crystal
   ligand with 4 Å padding.

### Why the repair step is not optional

On 1H00, Meeko initially refused with 17 incomplete residues and 15 with
alternate locations. The tempting fix is `--allow_bad_res --default_altloc A`,
which deletes the offenders. Measuring their distance to the ligand first:

| residue | min. distance to ligand | problem |
|---|---|---|
| **Glu12** | **4.2 Å** | incomplete — would have been deleted |
| **Lys9** | **5.8 Å** | incomplete — would have been deleted |
| **Lys89** | **2.1 Å** | alternate locations |
| **Asp145** | **2.9 Å** | alternate locations — the catalytic DFG aspartate |

Those flags would have silently removed part of the pocket wall. PDBFixer
rebuilt 72 side-chain atoms across 17 residues instead.

## The positive control

A setup that cannot rebuild a pose it already knows cannot be trusted to rank
poses it does not know. The control:

1. take the crystal ligand, **discard its conformation**, keep only the SMILES;
2. rebuild 3D with ETKDG — *the same path every production ligand takes*;
3. dock, and measure heavy-atom RMSD of the **top** pose from the crystal pose.

Top pose, not best-of-N: in production, the top pose is what gets used.
Threshold: **RMSD < 2.0 Å**, the field standard.

## Results — four CDK2 co-crystals

Exhaustiveness 32, 4 Å padding, seed 42:

| PDB | ligand | resolution | heavy atoms | rot. bonds | top-pose RMSD | best-of-9 | verdict |
|---|---|---|---|---|---|---|---|
| 1H00 | FAP | 1.60 Å | 30 | 7 | 9.16 Å | 2.98 Å | **fail** |
| 1OIT | HDT | 1.60 Å | 26 | 4 | 2.68 Å | 1.11 Å | correct pose found, mis-ranked |
| 1KE7 | LS3 | 2.00 Å | 28 | 3 | 6.57 Å | 2.34 Å | **fail** |
| **1DI8** | **DTQ** | 2.20 Å | 22 | 4 | **1.00 Å** | 1.00 Å | **PASS** |

Reproducible artifact: `results/docking_validation.json`.

### 1H00 was the original default, and it does not work

1H00 was chosen initially because DUD-E uses it. Investigating the 9.16 Å failure:

- the docked pose is in the **right pocket** — centroid only 1.81 Å from the
  crystal ligand, contacting the canonical CDK2 hinge (Ile10, Glu81, Leu83,
  Lys33, Ala144, Asp145);
- the molecule is **flipped end-to-end** within that pocket;
- scoring the crystal pose directly gives −4.50 kcal/mol, and locally
  minimising it gives **−6.47 kcal/mol with only 0.93 Å drift** — so the
  crystal pose is a genuine local minimum and the receptor is sound;
- but global docking finds **−8.31 kcal/mol** in the flipped orientation.

Vina simply prefers the wrong pose by ~1.8 kcal/mol. Raising exhaustiveness to
64 and tightening the box did not change the ranking. The ligand is a poor
reference: elongated with pseudo-symmetric aryl ends, a floppy tail, and
modelled as a **half-occupancy racemate** (FAP/FCP, 0.5 each, centroids 0.4 Å
apart).

### 1DI8 is robust, not lucky

| seed | 42 | 1 | 7 | 2024 | 31337 |
|---|---|---|---|---|---|
| top-pose RMSD | 1.00 Å | 0.98 Å | 0.96 Å | 1.01 Å | 1.01 Å |

DTQ is a 4-anilinoquinazoline — a rigid, classic ATP-competitive kinase
chemotype, full occupancy, 4 rotatable bonds.

**Chosen receptor: PDB 1DI8, chain A, reference ligand DTQ.**

## Honest caveats

1. **The receptor was selected partly because it passes.** Validating a
   docking setup by redocking and proceeding only with a validated one is
   standard practice, but all four attempts are reported above rather than
   only the winner.
2. **Resolution drops from 1.60 Å (1H00) to 2.20 Å (1DI8).** A validated 2.20 Å
   structure beats an unvalidated 1.60 Å one.
3. **Vina reproduced the crystal pose in only 1 of 4 CDK2 structures tested.**
   This is a finding in its own right and belongs in the report: docking scores
   should be read as a **distribution-level** comparison between the two arms,
   not as per-molecule truth. It is an argument for comparing arms on score
   distributions with effect sizes, which is what stage 06 does.
4. **Waters removed, receptor rigid, stereochemistry flattened.** Standard
   simplifications, each with a cost; the flattening is forced by ChemGPT's
   vocabulary (`docs/00_environment.md`).
5. **DUD-E decoys are still usable.** They are a property-matched ligand set
   and do not require DUD-E's receptor.

## Cost

Receptor prep ~30 s. One docking run at exhaustiveness 32 on 8 cores: **~45 s**.
Docking 100 ligands (Top 50 from each arm) is therefore well under two hours.

## Reproducing

```bash
python scripts/fetch_vina.py
conda create -n pdbfix -c conda-forge pdbfixer openmm python=3.11 -y
conda run -n bioinf-cdk2 python scripts/validate_docking.py
```
