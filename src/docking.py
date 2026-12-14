"""Docking with AutoDock Vina: receptor preparation, ligand prep, redocking.

Docking is the independent judge in this project. Both arms are optimised
against the QSAR surrogate, so the surrogate cannot decide which arm won;
docking is a physics-based second opinion that neither arm could game.

A docking setup is only usable once it reproduces a known crystal pose.
``redock_rmsd`` measures that. See ``docs/02_docking.md`` for the four CDK2
structures tested and why 1DI8 was chosen.

External pieces, both outside the conda environment:

* ``docking/bin/vina.exe`` — fetch with ``scripts/fetch_vina.py``
* ``scripts/fix_structure.py`` — rebuilds missing side chains, and must run in
  the separate ``pdbfix`` environment (PDBFixer/OpenMM), so it is invoked
  through ``conda run``.
"""
from __future__ import annotations

import subprocess
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

from . import config

RDLogger.DisableLog("rdApp.*")

VINA_BIN = config.DOCKING / "bin" / ("vina.exe" if sys.platform == "win32" else "vina")
SCRIPTS = Path(sys.executable).parent / "Scripts"
MK_PREPARE_RECEPTOR = SCRIPTS / "mk_prepare_receptor.exe"
MK_PREPARE_LIGAND = SCRIPTS / "mk_prepare_ligand.exe"
MK_EXPORT = SCRIPTS / "mk_export.exe"

#: Side of the docking box = ligand extent + 2 * PADDING, in angstrom.
BOX_PADDING = 4.0
#: Passed to Vina. 64, not the default 8 or the usual 32: measured on the
#: 1DI8 redock control, exhaustiveness 32 reproduced the crystal pose on only
#: 3 of 4 seeds (one landed at 3.62 A), while 64 passed 6 of 6 (0.98-1.34 A).
#: Costs roughly 1.5 min per ligand on 8 cores. See docs/02_docking.md.
EXHAUSTIVENESS = 64
#: A redock must land within this RMSD of the crystal pose for the setup to be used.
RMSD_PASS = 2.0


class DockingError(RuntimeError):
    """Raised when an external docking tool fails."""


def _run(cmd: list[str]) -> str:
    result = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    return result.stdout + result.stderr


# --------------------------------------------------------------------------
# structures
# --------------------------------------------------------------------------

def fetch_pdb(pdb_id: str, dest_dir: Path | None = None) -> Path:
    """Download a PDB entry, skipping the download if it is already present."""
    dest_dir = dest_dir or (config.DOCKING / "raw")
    dest_dir.mkdir(parents=True, exist_ok=True)
    path = dest_dir / f"{pdb_id}.pdb"
    if not path.exists():
        urllib.request.urlretrieve(
            f"https://files.rcsb.org/download/{pdb_id}.pdb", path
        )
    return path


def fetch_ligand_template(lig_code: str, dest_dir: Path | None = None) -> Path:
    """Download the idealised ligand from the PDB chemical component dictionary.

    Needed because a PDB file carries coordinates but no bond orders.
    """
    dest_dir = dest_dir or (config.DOCKING / "raw")
    dest_dir.mkdir(parents=True, exist_ok=True)
    path = dest_dir / f"{lig_code}_ideal.sdf"
    if not path.exists():
        urllib.request.urlretrieve(
            f"https://files.rcsb.org/ligands/download/{lig_code}_ideal.sdf", path
        )
    return path


def extract_protein(pdb_path: Path, out_path: Path, chain: str = "A") -> int:
    """Write protein ATOM records for one chain, dropping waters and ligands."""
    lines = [
        l for l in pdb_path.read_text().splitlines()
        if l.startswith("ATOM") and l[21] == chain
    ]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\nEND\n")
    return len(lines)


def repair_structure(pdb_in: Path, pdb_out: Path, env: str = "pdbfix") -> str:
    """Rebuild missing side-chain heavy atoms and add hydrogens at pH 7.4.

    Runs in a separate conda environment because PDBFixer pulls in OpenMM,
    which would destabilise the pinned main environment.

    Missing *loops* are reported but deliberately not rebuilt: modelling a
    disordered activation loop de novo would invent structure that the
    crystallographers could not see.
    """
    script = config.ROOT / "scripts" / "fix_structure.py"
    out = _run(["conda", "run", "-n", env, "python", str(script),
                str(pdb_in), str(pdb_out)])
    if not pdb_out.exists():
        raise DockingError(f"PDBFixer failed:\n{out[-2000:]}")
    return out


def extract_crystal_ligand(
    pdb_path: Path, lig_code: str, out_sdf: Path, chain: str = "A"
) -> Chem.Mol:
    """Recover the crystal ligand pose with correct bond orders, stereo removed.

    Stereochemistry is stripped to match the rest of the pipeline, which is
    constrained by ChemGPT's stereo-free vocabulary (see docs/00_environment.md).
    """
    template = Chem.MolFromMolFile(str(fetch_ligand_template(lig_code)), removeHs=True)
    if template is None:
        raise DockingError(f"no component template for {lig_code}")
    template = Chem.MolFromSmiles(Chem.MolToSmiles(template, isomericSmiles=False))

    block = [
        l for l in pdb_path.read_text().splitlines()
        if l.startswith("HETATM") and l[17:20].strip() == lig_code and l[21] == chain
    ]
    if not block:
        raise DockingError(f"ligand {lig_code} not found in chain {chain}")
    mol = Chem.MolFromPDBBlock("\n".join(block) + "\nEND\n", removeHs=True, sanitize=False)
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
    except Exception as exc:
        raise DockingError(f"bond-order assignment failed for {lig_code}: {exc}")
    Chem.RemoveStereochemistry(mol)

    out_sdf.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(out_sdf))
    writer.write(mol)
    writer.close()
    return mol


# --------------------------------------------------------------------------
# preparation
# --------------------------------------------------------------------------

def prepare_receptor(fixed_pdb: Path, basename: Path, enveloping_sdf: Path,
                     padding: float = BOX_PADDING) -> tuple[Path, Path]:
    """Build the receptor PDBQT and a Vina box enclosing the reference ligand."""
    box = basename.with_name(f"{basename.name}_box.txt")
    out = _run([MK_PREPARE_RECEPTOR, "--read_pdb", fixed_pdb, "-o", basename,
                "-p", "--box_enveloping", enveloping_sdf,
                "--padding", padding, "-v", box])
    pdbqt = basename.with_suffix(".pdbqt")
    if not pdbqt.exists():
        raise DockingError(f"receptor preparation failed:\n{out[-2000:]}")
    return pdbqt, box


def prepare_ligand(smiles: str, out_pdbqt: Path, seed: int = config.SEED) -> Path:
    """SMILES -> 3D conformer -> PDBQT.

    Every docked molecule travels this path, including the redock control, so
    the control exercises the production pipeline rather than a shortcut.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise DockingError(f"unparseable SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise DockingError(f"3D embedding failed: {smiles}")
    AllChem.MMFFOptimizeMolecule(mol)

    out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    tmp_sdf = out_pdbqt.with_suffix(".sdf")
    writer = Chem.SDWriter(str(tmp_sdf))
    writer.write(mol)
    writer.close()

    out = _run([MK_PREPARE_LIGAND, "-i", tmp_sdf, "-o", out_pdbqt])
    if not out_pdbqt.exists():
        raise DockingError(f"ligand preparation failed:\n{out[-1000:]}")
    return out_pdbqt


# --------------------------------------------------------------------------
# docking
# --------------------------------------------------------------------------

@dataclass
class DockingResult:
    affinities: list[float]
    poses_sdf: Path

    @property
    def best_affinity(self) -> float:
        return self.affinities[0] if self.affinities else float("nan")


def dock(receptor_pdbqt: Path, ligand_pdbqt: Path, box: Path, out_pdbqt: Path,
         *, exhaustiveness: int = EXHAUSTIVENESS, seed: int = config.SEED,
         cpu: int = 8, num_modes: int = 9) -> DockingResult:
    """Run Vina and return the pose affinities, best first."""
    if not VINA_BIN.exists():
        raise DockingError(f"Vina not found at {VINA_BIN}; run scripts/fetch_vina.py")
    out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    stdout = _run([VINA_BIN, "--receptor", receptor_pdbqt, "--ligand", ligand_pdbqt,
                   "--config", box, "--exhaustiveness", exhaustiveness,
                   "--seed", seed, "--cpu", cpu, "--num_modes", num_modes,
                   "--out", out_pdbqt])
    if not out_pdbqt.exists():
        raise DockingError(f"Vina failed:\n{stdout[-2000:]}")

    affinities: list[float] = []
    for line in stdout.splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0].isdigit():
            try:
                affinities.append(float(parts[1]))
            except ValueError:
                pass

    poses_sdf = out_pdbqt.with_suffix(".sdf")
    _run([MK_EXPORT, out_pdbqt, "-s", poses_sdf])
    return DockingResult(affinities, poses_sdf)


def pose_rmsds(poses_sdf: Path, reference_sdf: Path) -> list[float]:
    """Symmetry-corrected heavy-atom RMSD of each pose, without superposition.

    No alignment: the question is whether the pose sits where the crystal
    ligand sits, not whether it has a similar shape somewhere else.
    """
    ref = Chem.RemoveHs(Chem.MolFromMolFile(str(reference_sdf)))
    poses = [Chem.RemoveHs(m) for m in Chem.SDMolSupplier(str(poses_sdf), removeHs=True) if m]
    return [rdMolAlign.CalcRMS(p, ref) for p in poses]


def redock_rmsd(receptor_pdbqt: Path, box: Path, crystal_sdf: Path, workdir: Path,
                *, seed: int = config.SEED, exhaustiveness: int = EXHAUSTIVENESS
                ) -> tuple[float, list[float], list[float]]:
    """The positive control: can the setup rebuild a pose it already knows?

    Rebuilds the ligand from SMILES (discarding the crystal conformation),
    docks it, and measures how far the top pose lands from the crystal.
    Returns ``(top_rmsd, all_rmsds, affinities)``.
    """
    ref = Chem.MolFromMolFile(str(crystal_sdf))
    smiles = Chem.MolToSmiles(ref, isomericSmiles=False)
    ligand = prepare_ligand(smiles, workdir / "redock_input.pdbqt", seed=seed)
    result = dock(receptor_pdbqt, ligand, box, workdir / "redock.pdbqt",
                  exhaustiveness=exhaustiveness, seed=seed)
    rmsds = pose_rmsds(result.poses_sdf, crystal_sdf)
    return (rmsds[0] if rmsds else float("nan")), rmsds, result.affinities


def box_from_ligand(sdf: Path, padding: float = BOX_PADDING) -> dict[str, float]:
    """Vina box centred on a ligand, sized to its extent plus padding."""
    mol = Chem.MolFromMolFile(str(sdf))
    conf = mol.GetConformer()
    xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
    centre = xyz.mean(axis=0)
    size = (xyz.max(axis=0) - xyz.min(axis=0)) + 2 * padding
    return {"center_x": round(float(centre[0]), 3), "center_y": round(float(centre[1]), 3),
            "center_z": round(float(centre[2]), 3), "size_x": round(float(size[0]), 1),
            "size_y": round(float(size[1]), 1), "size_z": round(float(size[2]), 1)}
