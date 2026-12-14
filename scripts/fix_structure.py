"""Rebuild missing protein side-chain atoms and add hydrogens.

MUST run in the `pdbfix` conda environment, not the project environment:

    conda create -n pdbfix -c conda-forge pdbfixer openmm python=3.11 -y
    conda run -n pdbfix python scripts/fix_structure.py in.pdb out.pdb

PDBFixer depends on OpenMM, which is kept out of the pinned project
environment. src.docking.repair_structure invokes this through `conda run`.

Missing *residues* (disordered loops) are reported but NOT rebuilt: inventing
a loop the crystallographers could not resolve would add fictional structure
next to the binding site.
"""
import sys

from pdbfixer import PDBFixer
from openmm.app import PDBFile


def main(src: str, out: str, ph: float = 7.4) -> None:
    fixer = PDBFixer(filename=src)
    fixer.removeHeterogens(keepWater=False)

    fixer.findMissingResidues()
    if fixer.missingResidues:
        print(f"missing residue stretches (reported, not rebuilt): {dict(fixer.missingResidues)}")
    fixer.missingResidues = {}

    fixer.findNonstandardResidues()
    if fixer.nonstandardResidues:
        print(f"nonstandard residues: {fixer.nonstandardResidues}")

    fixer.findMissingAtoms()
    n = sum(len(v) for v in fixer.missingAtoms.values())
    print(f"rebuild {n} missing heavy atoms across {len(fixer.missingAtoms)} residues")
    for res, atoms in fixer.missingAtoms.items():
        print(f"   {res.name}{res.id}: {[a.name for a in atoms]}")

    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(ph)
    with open(out, "w") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)
    print(f"wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
