"""Validate candidate CDK2 receptors by redocking their crystal ligand.

A docking setup that cannot rebuild a pose it already knows cannot be trusted
to rank poses it does not know. This script runs that control over several
CDK2 co-crystal structures and records the outcome.

    conda run -n bioinf-cdk2 python scripts/validate_docking.py

Writes results/docking_validation.json. The chosen receptor is whichever
reproduces its crystal pose within 2.0 A on the TOP pose -- not best-of-N,
because in production the top pose is what gets used.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from rdkit import Chem

from src import config, docking

# (pdb id, ligand code) -- CDK2 co-crystals with a full-occupancy, drug-like ligand
CANDIDATES = [
    ("1H00", "FAP"),   # 1.60 A, but a half-occupancy racemate with a floppy tail
    ("1OIT", "HDT"),   # 1.60 A
    ("1KE7", "LS3"),   # 2.00 A, a classic CDK2 docking benchmark
    ("1DI8", "DTQ"),   # 2.20 A, 4-anilinoquinazoline
]
#: Phase 1 -- screen all candidates cheaply to find which receptor is usable.
SEEDS = [42, 1, 7, 2024]
SCREEN_EXHAUSTIVENESS = 32
#: Phase 2 -- confirm the survivor with more sampling and more seeds.
#: Each seed varies BOTH the ETKDG input conformer and Vina's search, so this
#: measures the whole pipeline's reproducibility, not just the search.
CONFIRM_SEEDS = [42, 1, 7, 2024, 31337, 5]
CONFIRM_EXHAUSTIVENESS = 64


def validate(pdb_id: str, lig: str) -> dict:
    print(f"\n{'=' * 60}\n{pdb_id} / {lig}\n{'=' * 60}")
    rec_dir = config.DOCKING / "receptor"
    pose_dir = config.DOCKING / "poses" / pdb_id
    pose_dir.mkdir(parents=True, exist_ok=True)

    pdb = docking.fetch_pdb(pdb_id)
    n_atoms = docking.extract_protein(pdb, rec_dir / f"{pdb_id}_protein.pdb",
                                      chain=config.RECEPTOR_CHAIN)
    fixed = rec_dir / f"{pdb_id}_fixed.pdb"
    log = docking.repair_structure(rec_dir / f"{pdb_id}_protein.pdb", fixed)
    rebuilt = next((l for l in log.splitlines() if l.startswith("rebuild")), "")
    print(f"  {n_atoms} protein atoms | {rebuilt}")

    crystal = rec_dir / f"{pdb_id}_{lig}_crystal.sdf"
    mol = docking.extract_crystal_ligand(pdb, lig, crystal, chain=config.RECEPTOR_CHAIN)
    smiles = Chem.MolToSmiles(mol)
    n_rot = Chem.rdMolDescriptors.CalcNumRotatableBonds(mol)
    print(f"  ligand {smiles}")
    print(f"  {mol.GetNumAtoms()} heavy atoms, {n_rot} rotatable bonds")

    receptor_pdbqt, box = docking.prepare_receptor(fixed, rec_dir / pdb_id, crystal)

    def run(seeds, exh, tag):
        rows = []
        for seed in seeds:
            top, rmsds, affinities = docking.redock_rmsd(
                receptor_pdbqt, box, crystal, pose_dir / f"{tag}_seed{seed}",
                seed=seed, exhaustiveness=exh)
            rows.append({"seed": seed, "top_rmsd": round(top, 2),
                         "best_rmsd": round(min(rmsds), 2),
                         "top_affinity": affinities[0] if affinities else None})
            print(f"    exh {exh:<4} seed {seed:<6} top {top:5.2f} A   "
                  f"best-of-{len(rmsds)} {min(rmsds):5.2f} A")
        return rows

    screen = run(SEEDS, SCREEN_EXHAUSTIVENESS, "screen")
    tops = [s["top_rmsd"] for s in screen]
    n_pass = sum(t < docking.RMSD_PASS for t in tops)
    print(f"  --> screen (exh {SCREEN_EXHAUSTIVENESS}): {n_pass}/{len(tops)} seeds under "
          f"{docking.RMSD_PASS} A, range {min(tops):.2f}-{max(tops):.2f}")

    return {"pdb_id": pdb_id, "ligand": lig, "smiles": smiles,
            "heavy_atoms": mol.GetNumAtoms(), "rotatable_bonds": n_rot,
            "box": docking.box_from_ligand(crystal), "seeds": screen,
            "top_rmsd_range": [min(tops), max(tops)],
            "seeds_passing": n_pass, "passed": n_pass == len(tops),
            "_runner": run}


def confirm(entry: dict) -> dict:
    """Re-run the best candidate with more sampling and more seeds."""
    print(f"\n{'=' * 60}\nCONFIRM {entry['pdb_id']} at exhaustiveness "
          f"{CONFIRM_EXHAUSTIVENESS}\n{'=' * 60}")
    rows = entry.pop("_runner")(CONFIRM_SEEDS, CONFIRM_EXHAUSTIVENESS, "confirm")
    tops = [r["top_rmsd"] for r in rows]
    n_pass = sum(t < docking.RMSD_PASS for t in tops)
    print(f"  --> confirm: {n_pass}/{len(tops)} seeds under {docking.RMSD_PASS} A, "
          f"range {min(tops):.2f}-{max(tops):.2f}")
    return {"exhaustiveness": CONFIRM_EXHAUSTIVENESS, "seeds": rows,
            "top_rmsd_range": [min(tops), max(tops)],
            "seeds_passing": n_pass, "n_seeds": len(tops),
            "passed": n_pass == len(tops)}


def main() -> None:
    config.ensure_dirs()
    results = []
    for pdb_id, lig in CANDIDATES:
        try:
            results.append(validate(pdb_id, lig))
        except Exception as exc:  # a candidate failing is data, not a crash
            print(f"  ERROR: {exc}")
            results.append({"pdb_id": pdb_id, "ligand": lig,
                            "error": str(exc), "passed": False})

    # Best candidate = most seeds passing, tie-broken by the worst RMSD seen.
    ranked = sorted((r for r in results if "error" not in r),
                    key=lambda r: (-r["seeds_passing"], r["top_rmsd_range"][1]))
    confirmation = None
    chosen = None
    if ranked:
        best = ranked[0]
        confirmation = confirm(best)
        confirmation["pdb_id"] = best["pdb_id"]
        chosen = best["pdb_id"] if confirmation["passed"] else None
    for r in results:
        r.pop("_runner", None)

    payload = {
        "criterion": f"top-pose heavy-atom RMSD < {docking.RMSD_PASS} A on every seed",
        "note": ("Each seed varies the ETKDG input conformer AND Vina's search, so "
                 "this measures reproducibility of the whole pipeline. Phase 1 "
                 "screens candidates cheaply; phase 2 confirms the survivor with "
                 "more sampling."),
        "screen": {"seeds": SEEDS, "exhaustiveness": SCREEN_EXHAUSTIVENESS},
        "box_padding": docking.BOX_PADDING,
        "candidates": results,
        "confirmation": confirmation,
        "chosen": chosen,
    }
    out = config.RESULTS / "docking_validation.json"
    out.write_text(json.dumps(payload, indent=2))

    print(f"\n{'=' * 60}\nSUMMARY")
    for r in results:
        if "error" in r:
            print(f"  {r['pdb_id']}/{r['ligand']}: ERROR {r['error'][:60]}")
            continue
        lo, hi = r["top_rmsd_range"]
        print(f"  {r['pdb_id']}/{r['ligand']}: top {lo:.2f}-{hi:.2f} A  "
              f"({r['heavy_atoms']} heavy, {r['rotatable_bonds']} rot)  "
              f"{r['seeds_passing']}/{len(SEEDS)} seeds pass")
    if confirmation:
        lo, hi = confirmation["top_rmsd_range"]
        print(f"  confirm {confirmation['pdb_id']} @ exh {confirmation['exhaustiveness']}: "
              f"{lo:.2f}-{hi:.2f} A, {confirmation['seeds_passing']}/"
              f"{confirmation['n_seeds']} seeds pass")
    print(f"\nchosen receptor: {payload['chosen']}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
