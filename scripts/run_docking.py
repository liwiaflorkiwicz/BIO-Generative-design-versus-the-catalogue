"""Stage 05: dock both arms against CDK2, with controls at both ends.

    python scripts/run_docking.py              # both arms + controls
    python scripts/run_docking.py --smoke      # 3 molecules per group

This is the **independent judge**. Both arms were optimised against the QSAR,
so deciding between them on the QSAR score would reward whichever arm
exploited the surrogate harder -- the exact error this project exists to
expose. Docking does not share the QSAR's failure modes: it sees 3D shape and
the real pocket, and it never saw the training labels.

Four groups are docked so neither arm floats free of a scale:

  catalogue       Arm A Top 50
  generative      Arm B Top 50
  known_actives   the 20 most potent curated compounds -- the ceiling
  known_inactives 20 of the held-out censored inactives -- the floor

Without the last two a difference between arms is uninterpretable: there is
no way to know whether -9 kcal/mol is good. With them, both arms sit on a
scale with a measured top and bottom.

Resumable: every ligand's result is cached, so an interrupted run continues
where it stopped rather than repeating hours of docking.
"""
import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import pandas as pd

from src import config, docking

N_CONTROL = 20


def build_receptor(verbose: bool = True) -> tuple[Path, Path, Path]:
    """Fetch, repair and prepare 1DI8. Cached between runs."""
    rec_dir = config.DOCKING / "receptor"
    rec_dir.mkdir(parents=True, exist_ok=True)
    pdb_id, lig = config.RECEPTOR_PDB, config.RECEPTOR_LIGAND
    # These names must match exactly what docking.prepare_receptor writes
    # (see src/docking.py: "<name>_box.txt", not "<name>.box.txt"). Getting
    # this wrong does not break anything -- it just silently misses the cache
    # and re-fetches the PDB and re-runs PDBFixer on every single run, which
    # also makes the stage need internet when it should not.
    receptor_pdbqt = rec_dir / f"{pdb_id}.pdbqt"
    box = rec_dir / f"{pdb_id}_box.txt"
    crystal = rec_dir / f"{pdb_id}_{lig}.sdf"

    if receptor_pdbqt.exists() and box.exists() and crystal.exists():
        if verbose:
            print(f"receptor {pdb_id} already prepared")
        return receptor_pdbqt, box, crystal

    if verbose:
        print(f"preparing receptor {pdb_id} chain {config.RECEPTOR_CHAIN}")
    raw = docking.fetch_pdb(pdb_id)
    protein = rec_dir / f"{pdb_id}_protein.pdb"
    docking.extract_protein(raw, protein, chain=config.RECEPTOR_CHAIN)
    fixed = rec_dir / f"{pdb_id}_fixed.pdb"
    docking.repair_structure(protein, fixed)
    docking.extract_crystal_ligand(raw, lig, crystal, chain=config.RECEPTOR_CHAIN)
    receptor_pdbqt, box = docking.prepare_receptor(fixed, rec_dir / pdb_id, crystal)
    return receptor_pdbqt, box, crystal


def redock_control(receptor_pdbqt: Path, box: Path, crystal: Path) -> dict:
    """The positive control. If this fails, nothing downstream is meaningful."""
    print("\n--- positive control: re-docking the crystal ligand ---")
    top, rmsds, affinities = docking.redock_rmsd(
        receptor_pdbqt, box, crystal, config.DOCKING / "poses" / "control_redock")
    passed = top < docking.RMSD_PASS
    print(f"  top-pose RMSD {top:.2f} A (need < {docking.RMSD_PASS})  "
          f"{'PASS' if passed else 'FAIL'} | affinity {affinities[0]} kcal/mol")
    if not passed:
        raise SystemExit(
            f"redock control FAILED at {top:.2f} A -- the docking setup is not "
            "trustworthy and no result from it should be reported.")
    return {"top_rmsd": round(top, 2), "best_rmsd": round(min(rmsds), 2),
            "top_affinity": affinities[0], "passed": passed}


def dock_group(name: str, smiles_list: list[str], receptor_pdbqt: Path, box: Path,
               cache: dict, cache_path: Path | None = None,
               verbose: bool = True) -> list[dict]:
    """Dock one group, skipping anything already in the cache."""
    out_dir = config.DOCKING / "poses" / name
    out_dir.mkdir(parents=True, exist_ok=True)
    rows, started = [], time.time()
    for i, smi in enumerate(smiles_list, 1):
        if smi in cache:
            rows.append({**cache[smi], "group": name})
            continue
        row = {"group": name, "canonical_smiles": smi, "affinity": None,
               "error": None}
        try:
            lig = docking.prepare_ligand(smi, out_dir / f"lig{i:03d}.pdbqt")
            res = docking.dock(receptor_pdbqt, lig, box,
                               out_dir / f"pose{i:03d}.pdbqt")
            row["affinity"] = res.affinities[0] if res.affinities else None
            row["all_affinities"] = res.affinities
        except Exception as exc:
            # A ligand that will not dock is data, not a crash. Record and move
            # on -- but it is reported, never silently dropped.
            row["error"] = f"{type(exc).__name__}: {exc}"[:200]
        rows.append(row)
        cache[smi] = {k: v for k, v in row.items() if k != "group"}
        # Flush after EVERY ligand, not once per group. Writing per group
        # meant an interrupted run lost up to 50 ligands (~75 min of docking)
        # rather than the one in flight.
        if cache_path is not None:
            cache_path.write_text(json.dumps(cache))
        if verbose and i % 5 == 0:
            rate = (time.time() - started) / i
            print(f"    {name}: {i}/{len(smiles_list)}  "
                  f"eta {rate * (len(smiles_list) - i) / 60:.0f} min", flush=True)
    ok = [r["affinity"] for r in rows if r["affinity"] is not None]
    if verbose:
        print(f"  {name}: {len(ok)}/{len(smiles_list)} docked, "
              f"mean {sum(ok) / len(ok):.2f} kcal/mol" if ok
              else f"  {name}: nothing docked")
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    config.ensure_dirs()
    started = time.time()
    n_take = 3 if args.smoke else None

    receptor_pdbqt, box, crystal = build_receptor()
    control = redock_control(receptor_pdbqt, box, crystal)

    proc = config.DATA_PROCESSED
    groups: dict[str, list[str]] = {}

    for arm, path in (("catalogue", "arm_catalogue_top50.csv"),
                      ("generative", "arm_generative_top50.csv")):
        f = proc / path
        if not f.exists():
            raise SystemExit(f"{f} is missing -- run that arm first")
        groups[arm] = pd.read_csv(f)["canonical_smiles"].tolist()

    curated = pd.read_csv(proc / f"{config.TARGET_NAME}_curated.csv")
    groups["known_actives"] = (curated.nlargest(N_CONTROL, "pIC50")
                               ["canonical_smiles"].tolist())
    inactives = pd.read_csv(proc / f"{config.TARGET_NAME}_inactives_holdout.csv")
    groups["known_inactives"] = (inactives.sample(N_CONTROL, random_state=config.SEED)
                                 ["canonical_smiles"].tolist())

    if n_take:
        groups = {k: v[:n_take] for k, v in groups.items()}

    cache_path = config.DOCKING / "docking_cache.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}

    all_rows = []
    total = sum(len(v) for v in groups.values())
    print(f"\n--- docking {total} ligands at exhaustiveness "
          f"{docking.EXHAUSTIVENESS} ---")
    for name, smiles_list in groups.items():
        print(f"\n  {name} ({len(smiles_list)} ligands)")
        all_rows += dock_group(name, smiles_list, receptor_pdbqt, box, cache,
                               cache_path=cache_path)

    df = pd.DataFrame(all_rows)
    df.to_csv(proc / "docking_results.csv", index=False)

    summary = {}
    for name, grp in df.groupby("group"):
        ok = grp["affinity"].dropna()
        summary[name] = {
            "n": int(len(grp)), "n_docked": int(len(ok)),
            "n_failed": int(grp["affinity"].isna().sum()),
            "mean": round(float(ok.mean()), 3) if len(ok) else None,
            "median": round(float(ok.median()), 3) if len(ok) else None,
            "best": round(float(ok.min()), 3) if len(ok) else None,
            "std": round(float(ok.std()), 3) if len(ok) > 1 else None,
        }

    report = {"receptor": config.RECEPTOR_PDB, "ligand": config.RECEPTOR_LIGAND,
              "exhaustiveness": docking.EXHAUSTIVENESS,
              "redock_control": control, "groups": summary,
              "total_minutes": round((time.time() - started) / 60, 1)}
    (config.RESULTS / "05_docking_report.json").write_text(json.dumps(report, indent=2))

    print(f"\n=== done in {report['total_minutes']:.0f} min ===")
    for name, s in summary.items():
        print(f"  {name:16} n={s['n_docked']:3d}  mean {s['mean']}  best {s['best']}")
    print(f"wrote {config.RESULTS / '05_docking_report.json'}")


if __name__ == "__main__":
    main()
