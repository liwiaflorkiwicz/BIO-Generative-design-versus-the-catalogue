"""Run the whole pipeline, stage by stage, in order.

    python run_all.py                 # everything, stage 1 to 7
    python run_all.py --from 5        # resume at stage 5
    python run_all.py --only 2        # just one stage
    python run_all.py --list          # show the stages and exit

Each stage reads the files the previous stage wrote, so the order matters and
a failure stops the run. Nothing is recomputed that is already on disk: the
docking stage caches every ligand, so re-running it resumes where it stopped.

Expect roughly 5 hours end to end on 8 CPU cores, almost all of it stages 4
and 6.

Before the first run:

    conda env create -f environment.yml
    conda env create -f environment-pdbfix.yml
    conda activate bioinf-cdk2
    python scripts/fetch_vina.py
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# (stage number, script, what it does, rough cost)
STAGES = [
    (1, "run_curation.py", "curate the ChEMBL export", "seconds"),
    (2, "run_qsar.py", "train and characterise the scoring function", "~2 min"),
    (3, "run_catalogue.py", "Arm A: screen ZINC20 (needs internet)", "~20 min"),
    (4, "run_generate.py", "Arm B: fine-tune ChemGPT and hill-climb", "~75 min"),
    (5, "match_budget.py", "cut Arm A to Arm B's actual spend", "seconds"),
    (6, "run_docking.py", "dock 140 ligands against 1DI8", "~3.5 h"),
    (7, "run_compare.py", "the head-to-head and the figures", "seconds"),
]


def check_prerequisites() -> list[str]:
    """Return a list of problems that would make the run fail immediately."""
    problems = []

    raw = ROOT / "data" / "raw" / "CDK2_chembl.csv"
    if not raw.exists():
        problems.append(f"missing the raw ChEMBL export: {raw}")

    try:
        import rdkit  # noqa: F401
    except ImportError:
        problems.append(
            "rdkit is not importable - activate the environment first: "
            "conda activate bioinf-cdk2"
        )

    vina_dir = ROOT / "docking" / "bin"
    if not (vina_dir.exists() and any(vina_dir.glob("vina*"))):
        problems.append(
            "AutoDock Vina was not found in docking/bin/ - run: "
            "python scripts/fetch_vina.py  (only stage 6 needs it)"
        )

    return problems


def run_stage(number: int, script: str, description: str) -> float:
    """Run one stage. Raises SystemExit if it fails."""
    print()
    print("=" * 72)
    print(f"  STAGE {number}  {script}")
    print(f"  {description}")
    print("=" * 72, flush=True)

    started = time.time()
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / script)],
        cwd=ROOT,
    )
    elapsed = time.time() - started

    if result.returncode != 0:
        print()
        print(f"STAGE {number} FAILED after {elapsed / 60:.1f} min "
              f"(exit code {result.returncode}).")
        print(f"Nothing after this stage was run. Fix the error, then resume with:")
        print(f"    python run_all.py --from {number}")
        raise SystemExit(result.returncode)

    print(f"\n  stage {number} finished in {elapsed / 60:.1f} min", flush=True)
    return elapsed


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run the generative-design-versus-catalogue pipeline."
    )
    parser.add_argument("--from", dest="start", type=int, default=1, metavar="N",
                        help="resume at stage N (default 1)")
    parser.add_argument("--only", type=int, default=None, metavar="N",
                        help="run only stage N")
    parser.add_argument("--list", action="store_true",
                        help="list the stages and exit")
    parser.add_argument("--skip-checks", action="store_true",
                        help="run even if the prerequisite checks fail")
    args = parser.parse_args()

    if args.list:
        print("\nPipeline stages:\n")
        for number, script, description, cost in STAGES:
            print(f"  {number}.  {script:<22} {description:<46} {cost}")
        print()
        return

    if args.only is not None:
        selected = [s for s in STAGES if s[0] == args.only]
        if not selected:
            raise SystemExit(f"no stage {args.only}; stages are 1 to {len(STAGES)}")
    else:
        selected = [s for s in STAGES if s[0] >= args.start]
        if not selected:
            raise SystemExit(f"no stages at or after {args.start}")

    problems = check_prerequisites()
    if problems:
        print("\nPrerequisite checks:")
        for problem in problems:
            print(f"  - {problem}")
        if not args.skip_checks:
            print("\nFix these first, or pass --skip-checks to run anyway.")
            raise SystemExit(1)
        print("\n--skip-checks given; continuing anyway.\n")

    print(f"\nRunning {len(selected)} stage(s): "
          f"{', '.join(str(s[0]) for s in selected)}")

    total = 0.0
    for number, script, description, _cost in selected:
        total += run_stage(number, script, description)

    print()
    print("=" * 72)
    print(f"  DONE - {len(selected)} stage(s) in {total / 60:.1f} min")
    print("=" * 72)
    print("\n  Results      results/06_comparison.json, results/06_comparison.png")
    print("  Report       report/REPORT.md")
    print("  Notebook     notebooks/01_results.ipynb\n")


if __name__ == "__main__":
    main()
