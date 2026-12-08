"""Stage 06: the head-to-head that answers the research question.

    python scripts/run_compare.py

Reads the docking results and both arms' shortlists, validates the judge,
compares the arms, measures surrogate exploitation, and writes
results/06_comparison.json plus results/06_comparison.png.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import pandas as pd

from src import compare, config
from src.figures import comparison_figure

ARMS = ("catalogue", "generative")


def main() -> None:
    proc = config.DATA_PROCESSED
    docking = pd.read_csv(proc / "docking_results.csv")
    tops = {arm: pd.read_csv(proc / f"arm_{arm}_top50.csv") for arm in ARMS}
    budget = json.loads((config.RESULTS / "06_budget_matching.json").read_text())

    # --- how much of each arm actually docked ----------------------------
    attrition = {}
    for name, grp in docking.groupby("group"):
        failed = grp["affinity"].isna().sum()
        attrition[name] = {"n": int(len(grp)), "docked": int(len(grp) - failed),
                           "failed": int(failed)}
        if failed:
            print(f"  NOTE: {name} lost {failed}/{len(grp)} ligands in prep")

    # --- 1. is the judge usable at all? ----------------------------------
    print("\n=== 1. Is docking a usable judge for CDK2? ===")
    judge = compare.validate_judge(docking)
    print(f"  known actives   mean {judge.get('mean_a')} kcal/mol (n={judge.get('n_a')})")
    print(f"  known inactives mean {judge.get('mean_b')} kcal/mol (n={judge.get('n_b')})")
    print(f"  p={judge.get('p_value'):.4f}, Cliff's delta={judge.get('cliffs_delta'):+.3f} "
          f"({judge.get('effect_size')})")
    print(f"  --> {'USABLE' if judge['judge_usable'] else 'NOT USABLE'}")
    print(f"  {judge['interpretation']}")

    # --- 2. the head-to-head ---------------------------------------------
    print("\n=== 2. Generative versus catalogue, on docking ===")
    head = compare.compare_groups(docking, "generative", "catalogue")
    print(f"  generative mean {head.get('mean_a')} kcal/mol (n={head.get('n_a')}), "
          f"best {head.get('best_a')}")
    print(f"  catalogue  mean {head.get('mean_b')} kcal/mol (n={head.get('n_b')}), "
          f"best {head.get('best_b')}")
    print(f"  difference {head.get('mean_difference_kcal')} kcal/mol "
          f"(95% CI {head.get('ci95_kcal')})")
    print(f"  p={head.get('p_value'):.4f}, Cliff's delta={head.get('cliffs_delta'):+.3f} "
          f"({head.get('effect_size')})")

    versus_controls = {
        f"generative_vs_{g}": compare.compare_groups(docking, "generative", g)
        for g in ("known_actives", "known_inactives")}
    versus_controls.update({
        f"catalogue_vs_{g}": compare.compare_groups(docking, "catalogue", g)
        for g in ("known_actives", "known_inactives")})

    # --- 3. was the surrogate exploited? ---------------------------------
    print("\n=== 3. Surrogate exploitation ===")
    expl = compare.exploitation(tops, docking)
    for arm, stats in expl.items():
        if "error" in stats:
            print(f"  {arm}: {stats['error']}")
            continue
        print(f"  {arm:11} QSAR {stats['mean_pred_pIC50']:.2f} -> docking "
              f"{stats['mean_affinity']:.2f} kcal/mol | "
              f"Spearman(QSAR, docking) = {stats['spearman_qsar_vs_docking']:+.3f}")

    qsar_gap = (expl["generative"]["mean_pred_pIC50"]
                - expl["catalogue"]["mean_pred_pIC50"])
    dock_gap = -(expl["generative"]["mean_affinity"]
                 - expl["catalogue"]["mean_affinity"])
    print(f"\n  Arm B's advantage on the QSAR it optimised: {qsar_gap:+.2f} log units")
    print(f"  Arm B's advantage on docking, the independent judge: "
          f"{dock_gap:+.2f} kcal/mol")

    # --- 4. the multi-criteria profile ------------------------------------
    print("\n=== 4. Multi-criteria profile ===")
    profiles = {arm: compare.profile(tops[arm], arm) for arm in ARMS}
    keys = ["mean_pred_pIC50", "mean_QED", "mean_SA", "mean_sim_to_train",
            "scaffold_diversity", "fraction_in_domain"]
    print(f"  {'metric':22} {'catalogue':>12} {'generative':>12}")
    for k in keys:
        print(f"  {k:22} {profiles['catalogue'][k]:>12} {profiles['generative'][k]:>12}")

    report = {
        "question": "Does a generative model propose better molecules than "
                    "screening a catalogue with the same scoring function?",
        "matched_budget": budget["matched_budget"],
        "attrition": attrition,
        "judge_validation": judge,
        "head_to_head": head,
        "versus_controls": versus_controls,
        "exploitation": expl,
        "qsar_advantage_log_units": round(qsar_gap, 3),
        "docking_advantage_kcal": round(dock_gap, 3),
        "profiles": profiles,
    }
    path = config.RESULTS / "06_comparison.json"
    path.write_text(json.dumps(report, indent=2))

    fig = comparison_figure(docking, tops, judge, head,
                            config.RESULTS / "06_comparison.png")
    print(f"\nwrote {path}\nwrote {fig}")


if __name__ == "__main__":
    main()
