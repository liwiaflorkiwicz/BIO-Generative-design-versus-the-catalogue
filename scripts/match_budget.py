"""Cut both arms to an identical number of QSAR scoring calls.

    python scripts/match_budget.py

The generative arm cannot always spend its full budget: once the model
collapses it keeps re-proposing molecules already scored, and those consume
no new scoring calls. Arm B spent 16,197 of 30,000 while Arm A spent all
30,000. Comparing them as-is would confound the arms with their budgets, so
the richer arm is cut to the poorer one's actual spend and its Top 50
re-derived -- no re-scoring, just re-selection over a seeded subset.

The full-budget shortlist is kept alongside, so the effect of the cut is
visible rather than hidden.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import pandas as pd

from src import config, selection


def main() -> None:
    proc = config.DATA_PROCESSED
    gen_report = json.loads((config.RESULTS / "04_generative_report.json").read_text())
    cat_report = json.loads((config.RESULTS / "03_catalogue_report.json").read_text())
    spent = {"generative": gen_report["budget_spent"],
             "catalogue": cat_report["budget_spent"]}
    matched = min(spent.values())
    print(f"budget spent: catalogue {spent['catalogue']:,}, "
          f"generative {spent['generative']:,}")
    print(f"matched budget: {matched:,} scoring calls per arm")

    out = {"matched_budget": matched, "spent_before_matching": spent, "arms": {}}
    for arm in ("catalogue", "generative"):
        scored = pd.read_csv(proc / f"arm_{arm}_scored.csv")
        full_top = pd.read_csv(proc / f"arm_{arm}_top50.csv")
        if spent[arm] == matched:
            print(f"\n{arm}: already at the matched budget, unchanged")
            out["arms"][arm] = {"cut": False, "n_scored": int(len(scored)),
                                "mean_pred_pIC50": round(float(full_top["pred_pIC50"].mean()), 3)}
            continue

        full_top.to_csv(proc / f"arm_{arm}_top50_fullbudget.csv", index=False)
        subset, top = selection.match_budget(scored, matched, config.TOP_K)
        top.to_csv(proc / f"arm_{arm}_top50.csv")
        kept = len(set(top["canonical_smiles"]) & set(full_top["canonical_smiles"]))
        print(f"\n{arm}: cut {len(scored):,} -> {len(subset):,} scoring calls")
        print(f"  mean predicted pIC50 {full_top['pred_pIC50'].mean():.3f} "
              f"-> {top['pred_pIC50'].mean():.3f}")
        print(f"  {kept}/{len(full_top)} of the full-budget Top 50 survive the cut")
        out["arms"][arm] = {
            "cut": True, "n_scored_before": int(len(scored)),
            "n_scored_after": int(len(subset)),
            "mean_pred_pIC50_fullbudget": round(float(full_top["pred_pIC50"].mean()), 3),
            "mean_pred_pIC50_matched": round(float(top["pred_pIC50"].mean()), 3),
            "top50_overlap_with_fullbudget": int(kept),
        }

    path = config.RESULTS / "06_budget_matching.json"
    path.write_text(json.dumps(out, indent=2))
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
