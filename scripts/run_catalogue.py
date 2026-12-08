"""Stage 03: screen the ZINC20 catalogue with the frozen scoring function.

    python scripts/run_catalogue.py

This is ARM A, the baseline. It spends exactly the same budget of QSAR
scoring calls as the generative arm and is judged by the same rules.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import joblib
import pandas as pd

from src import catalogue, config, selection


def main() -> None:
    config.ensure_dirs()
    artifact = joblib.load(config.MODELS / f"{config.TARGET_NAME}_qsar.joblib")
    train = set(artifact["train_smiles"])

    files, failed = catalogue.download_catalogue()
    if failed:
        print(f"\nWARNING: {len(failed)} tranches did not download: {failed}")
    if not files:
        raise SystemExit("no tranches downloaded; cannot screen a catalogue")

    raw_all = catalogue.read_tranches(files)
    print(f"\nread {len(raw_all):,} raw catalogue lines from {len(files)} tranches")
    # Standardise a random slice, not the whole grid: only SCORING_BUDGET are
    # ever scored, and 4x the budget leaves ample room for losses and dedup.
    raw = catalogue.sample_raw(raw_all, 4 * config.SCORING_BUDGET)
    std = catalogue.standardize_catalogue(raw)
    props = catalogue.verify_tranche_properties(std)
    print(f"  measured MW median {props['mw']['median']} "
          f"(p5-p95 {props['mw']['p5']}-{props['mw']['p95']})")
    print(f"  measured cLogP median {props['clogp']['median']} "
          f"(p5-p95 {props['clogp']['p5']}-{props['clogp']['p95']})")

    print("\nScoring ARM A (catalogue)")
    result = selection.score_library(
        std["canonical_smiles"].tolist(), artifact, name="catalogue",
        budget=config.SCORING_BUDGET, top_k=config.TOP_K, train_smiles=train)

    out_dir = config.DATA_PROCESSED
    result.scored.to_csv(out_dir / "arm_catalogue_scored.csv", index=False)
    result.top_k.to_csv(out_dir / "arm_catalogue_top50.csv")

    top = result.top_k
    report = {
        "arm": "catalogue",
        "source": "ZINC20 2D tranches, files.docking.org",
        "tranches_requested": catalogue.tranche_codes(),
        "tranches_failed": failed,
        "raw_lines_available": int(len(raw_all)),
        "raw_lines_sampled": int(len(raw)),
        "unique_after_standardisation": int(len(std)),
        "measured_properties": props,
        "budget": config.SCORING_BUDGET,
        "budget_spent": result.budget_spent,
        "passed_medchem": result.n_passing_medchem,
        "top_k": int(len(top)),
        "top_k_stats": {
            "mean_pred_pIC50": round(float(top["pred_pIC50"].mean()), 3),
            "max_pred_pIC50": round(float(top["pred_pIC50"].max()), 3),
            "mean_QED": round(float(top["QED"].mean()), 3),
            "mean_SA": round(float(top["SA"].mean()), 3),
            "mean_max_sim_to_train": round(float(top["max_sim_to_train"].mean()), 3),
            "fraction_in_domain": round(float(top["in_domain"].mean()), 3),
            "distinct_scaffolds": int(top["scaffold"].nunique()),
        },
    }
    (config.RESULTS / "03_catalogue_report.json").write_text(json.dumps(report, indent=2))

    print(f"\nTop {len(top)} catalogue candidates:")
    print(f"  mean predicted pIC50 {top['pred_pIC50'].mean():.2f} "
          f"(max {top['pred_pIC50'].max():.2f})")
    print(f"  mean QED {top['QED'].mean():.3f} | mean SA {top['SA'].mean():.2f}")
    print(f"  mean similarity to training set {top['max_sim_to_train'].mean():.3f}")
    print(f"  distinct scaffolds {top['scaffold'].nunique()}/{len(top)}")
    print(f"\nwrote {config.RESULTS / '03_catalogue_report.json'}")


if __name__ == "__main__":
    main()
