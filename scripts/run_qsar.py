"""Stage 02: build, evaluate and freeze the shared scoring function.

    python scripts/run_qsar.py

Writes results/02_qsar_*.json, results/02_qsar.png and models/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import joblib
import numpy as np
import pandas as pd

from src import config, features, qsar


def main() -> None:
    config.ensure_dirs()
    df = pd.read_csv(config.DATA_PROCESSED / f"{config.TARGET_NAME}_curated.csv")
    inactives = pd.read_csv(
        config.DATA_PROCESSED / f"{config.TARGET_NAME}_inactives_holdout.csv")

    smiles = df["canonical_smiles"].tolist()
    y = df["pIC50"].to_numpy(dtype=float)
    scaf = df["scaffold"].fillna("").tolist() if "scaffold" in df else features.scaffolds(smiles)

    print(f"Featurising {len(smiles)} compounds (ECFP4, {features.N_BITS} bits)")
    X = features.featurize(smiles)

    print("\nRepeated scaffold-grouped cross-validation")
    cv = qsar.cross_validate(X, y, scaf, n_splits=5, n_repeats=3, seed=config.SEED)
    summary = cv["summary"]

    print(f"\n{'model':<16}{'R2':>16}{'RMSE':>16}{'Spearman':>16}")
    for name, s in summary.items():
        print(f"{name:<16}"
              f"{s['r2']['mean']:>9.3f} +-{s['r2']['std']:<5.3f}"
              f"{s['rmse']['mean']:>9.3f} +-{s['rmse']['std']:<5.3f}"
              f"{s['spearman']['mean']:>9.3f} +-{s['spearman']['std']:<5.3f}")

    ranked = qsar.rank_models(summary, metric="rmse")
    best_name = ranked[0][0]
    print(f"\nselected by CV RMSE: {best_name}")

    # --- refit the winner on everything, then freeze it -------------------
    best = qsar.model_zoo(config.SEED)[best_name]
    best.fit(X, y)
    train_fps = features.fingerprints(smiles)
    artifact = {
        "model": best,
        "model_name": best_name,
        "radius": features.RADIUS,
        "n_bits": features.N_BITS,
        "train_smiles": smiles,
        "cv_summary": summary,
        "featurizer": "src.features.featurize (ECFP4, radius 2, 2048 bits)",
    }
    model_path = config.MODELS / f"{config.TARGET_NAME}_qsar.joblib"
    joblib.dump(artifact, model_path)
    print(f"froze scoring function -> {model_path}")

    # --- does it know when it does not know? ------------------------------
    report: dict = {
        "n_train": int(len(smiles)),
        "features": {"type": "ECFP4", "radius": features.RADIUS, "n_bits": features.N_BITS},
        "cv": {"n_splits": cv["n_splits"], "n_repeats": cv["n_repeats"],
               "grouping": "Bemis-Murcko scaffold", "summary": summary},
        "selected_model": best_name,
        "ranking_by_cv_rmse": ranked,
    }

    # Held-out known inactives: never trained on, and the model should rank
    # them low. This is the exploitability measurement.
    inact_smiles = inactives["canonical_smiles"].tolist()
    Xi = features.featurize(inact_smiles)
    pred_i, std_i = qsar.predict_with_uncertainty(best, Xi)
    bound = inactives["pIC50_upper_bound"].to_numpy(dtype=float)
    sim_i = features.max_tanimoto_to(inact_smiles, train_fps)
    over = pred_i > bound

    report["held_out_inactives"] = {
        "n": int(len(inact_smiles)),
        "mean_predicted_pic50": round(float(pred_i.mean()), 3),
        "mean_upper_bound": round(float(bound.mean()), 3),
        "fraction_predicted_above_their_bound": round(float(over.mean()), 3),
        "fraction_predicted_above_7": round(float((pred_i > 7).mean()), 3),
        "median_similarity_to_train": round(float(np.median(sim_i)), 3),
        "interpretation": (
            "These compounds were measured as inactive and never trained on. "
            "Predictions above their experimental upper bound are the scoring "
            "function overestimating potency -- the failure mode a generator "
            "exploits."),
    }
    print(f"\nheld-out inactives (n={len(inact_smiles)}):")
    print(f"  mean predicted pIC50 {pred_i.mean():.2f} vs mean upper bound {bound.mean():.2f}")
    print(f"  predicted above their own bound: {100 * over.mean():.1f}%")
    print(f"  predicted above 7.0 (potent):    {100 * (pred_i > 7).mean():.1f}%")

    # Does predicted uncertainty track real error, and does error grow as
    # molecules get further from the training set?
    oof_pred, oof_true, oof_std, oof_sim = [], [], [], []
    for _, _, tr, te in qsar.scaffold_folds(scaf, 5, 1, config.SEED):
        m = qsar.model_zoo(config.SEED)[best_name]
        m.fit(X[tr], y[tr])
        p, s = qsar.predict_with_uncertainty(m, X[te])
        fps_tr = features.fingerprints([smiles[i] for i in tr])
        oof_pred.append(p); oof_true.append(y[te]); oof_std.append(s)
        oof_sim.append(features.max_tanimoto_to([smiles[i] for i in te], fps_tr))
    oof_pred = np.concatenate(oof_pred); oof_true = np.concatenate(oof_true)
    oof_std = np.concatenate(oof_std); oof_sim = np.concatenate(oof_sim)
    err = np.abs(oof_pred - oof_true)

    bins = [(0.0, 0.3), (0.3, 0.45), (0.45, 0.6), (0.6, 1.01)]
    ad = []
    for lo, hi in bins:
        m = (oof_sim >= lo) & (oof_sim < hi)
        if m.sum() > 5:
            ad.append({"similarity_range": [lo, hi], "n": int(m.sum()),
                       "mae": round(float(err[m].mean()), 3),
                       "rmse": round(float(np.sqrt((err[m] ** 2).mean())), 3)})
    report["applicability_domain"] = {
        "measure": "max Tanimoto (ECFP4) to the training set",
        "by_similarity_bin": ad,
    }
    report["uncertainty_calibration"] = qsar.calibrate_uncertainty(oof_std, err)
    print("\napplicability domain (out-of-fold):")
    for row in ad:
        lo, hi = row["similarity_range"]
        print(f"  Tanimoto {lo:.2f}-{hi:.2f}: n={row['n']:>5}  MAE {row['mae']:.3f}")
    cal = report["uncertainty_calibration"]
    if cal.get("usable"):
        print("")
        print("uncertainty calibration (out-of-fold):")
        print(f"  Spearman(predicted sd, |error|) = {cal['spearman_sd_vs_error']}")
        print(f"  coverage of nominal 95% interval = {cal['coverage_at_95']}  "
              f"(scale {cal['scale_for_honest_95']} makes it honest)")
        for b in cal["by_predicted_sd_quintile"]:
            print(f"    predicted sd {b['mean_predicted_sd']:.3f} -> "
                  f"observed RMSE {b['observed_rmse']:.3f}  (n={b['n']})")

    (config.RESULTS / "02_qsar_report.json").write_text(json.dumps(report, indent=2))
    np.savez_compressed(config.RESULTS / "02_qsar_oof.npz",
                        pred=oof_pred, true=oof_true, std=oof_std, sim=oof_sim)
    print(f"\nwrote {config.RESULTS / '02_qsar_report.json'}")


if __name__ == "__main__":
    main()
