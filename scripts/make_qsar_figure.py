"""Stage 02 figure: accuracy, calibration, exploitability.

    python scripts/make_qsar_figure.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import joblib
import numpy as np
import pandas as pd

from src import config, features, qsar
from src.figures import qsar_figure


def main() -> None:
    report = json.loads((config.RESULTS / "02_qsar_report.json").read_text())
    oof = np.load(config.RESULTS / "02_qsar_oof.npz")
    df = pd.read_csv(config.DATA_PROCESSED / f"{config.TARGET_NAME}_curated.csv")
    inactives = pd.read_csv(
        config.DATA_PROCESSED / f"{config.TARGET_NAME}_inactives_holdout.csv")

    artifact = joblib.load(config.MODELS / f"{config.TARGET_NAME}_qsar.joblib")
    Xi = features.featurize(inactives["canonical_smiles"].tolist())
    pred_i, _ = qsar.predict_with_uncertainty(artifact["model"], Xi)

    out = qsar_figure(
        oof=oof,
        inactives_pred=pred_i,
        train_pic50=df["pIC50"].to_numpy(),
        ad_bins=report["applicability_domain"]["by_similarity_bin"],
        cal_bins=report["uncertainty_calibration"]["by_predicted_sd_quintile"],
        cv_summary=report["cv"]["summary"],
        out_path=config.RESULTS / "02_qsar.png",
    )
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
