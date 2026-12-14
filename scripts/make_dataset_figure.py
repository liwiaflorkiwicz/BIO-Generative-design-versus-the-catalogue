"""Stage 01 dataset check: the figure and the summary numbers.

    python scripts/make_dataset_figure.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

from src import config
from src.figures import dataset_check_figure

RDLogger.DisableLog("rdApp.*")


def main() -> None:
    df = pd.read_csv(config.DATA_PROCESSED / f"{config.TARGET_NAME}_curated.csv")
    inactives = pd.read_csv(config.DATA_PROCESSED / f"{config.TARGET_NAME}_inactives_holdout.csv")

    mols = [Chem.MolFromSmiles(s) for s in df["canonical_smiles"]]
    df["scaffold"] = [MurckoScaffold.MurckoScaffoldSmiles(mol=m) if m else None for m in mols]
    props = pd.DataFrame({
        "MolWt": [Descriptors.MolWt(m) for m in mols],
        "MolLogP": [Crippen.MolLogP(m) for m in mols],
        "TPSA": [rdMolDescriptors.CalcTPSA(m) for m in mols],
        "pIC50": df["pIC50"].values,
    })
    counts = df["scaffold"].value_counts()

    out = dataset_check_figure(df, inactives, counts, props,
                               config.RESULTS / "01_dataset_check.png",
                               target=config.TARGET_NAME)

    summary = {
        "compounds": int(len(df)),
        "held_out_inactives": int(len(inactives)),
        "distinct_scaffolds": int(counts.nunique() if counts.empty else len(counts)),
        "singleton_scaffolds": int((counts == 1).sum()),
        "largest_scaffold_series": int(counts.iloc[0]),
        "median_pic50": round(float(df["pIC50"].median()), 2),
        "pic50_iqr": [round(float(df["pIC50"].quantile(.25)), 2),
                      round(float(df["pIC50"].quantile(.75)), 2)],
        "median_mw": round(float(props["MolWt"].median()), 1),
        "median_clogp": round(float(props["MolLogP"].median()), 2),
        "figure": str(out.name),
    }
    (config.RESULTS / "01_dataset_check.json").write_text(json.dumps(summary, indent=2))
    df.to_csv(config.DATA_PROCESSED / f"{config.TARGET_NAME}_curated.csv", index=False)

    for k, v in summary.items():
        print(f"  {k:<26} {v}")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
