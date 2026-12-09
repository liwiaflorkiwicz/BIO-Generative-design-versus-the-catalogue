"""How much of its training set did the generator reproduce verbatim?

    python scripts/analyse_memorisation.py

Reads data/processed/arm_generative_rounds.csv (every molecule the generator
produced, with the round it first appeared in) and the curated training set,
and writes results/04_memorisation.json.

This exists because the figure was first computed ad hoc in the shell, and a
number quoted in the report has to come from a file like every other one. It
also records the per-round breakdown, which corrects how we first read it:
the duplicates are a memorisation property of the fine-tuned model, not
evidence of late-round convergence.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

from src import config

ACTIVE_CUTOFF = 7.0


def main() -> None:
    rounds = pd.read_csv(config.DATA_PROCESSED / "arm_generative_rounds.csv")
    curated = pd.read_csv(
        config.DATA_PROCESSED / f"{config.TARGET_NAME}_curated.csv")

    train_all = set(curated["canonical_smiles"])
    finetune = set(
        curated.loc[curated["pIC50"] >= ACTIVE_CUTOFF, "canonical_smiles"])
    measured = curated.set_index("canonical_smiles")["pIC50"]

    rounds["is_train"] = rounds["canonical_smiles"].isin(train_all)
    dups = rounds[rounds["is_train"]].copy()
    dups["measured_pIC50"] = dups["canonical_smiles"].map(measured)

    per_round = (rounds.groupby("round")
                 .agg(first_seen=("canonical_smiles", "size"),
                      training_molecules=("is_train", "sum")))
    per_round["rate"] = (per_round["training_molecules"]
                         / per_round["first_seen"]).round(4)

    report = {
        "question": "how many molecules the generator produced were exactly "
                    "molecules it was trained on",
        "source_file": "data/processed/arm_generative_rounds.csv",
        "n_generated_unique": int(len(rounds)),
        "n_training_set": int(len(train_all)),
        "n_finetune_set": int(len(finetune)),
        "finetune_cutoff_pIC50": ACTIVE_CUTOFF,

        "n_regenerated_from_training_set": int(len(dups)),
        "n_regenerated_from_finetune_set":
            int(dups["canonical_smiles"].isin(finetune).sum()),
        "n_regenerated_not_in_finetune_set":
            int((~dups["canonical_smiles"].isin(finetune)).sum()),
        "fraction_of_finetune_set_reproduced":
            round(dups["canonical_smiles"].isin(finetune).sum() / len(finetune), 4),

        "measured_pIC50_of_regenerated": {
            "min": round(float(dups["measured_pIC50"].min()), 2),
            "median": round(float(dups["measured_pIC50"].median()), 2),
            "max": round(float(dups["measured_pIC50"].max()), 2),
        },

        "per_round": [
            {"round": int(r), "first_seen": int(v["first_seen"]),
             "training_molecules": int(v["training_molecules"]),
             "rate": float(v["rate"])}
            for r, v in per_round.iterrows()
        ],

        "budget_arithmetic": {
            "generated_unique": int(len(rounds)),
            "removed_as_training_duplicates": int(len(dups)),
            "scored": int(len(rounds) - len(dups)),
            "note": "molecules already in the QSAR training set are removed "
                    "before scoring, so none can reach the top 50; this is "
                    "why the budget is 16,197 and not 16,390",
        },

        "interpretation":
            "182 of the 706 fine-tuning molecules (25.8%) were reproduced "
            "exactly at some point, so the fine-tuned model has memorised "
            "roughly a quarter of its training set well enough to emit it "
            "verbatim. The duplicates are concentrated in round 1 (167, 7.5% "
            "of that round's output) and stop entirely after round 4, so they "
            "are a property of fine-tuning rather than evidence that "
            "optimisation drove the model back onto its training data. The "
            "case for that convergence rests on the other two measurements: "
            "mean similarity to the training set rising 0.393 -> 0.724 and new "
            "molecules per round falling 2,234 -> 439.",

        "caveat":
            "the round column records first appearance and each molecule "
            "appears once in the source file, so a training molecule "
            "re-emitted in a later round is not counted again. The per-round "
            "figures therefore show when duplicates were first produced, and "
            "cannot rule out later repetition.",
    }

    out = config.RESULTS / "04_memorisation.json"
    out.write_text(json.dumps(report, indent=2))

    print(f"generated unique            {report['n_generated_unique']:>6}")
    print(f"exactly training molecules  {report['n_regenerated_from_training_set']:>6}"
          f"  ({report['n_regenerated_from_finetune_set']} of them in the fine-tuning set)")
    print(f"= share of fine-tuning set  {100*report['fraction_of_finetune_set_reproduced']:>5.1f}%")
    print("\nper round:")
    for row in report["per_round"]:
        print(f"  r{row['round']:<3} {row['first_seen']:>5} new  "
              f"{row['training_molecules']:>4} training  {100*row['rate']:>5.2f}%")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
