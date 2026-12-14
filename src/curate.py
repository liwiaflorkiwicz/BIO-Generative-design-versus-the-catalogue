"""Stage 01 — turn the raw ChEMBL export into a modelling dataset.

Every filter is recorded with the number of rows it removes, so the cascade
can be inspected and defended rather than taken on trust.

The decision that matters most is censored data. 826 of the 3692 raw rows
(22%) carry a ``Standard Relation`` of ``>``, ``<``, ``>=`` or ``<=``. A row
reading ``IC50 > 1000 nM`` means "we tested it and it did not work well
enough to measure" — the compound is *inactive*, and the true pIC50 is
somewhere below 6.0, not equal to it. The first attempt converted these to
hard labels, teaching the model that inactive compounds have mid-range
potency. They are dropped here.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import config
from .chemutils import standardize_smiles

#: Elements allowed in a small-molecule drug candidate.
ALLOWED_ELEMENTS = {"H", "C", "N", "O", "S", "P", "F", "Cl", "Br", "I"}
MW_RANGE = (150.0, 800.0)
EXACT_RELATIONS = {"'='", "="}
#: Right-censored: "we measured it and it was worse than this". Real inactives.
INACTIVE_RELATIONS = {"'>'", ">", "'>='", ">="}
#: A censored ">= X nM" row is only convincing evidence of inactivity if the
#: limit itself is weak. 1000 nM (pIC50 6.0) is the usual screening cut.
INACTIVE_MIN_NM = 1000.0


@dataclass
class FilterLog:
    """Records how many rows each filter removes."""
    steps: list[dict] = field(default_factory=list)

    def record(self, name: str, before: int, after: int, why: str) -> None:
        self.steps.append({"filter": name, "rows_before": before,
                           "rows_after": after, "removed": before - after,
                           "rationale": why})
        print(f"  {name:<34} {before:>5} -> {after:>5}  (-{before - after})")

    def to_list(self) -> list[dict]:
        return self.steps


def load_raw(path: Path | None = None) -> pd.DataFrame:
    """Read the ChEMBL web-interface export (semicolon separated)."""
    path = path or config.CHEMBL_EXPORT
    if not path.exists():
        raise FileNotFoundError(
            f"missing ChEMBL export at {path}. This file is committed to the "
            "repository; it is not downloaded automatically, and no substitute "
            "dataset is ever used in its place."
        )
    return pd.read_csv(path, sep=";", low_memory=False)


def apply_filters(df: pd.DataFrame, log: FilterLog) -> pd.DataFrame:
    """The documented filter cascade."""
    n = len(df)
    log.record("raw export", n, n, "as downloaded from ChEMBL")

    before = len(df)
    df = df[df["Target ChEMBL ID"] == config.TARGET_CHEMBL]
    log.record("target is CDK2", before, len(df),
               f"{config.TARGET_CHEMBL} only; guards against a mixed export")

    before = len(df)
    df = df[df["Target Organism"] == "Homo sapiens"]
    log.record("human target", before, len(df), "human CDK2 only")

    before = len(df)
    df = df[df["Standard Type"] == "IC50"]
    log.record("IC50 endpoint", before, len(df), "one endpoint; Ki/Kd are not comparable")

    before = len(df)
    df = df[df["Assay Type"] == "B"]
    log.record("binding assay (type B)", before, len(df),
               "exclude functional (F) and ADMET (A) assays")

    before = len(df)
    df = df[df["BAO Label"] == "single protein format"]
    log.record("single-protein format", before, len(df),
               "direct CDK2 inhibition, not cell-based readouts")

    before = len(df)
    df = df[df["Standard Units"] == "nM"]
    log.record("units are nM", before, len(df), "ug/mL cannot be converted without MW")

    before = len(df)
    df = df[df["Standard Relation"].isin(EXACT_RELATIONS)]
    log.record("exact measurement", before, len(df),
               "drop censored '>' '<' '>=' '<=': these are inactives, not values")

    before = len(df)
    df = df[df["Data Validity Comment"].isna()]
    log.record("no validity warning", before, len(df),
               "drop 'Outside typical range' and transcription errors")

    before = len(df)
    df = df[df["Standard Value"].notna() & df["Smiles"].notna()]
    log.record("value and structure present", before, len(df), "both are required")

    return df


def extract_inactives(df: pd.DataFrame) -> pd.DataFrame:
    """Recover right-censored measurements as a held-out set of known inactives.

    These rows cannot carry a regression label -- ``IC50 > 1000 nM`` gives an
    upper bound on potency, not a value -- so they are excluded from training.
    But they are real experimental evidence that a compound does NOT work, and
    they are exactly what this project needs: a set the scoring function has
    never seen, which it *should* score low.

    If the QSAR scores these highly, it is exploitable, and we can say so with
    a number instead of an opinion.
    """
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    sub = df[df["Standard Relation"].isin(INACTIVE_RELATIONS)
             & df["Data Validity Comment"].isna()
             & (df["Standard Units"] == "nM")
             & (df["Assay Type"] == "B")].copy()
    sub["nM"] = pd.to_numeric(sub["Standard Value"], errors="coerce")
    sub = sub[sub["nM"] >= INACTIVE_MIN_NM]
    sub["canonical_smiles"] = [standardize_smiles(s) for s in sub["Smiles"]]
    sub = sub[sub["canonical_smiles"].notna()]
    sub["pIC50_upper_bound"] = 9.0 - np.log10(sub["nM"])

    out = (sub.groupby("canonical_smiles", as_index=False)
              .agg(pIC50_upper_bound=("pIC50_upper_bound", "max"),
                   n_measurements=("pIC50_upper_bound", "count")))
    mols = [Chem.MolFromSmiles(s) for s in out["canonical_smiles"]]
    keep = [m is not None and {a.GetSymbol() for a in m.GetAtoms()} <= ALLOWED_ELEMENTS
            and MW_RANGE[0] <= Descriptors.MolWt(m) <= MW_RANGE[1] for m in mols]
    return out[pd.Series(keep, index=out.index)].reset_index(drop=True)


def to_pic50(df: pd.DataFrame) -> pd.DataFrame:
    """Use ChEMBL's curated pChEMBL where present; otherwise derive it.

    pChEMBL is ChEMBL's own standardised -log10(molar) value. Preferring it
    keeps us consistent with the database rather than re-deriving a slightly
    different number.
    """
    derived = 9.0 - np.log10(pd.to_numeric(df["Standard Value"], errors="coerce"))
    curated = pd.to_numeric(df["pChEMBL Value"], errors="coerce")
    df = df.copy()
    df["pIC50"] = curated.fillna(derived)
    df["pIC50_source"] = np.where(curated.notna(), "pChEMBL", "derived")
    return df[df["pIC50"].notna() & np.isfinite(df["pIC50"])]


def standardize(df: pd.DataFrame, log: FilterLog) -> pd.DataFrame:
    """Standardise structures and drop anything unsuitable for modelling."""
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    df = df.copy()
    before = len(df)
    df["canonical_smiles"] = [standardize_smiles(s) for s in df["Smiles"]]
    df = df[df["canonical_smiles"].notna()]
    log.record("structure parses", before, len(df), "RDKit must read the SMILES")

    mols = [Chem.MolFromSmiles(s) for s in df["canonical_smiles"]]
    df["MolWt"] = [Descriptors.MolWt(m) for m in mols]
    elements_ok = [
        {a.GetSymbol() for a in m.GetAtoms()} <= ALLOWED_ELEMENTS for m in mols
    ]

    before = len(df)
    df = df[pd.Series(elements_ok, index=df.index)]
    log.record("organic elements only", before, len(df),
               "exclude metals and exotic elements: out of scope for both arms")

    before = len(df)
    df = df[df["MolWt"].between(*MW_RANGE)]
    log.record(f"MW in {MW_RANGE}", before, len(df),
               "small-molecule range; both arms are restricted to it")
    return df


def aggregate(df: pd.DataFrame, log: FilterLog) -> pd.DataFrame:
    """Collapse repeat measurements of the same structure to a median."""
    before = len(df)
    out = (
        df.groupby("canonical_smiles", as_index=False)
          .agg(pIC50=("pIC50", "median"),
               pIC50_std=("pIC50", "std"),
               n_measurements=("pIC50", "count"),
               MolWt=("MolWt", "first"))
    )
    out["pIC50_std"] = out["pIC50_std"].fillna(0.0)
    log.record("deduplicate by structure", before, len(out),
               "median of repeat measurements; spread retained as pIC50_std")
    return out.sort_values("canonical_smiles").reset_index(drop=True)


def curate(raw_path: Path | None = None, write: bool = True) -> tuple[pd.DataFrame, dict]:
    """Run the whole cascade and return the dataset plus a provenance report."""
    log = FilterLog()
    print("Curating CDK2 bioactivity data")
    raw = load_raw(raw_path)
    n_raw = len(raw)
    inactives = extract_inactives(raw)
    print(f"  held-out known inactives (censored >= {INACTIVE_MIN_NM:.0f} nM): {len(inactives)}")
    df = apply_filters(raw, log)
    df = to_pic50(df)
    df = standardize(df, log)
    out = aggregate(df, log)

    replicates = out[out["n_measurements"] > 1]
    report = {
        "source_file": str((raw_path or config.CHEMBL_EXPORT).name),
        "target": {"name": config.TARGET_NAME, "chembl": config.TARGET_CHEMBL,
                   "uniprot": config.TARGET_UNIPROT},
        "rows_raw": n_raw,
        "compounds_final": len(out),
        "filters": log.to_list(),
        "pic50": {
            "min": round(float(out["pIC50"].min()), 2),
            "max": round(float(out["pIC50"].max()), 2),
            "median": round(float(out["pIC50"].median()), 2),
            "q1": round(float(out["pIC50"].quantile(0.25)), 2),
            "q3": round(float(out["pIC50"].quantile(0.75)), 2),
        },
        "replicates": {
            "compounds_with_repeats": int(len(replicates)),
            "median_spread_of_repeats": round(float(replicates["pIC50_std"].median()), 3)
            if len(replicates) else None,
        },
        "stereochemistry": "removed (forced by ChemGPT vocabulary; see docs/00_environment.md)",
        "held_out_inactives": {
            "n": int(len(inactives)),
            "definition": f"Standard Relation '>' or '>=' at >= {INACTIVE_MIN_NM:.0f} nM",
            "use": "never trained on; the scoring function should rank these low. "
                   "Used in stage 02 to measure how exploitable the QSAR is.",
        },
    }

    if write:
        config.ensure_dirs()
        out_path = config.DATA_PROCESSED / f"{config.TARGET_NAME}_curated.csv"
        out.to_csv(out_path, index=False)
        inact_path = config.DATA_PROCESSED / f"{config.TARGET_NAME}_inactives_holdout.csv"
        inactives.to_csv(inact_path, index=False)
        print(f"wrote {inact_path}  ({len(inactives)} known inactives, held out)")
        rep_path = config.RESULTS / "01_curation_report.json"
        rep_path.write_text(json.dumps(report, indent=2))
        print(f"\nwrote {out_path}  ({len(out)} compounds)")
        print(f"wrote {rep_path}")
    return out, report
