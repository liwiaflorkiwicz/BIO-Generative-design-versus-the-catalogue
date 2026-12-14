"""The rules both arms obey, so the comparison is a comparison.

A generative arm and a catalogue arm are only comparable if they are judged
identically. Everything that could tilt the result lives here and is imported
by both:

* the same scoring function (``models/CDK2_qsar.joblib``, frozen in stage 02)
* the same **budget** — a fixed number of QSAR scoring calls each
* the same medicinal-chemistry filters
* the same scaffold diversity cap and the same Top-K rule
* the same exclusion of molecules the scoring function was trained on

That last one matters more than it looks. Without it the catalogue arm could
"win" by rediscovering the very actives the QSAR was fitted to, and the
generative arm could win by memorising its fine-tuning set.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors

from . import features

RDLogger.DisableLog("rdApp.*")

# --- medicinal-chemistry gate ------------------------------------------------
# Deliberately permissive. These exclude molecules nobody would progress, not
# molecules that merely look unusual: a filter tight enough to guarantee
# drug-like output would do the generator's job for it and hide exploitation.
MW_RANGE = (150.0, 650.0)
LOGP_RANGE = (-1.0, 6.0)
MAX_HBD = 5
MAX_HBA = 10
MAX_TPSA = 150.0
MAX_ROTB = 10
MAX_RING_SIZE = 7
MIN_QED = 0.30
MAX_SA = 5.0

#: At most this many molecules per Bemis-Murcko scaffold in the final Top-K.
#: Without it a single over-represented series fills the shortlist.
SCAFFOLD_CAP = 3


def _sa_scorer():
    """RDKit's synthetic accessibility scorer lives in Contrib, not the API."""
    import os
    import sys

    from rdkit.Chem import RDConfig
    path = os.path.join(RDConfig.RDContribDir, "SA_Score")
    if path not in sys.path:
        sys.path.append(path)
    import sascorer  # type: ignore
    return sascorer


def describe(smiles_list: list[str]) -> pd.DataFrame:
    """Physicochemical properties for every molecule, one row each."""
    sascorer = _sa_scorer()
    rows = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        rings = mol.GetRingInfo().AtomRings()
        rows.append({
            "canonical_smiles": smi,
            "scaffold": features.scaffold(smi),
            "MolWt": Descriptors.MolWt(mol),
            "LogP": Crippen.MolLogP(mol),
            "HBD": rdMolDescriptors.CalcNumHBD(mol),
            "HBA": rdMolDescriptors.CalcNumHBA(mol),
            "TPSA": rdMolDescriptors.CalcTPSA(mol),
            "RotB": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "MaxRingSize": max((len(r) for r in rings), default=0),
            "HeavyAtoms": mol.GetNumHeavyAtoms(),
            "QED": QED.qed(mol),
            "SA": sascorer.calculateScore(mol),
        })
    return pd.DataFrame(rows)


def medchem_mask(df: pd.DataFrame) -> pd.Series:
    """The shared quality gate. Identical for both arms."""
    return (
        df["MolWt"].between(*MW_RANGE)
        & df["LogP"].between(*LOGP_RANGE)
        & (df["HBD"] <= MAX_HBD)
        & (df["HBA"] <= MAX_HBA)
        & (df["TPSA"] <= MAX_TPSA)
        & (df["RotB"] <= MAX_ROTB)
        & (df["MaxRingSize"] <= MAX_RING_SIZE)
        & (df["QED"] >= MIN_QED)
        & (df["SA"] <= MAX_SA)
    )


@dataclass
class ScoredLibrary:
    """One arm's output after spending its budget."""
    name: str
    scored: pd.DataFrame      # everything scored, with the budget accounted
    top_k: pd.DataFrame       # the shortlist that goes to docking
    budget_spent: int
    n_passing_medchem: int


def score_library(smiles_list: list[str], artifact: dict, *, name: str,
                  budget: int, top_k: int, train_smiles: set[str] | None = None,
                  verbose: bool = True) -> ScoredLibrary:
    """Spend one arm's budget and return its shortlist.

    ``budget`` is the number of molecules the scoring function is allowed to
    see. Both arms get the same number; this function enforces it rather than
    trusting the caller.
    """
    from . import qsar

    smiles_list = list(dict.fromkeys(smiles_list))     # order-preserving unique
    if train_smiles:
        before = len(smiles_list)
        smiles_list = [s for s in smiles_list if s not in train_smiles]
        if verbose:
            print(f"  removed {before - len(smiles_list)} molecules already in "
                  f"the QSAR training set")

    if len(smiles_list) > budget:
        rng = np.random.default_rng(42)
        idx = rng.choice(len(smiles_list), size=budget, replace=False)
        smiles_list = [smiles_list[i] for i in sorted(idx)]
    spent = len(smiles_list)
    if verbose:
        print(f"  budget: scoring {spent:,} molecules (cap {budget:,})")

    df = describe(smiles_list)
    X = features.featurize(df["canonical_smiles"].tolist())
    pred, std = qsar.predict_with_uncertainty(artifact["model"], X)
    df["pred_pIC50"] = pred
    # Stage 02 measured the forest's 95% interval as covering only 92.8%;
    # widen it by the recorded factor instead of quoting an optimistic one.
    scale = artifact.get("uncertainty_scale", 1.10)
    df["pred_sd"] = std * scale

    train_fps = features.fingerprints(artifact["train_smiles"])
    df["max_sim_to_train"] = features.max_tanimoto_to(
        df["canonical_smiles"].tolist(), train_fps)
    # Stage 02: below 0.30 Tanimoto the model's MAE is ~1.0 and it is known to
    # overestimate. Flag rather than drop -- those molecules are the evidence.
    df["in_domain"] = df["max_sim_to_train"] >= 0.30

    mask = medchem_mask(df)
    df["passes_medchem"] = mask
    if verbose:
        print(f"  passed med-chem filters: {int(mask.sum()):,} / {len(df):,} "
              f"({100 * mask.mean():.1f}%)")

    top = select_top_k(df[mask], top_k)

    return ScoredLibrary(name=name, scored=df, top_k=top, budget_spent=spent,
                         n_passing_medchem=int(mask.sum()))


def select_top_k(passing: pd.DataFrame, top_k: int) -> pd.DataFrame:
    """Rank by predicted potency under the shared scaffold cap.

    Split out so the comparison stage can re-derive an arm's shortlist at a
    different budget without re-scoring anything.
    """
    pool = passing.sort_values("pred_pIC50", ascending=False).reset_index(drop=True)
    pool["scaffold_rank"] = pool.groupby("scaffold").cumcount()
    top = (pool[pool["scaffold_rank"] < SCAFFOLD_CAP]
           .head(top_k).drop(columns="scaffold_rank").reset_index(drop=True))
    top.index = top.index + 1
    top.index.name = "rank"
    return top


def match_budget(scored: pd.DataFrame, budget: int, top_k: int,
                 seed: int = 42) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Cut an arm back to ``budget`` scoring calls and re-select its Top K.

    Needed because the generative arm cannot always spend its full budget:
    as the model collapses it re-proposes molecules it has already been
    scored on, and those cost no new scoring calls. Comparing a 30,000-call
    catalogue against a 16,197-call generator would confound the arms with
    their budgets, so the richer arm is cut down to the poorer one's actual
    spend. Seeded, so the subset is reproducible.
    """
    if len(scored) <= budget:
        subset = scored
    else:
        subset = scored.sample(n=budget, random_state=seed).reset_index(drop=True)
    return subset, select_top_k(subset[subset["passes_medchem"]], top_k)
