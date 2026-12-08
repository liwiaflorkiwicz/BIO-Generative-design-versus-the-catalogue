"""Molecular featurisation — the single source of truth.

Defined once and imported everywhere: curation, QSAR training, catalogue
screening, generative scoring. The first attempt computed fingerprints with
``rdFingerprintGenerator`` in the data notebook and with the deprecated
``AllChem.GetMorganFingerprintAsBitVect`` in the generation notebook. If those
two ever disagree on bit layout, every generated-molecule score is silently
wrong and nothing detects it.

ECFP4 = Morgan fingerprint, radius 2, 2048 bits. The standard QSAR default,
and what the scoring function in both arms consumes.
"""
from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

RADIUS = 2
N_BITS = 2048

_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=N_BITS)


def mol_from_smiles(smiles: str) -> Chem.Mol | None:
    return Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None


def fingerprint(mol: Chem.Mol):
    """ECFP4 as an RDKit bit vector (for fast Tanimoto)."""
    return _GEN.GetFingerprint(mol)


def featurize(smiles_list: Sequence[str]) -> np.ndarray:
    """SMILES -> (n, 2048) uint8 matrix. Raises on anything unparseable.

    Deliberately strict: a silently skipped molecule would misalign features
    and labels.
    """
    out = np.zeros((len(smiles_list), N_BITS), dtype=np.uint8)
    for i, smi in enumerate(smiles_list):
        mol = mol_from_smiles(smi)
        if mol is None:
            raise ValueError(f"unparseable SMILES at index {i}: {smi!r}")
        out[i] = _GEN.GetFingerprintAsNumPy(mol)
    return out


def fingerprints(smiles_list: Sequence[str]) -> list:
    """Bit vectors for similarity work, skipping unparseable entries."""
    fps = []
    for smi in smiles_list:
        mol = mol_from_smiles(smi)
        if mol is not None:
            fps.append(fingerprint(mol))
    return fps


def scaffold(smiles: str) -> str:
    """Bemis-Murcko scaffold; empty string if it cannot be derived."""
    mol = mol_from_smiles(smiles)
    if mol is None:
        return ""
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    except Exception:
        return ""


def scaffolds(smiles_list: Iterable[str]) -> list[str]:
    return [scaffold(s) for s in smiles_list]


def max_tanimoto_to(query_smiles: Sequence[str], reference_fps: list) -> np.ndarray:
    """Nearest-neighbour Tanimoto from each query to a reference set.

    This is the applicability-domain measure: a prediction for a molecule far
    from anything the model was trained on is an extrapolation, however
    confident the model sounds.
    """
    out = np.zeros(len(query_smiles), dtype=np.float32)
    for i, smi in enumerate(query_smiles):
        mol = mol_from_smiles(smi)
        if mol is None or not reference_fps:
            continue
        sims = DataStructs.BulkTanimotoSimilarity(fingerprint(mol), reference_fps)
        out[i] = max(sims) if sims else 0.0
    return out
