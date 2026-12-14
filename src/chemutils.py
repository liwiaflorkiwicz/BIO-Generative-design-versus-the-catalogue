"""SMILES standardisation and SELFIES conversion.

Defined once, imported everywhere. The first attempt standardised molecules
one way in the data notebook and another way in the generation notebook,
which silently changes what the scoring model sees.

Stereochemistry note
--------------------
``standardize_smiles`` strips stereochemistry by default. This is not
cosmetic: ChemGPT's 684-token vocabulary contains **no** stereo tokens at all
(no ``@``, no ``[2H]``, no directional ``[/C]``), because its PubChem10M
pretraining corpus was flattened. Encoding stereochemistry produces tokens the
model has never seen. Losing chirality is a real limitation of this project
and belongs in the report — kinase binding is stereospecific — but it is
forced by the pretrained model, not chosen.
"""
from __future__ import annotations

import re
from typing import Iterable

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

import selfies as sf

RDLogger.DisableLog("rdApp.*")

#: SELFIES tokens are bracketed; this splits a SELFIES string into tokens.
_SELFIES_TOKEN = re.compile(r"\[[^\]]*\]")

_LARGEST_FRAGMENT = rdMolStandardize.LargestFragmentChooser()


def standardize_mol(
    mol: Chem.Mol | None,
    *,
    strip_stereo: bool = True,
    strip_isotopes: bool = True,
) -> Chem.Mol | None:
    """Reduce a molecule to a single canonical parent structure.

    Keeps the largest covalent fragment (drops salts and solvents) and,
    by default, removes stereochemistry and isotope labels.
    """
    if mol is None:
        return None
    try:
        mol = _LARGEST_FRAGMENT.choose(mol)
        if mol is None:
            return None
        if strip_isotopes:
            for atom in mol.GetAtoms():
                atom.SetIsotope(0)
        if strip_stereo:
            Chem.RemoveStereochemistry(mol)
        Chem.SanitizeMol(mol)
        return mol
    except Exception:
        return None


def standardize_smiles(
    smiles: str,
    *,
    strip_stereo: bool = True,
    strip_isotopes: bool = True,
) -> str | None:
    """Standardise a SMILES string; return ``None`` if it cannot be parsed."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = standardize_mol(
        Chem.MolFromSmiles(smiles),
        strip_stereo=strip_stereo,
        strip_isotopes=strip_isotopes,
    )
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=not strip_stereo)


def canonical_smiles(smiles: str, *, isomeric: bool = False) -> str | None:
    """Canonicalise without the fragment/stereo surgery of ``standardize``."""
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=isomeric)


def smiles_to_selfies(smiles: str) -> str | None:
    """Encode a (already standardised) SMILES string as SELFIES."""
    try:
        return sf.encoder(smiles)
    except Exception:
        return None


def selfies_to_smiles(selfies: str) -> str | None:
    """Decode SELFIES back to a canonical, non-isomeric SMILES string."""
    try:
        return canonical_smiles(sf.decoder(selfies))
    except Exception:
        return None


def split_selfies(selfies: str) -> list[str]:
    """Split a SELFIES string into its bracketed tokens."""
    return _SELFIES_TOKEN.findall(selfies)


def selfies_token_set(selfies_iter: Iterable[str]) -> set[str]:
    """Collect every distinct SELFIES token used by a collection of strings."""
    tokens: set[str] = set()
    for s in selfies_iter:
        tokens.update(split_selfies(s))
    return tokens
