"""Regression tests for the SELFIES/ChemGPT alphabet fix.

These lock in the result of the investigation recorded in
``docs/00_environment.md``. If someone bumps ``selfies`` past 1.0.x, or
stops stripping stereochemistry, these fail loudly instead of the pipeline
quietly producing nonsense.

Run:  pytest -q
"""
from __future__ import annotations

import json
import sys
import urllib.request
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src import config  # noqa: E402
from src.chemutils import smiles_to_selfies, standardize_smiles  # noqa: E402
from src.gates import roundtrip_gate, vocabulary_gate  # noqa: E402

N_SAMPLE = 400
_VOCAB_URL = (
    f"https://huggingface.co/{config.GENERATOR_MODEL}/resolve/main/tokenizer.json"
)
_VOCAB_CACHE = Path(__file__).resolve().parent / "_chemgpt_vocab.json"


@pytest.fixture(scope="module")
def vocab() -> set[str]:
    """The ChemGPT token vocabulary, cached locally after the first fetch."""
    if not _VOCAB_CACHE.exists():
        try:
            with urllib.request.urlopen(_VOCAB_URL, timeout=30) as response:
                payload = json.loads(response.read().decode("utf-8"))
        except Exception as exc:  # offline, HF down, ...
            pytest.skip(f"cannot reach the ChemGPT tokenizer: {exc}")
        _VOCAB_CACHE.write_text(
            json.dumps(payload["model"]["vocab"]), encoding="utf-8"
        )
    return set(json.loads(_VOCAB_CACHE.read_text(encoding="utf-8")))


@pytest.fixture(scope="module")
def smiles() -> list[str]:
    """A deterministic sample of standardised CDK2 SMILES."""
    if not config.CHEMBL_EXPORT.exists():
        pytest.skip(f"missing raw export: {config.CHEMBL_EXPORT}")
    frame = pd.read_csv(config.CHEMBL_EXPORT, sep=";", usecols=["Smiles"])
    out: list[str] = []
    for raw in frame["Smiles"].dropna().unique():
        standardized = standardize_smiles(raw)
        if standardized:
            out.append(standardized)
        if len(out) >= N_SAMPLE:
            break
    assert len(out) >= 100, "too few parseable molecules to test against"
    return out


def test_selfies_version_is_pinned_to_the_chemgpt_alphabet() -> None:
    """selfies 2.x renamed every grammar token and breaks the pretrained model."""
    import importlib.metadata as metadata

    version = metadata.version("selfies")
    assert version.startswith("1.0."), (
        f"selfies {version} is installed, but ChemGPT's vocabulary uses the "
        "v1.0 alphabet ([Branch1_1], [O-expl]). Pin selfies==1.0.4."
    )


def test_every_token_is_in_the_chemgpt_vocabulary(smiles, vocab) -> None:
    """The gate that the original notebook lacked."""
    encoded = [s for s in (smiles_to_selfies(x) for x in smiles) if s]
    assert len(encoded) == len(smiles), "some molecules failed to encode"
    report = vocabulary_gate(encoded, vocab)
    assert report.passed, report.summary


def test_stereochemistry_must_be_stripped(vocab) -> None:
    """Guards the second half of the fix.

    ChemGPT's vocabulary contains no stereo tokens whatsoever, so keeping
    stereochemistry reintroduces unknown tokens even on the correct alphabet.
    """
    chiral = "C[C@@H](O)[C@@H](C)Nc1nc(N)ncn1"
    with_stereo = smiles_to_selfies(standardize_smiles(chiral, strip_stereo=False))
    without = smiles_to_selfies(standardize_smiles(chiral, strip_stereo=True))

    assert vocabulary_gate([without], vocab).passed, "stripped form must be clean"
    assert not vocabulary_gate([with_stereo], vocab).passed, (
        "expected stereo tokens to be absent from the ChemGPT vocabulary; "
        "if this now passes, re-check the stereo policy in chemutils"
    )


def test_roundtrip_is_lossless(smiles) -> None:
    report = roundtrip_gate(smiles)
    assert report.passed, report.summary
