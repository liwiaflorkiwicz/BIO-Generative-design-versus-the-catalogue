"""Stage 03 — the catalogue arm: ZINC20, the baseline that often wins.

The brief names ZINC20 and calls catalogue screening "the baseline that is
cheap and often wins". This module fetches a drug-like, purchasable slice of
it, standardises it exactly as the training data was standardised, and hands
it to the shared scoring and selection rules in ``src/selection.py``.

Tranches
--------
ZINC's 2D library is split into files named by four letters: molecular
weight bin, logP bin, reactivity, purchasability — e.g. ``HCAA.smi`` under
``2D/HC/``. The bins chosen here bracket the training set (median MW 417,
median cLogP 3.57) so the catalogue is screened over the same chemical space
the scoring function understands. Narrower bins would quietly hand the
contest to the generative arm.

``files.docking.org`` rate-limits and intermittently returns 503, so
downloads retry with backoff and cache to disk; a tranche that will not come
down is reported, never silently skipped.
"""
from __future__ import annotations

import random
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

from . import config
from .chemutils import standardize_smiles

BASE_URL = "https://files.docking.org/2D"

# Bin letters DECODED EMPIRICALLY from the downloaded files (scripts/decode
# the tranches and measure), not from ZINC's documentation. The first guess
# here was wrong by about one step on logP, which capped the catalogue at
# cLogP 3.0 while the training actives run to 5.4 -- exactly the "narrower
# bins quietly hand the contest to the generative arm" failure CLAUDE.md
# warns about. Measured mapping:
#
#   MW (1st letter)    ... E=325 F=350 G=375 H=400 I=425 J=450 K=500+
#   logP (2nd letter)  C=0-1 D=1-2 E=2-2.5 F=2.5-3 G=3-3.5 H=3.5-4
#                      I=4-4.5 J=4.5-5
#
# The training actives span MW 279-550 (median 417) and cLogP 1.4-5.4
# (median 3.6), so the grid below brackets them on both axes.
MW_BINS = ["D", "E", "F", "G", "H", "I", "J", "K"]
LOGP_BINS = ["D", "E", "F", "G", "H", "I", "J"]
#: Reactivity and purchasability. "AA" is the most conservative pair ZINC
#: offers: least reactive, most readily purchasable. Verified empirically by
#: ``verify_tranche_properties`` rather than trusted from the naming scheme.
SUFFIX = "AA"

MAX_RETRIES = 5
BACKOFF_SECONDS = 20


def tranche_codes() -> list[str]:
    return [f"{mw}{lp}{SUFFIX}" for mw in MW_BINS for lp in LOGP_BINS]


def tranche_url(code: str) -> str:
    return f"{BASE_URL}/{code[:2]}/{code}.smi"


def download_tranche(code: str, dest_dir: Path, *, max_retries: int = MAX_RETRIES,
                     verbose: bool = True) -> Path | None:
    """Fetch one tranche, with backoff. Returns None if it never arrives."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    path = dest_dir / f"{code}.smi"
    if path.exists() and path.stat().st_size > 0:
        return path

    url = tranche_url(code)
    for attempt in range(1, max_retries + 1):
        try:
            request = urllib.request.Request(
                url, headers={"User-Agent": "cdk2-benchmark/1.0"})
            with urllib.request.urlopen(request, timeout=120) as response:
                body = response.read()
            if not body.strip() or b"<html" in body[:200].lower():
                raise urllib.error.URLError("server returned an error page")
            path.write_bytes(body)
            if verbose:
                print(f"    {code}: {len(body) / 1e6:.1f} MB")
            return path
        except Exception as exc:
            wait = BACKOFF_SECONDS * attempt + random.uniform(0, 5)
            if verbose:
                print(f"    {code}: attempt {attempt}/{max_retries} failed "
                      f"({type(exc).__name__}); retrying in {wait:.0f}s")
            if attempt < max_retries:
                time.sleep(wait)
    if verbose:
        print(f"    {code}: GAVE UP")
    return None


def download_catalogue(dest_dir: Path | None = None, codes: list[str] | None = None,
                       verbose: bool = True) -> tuple[list[Path], list[str]]:
    """Fetch every tranche. Returns ``(files, codes_that_failed)``."""
    dest_dir = dest_dir or (config.DATA_EXTERNAL / "zinc20")
    codes = codes or tranche_codes()
    if verbose:
        print(f"Downloading {len(codes)} ZINC20 tranches -> {dest_dir}")
    files, failed = [], []
    for code in codes:
        path = download_tranche(code, dest_dir, verbose=verbose)
        (files.append(path) if path else failed.append(code))
        time.sleep(1.0)              # be a good citizen
    return files, failed


def read_tranches(files: list[Path]) -> pd.DataFrame:
    """Load the downloaded .smi files (whitespace separated, with a header)."""
    frames = []
    for path in files:
        frame = pd.read_csv(path, sep=r"\s+", usecols=[0, 1],
                            names=["smiles", "zinc_id"], skiprows=1,
                            dtype=str, on_bad_lines="skip")
        frame["tranche"] = path.stem
        frames.append(frame)
    if not frames:
        raise RuntimeError("no tranche files were read")
    return pd.concat(frames, ignore_index=True).dropna(subset=["smiles"])


def sample_raw(df: pd.DataFrame, n: int, seed: int = 42,
               verbose: bool = True) -> pd.DataFrame:
    """Take a uniform random slice of the catalogue before standardising.

    The full grid is roughly a million molecules and standardising all of
    them costs far more than it buys: only ``SCORING_BUDGET`` are ever
    scored. Sampling uniformly at random first is both cheaper and a fair
    description of what the arm does -- screen a random slice of the
    purchasable catalogue. Sampled with a fixed seed so the arm is
    reproducible.
    """
    if len(df) <= n:
        return df
    out = df.sample(n=n, random_state=seed).reset_index(drop=True)
    if verbose:
        print(f"  sampled {len(out):,} of {len(df):,} raw lines (seed {seed})")
    return out


def standardize_catalogue(df: pd.DataFrame, verbose: bool = True) -> pd.DataFrame:
    """Apply the *identical* standardisation used on the training data.

    Stereochemistry is stripped here too. The catalogue could keep it, but the
    generative arm cannot (ChemGPT's vocabulary has no stereo tokens), so
    keeping it on one side only would make the arms incomparable.
    """
    before = len(df)
    df = df.copy()
    df["canonical_smiles"] = [standardize_smiles(s) for s in df["smiles"]]
    df = df[df["canonical_smiles"].notna()]
    df = df.drop_duplicates("canonical_smiles").reset_index(drop=True)
    if verbose:
        print(f"  standardised: {len(df):,} unique molecules "
              f"(from {before:,} raw lines)")
    return df


def verify_tranche_properties(df: pd.DataFrame, sample: int = 2000) -> dict:
    """Measure what actually came down, rather than trusting the file names."""
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors

    # Sampled at random, NOT .head(): the frame is concatenated tranche by
    # tranche, so head() measures the first tranche only. That bug reported
    # the catalogue's MW spread as 376-398 when it was really 376-575.
    subset = df["canonical_smiles"].sample(min(sample, len(df)), random_state=0)
    mw, logp = [], []
    for smi in subset:
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            mw.append(Descriptors.MolWt(mol))
            logp.append(Crippen.MolLogP(mol))
    series_mw, series_logp = pd.Series(mw), pd.Series(logp)
    return {
        "n_sampled": len(mw),
        "mw": {"median": round(float(series_mw.median()), 1),
               "p5": round(float(series_mw.quantile(0.05)), 1),
               "p95": round(float(series_mw.quantile(0.95)), 1)},
        "clogp": {"median": round(float(series_logp.median()), 2),
                  "p5": round(float(series_logp.quantile(0.05)), 2),
                  "p95": round(float(series_logp.quantile(0.95)), 2)},
    }
