"""Project-wide paths, seeds and model identifiers.

Every path is derived from the repository root, never from the current
working directory, so notebooks and scripts behave identically no matter
where they are launched from. The first rebuild of this project wrote its
model to the filesystem root because it used ``Path("..").resolve()``.
"""
from __future__ import annotations

from pathlib import Path

# src/config.py -> src/ -> repository root
ROOT = Path(__file__).resolve().parent.parent

DATA_RAW = ROOT / "data" / "raw"
DATA_PROCESSED = ROOT / "data" / "processed"
DATA_EXTERNAL = ROOT / "data" / "external"
MODELS = ROOT / "models"
RESULTS = ROOT / "results"
DOCKING = ROOT / "docking"

SEED = 42

# --- target -----------------------------------------------------------------
TARGET_NAME = "CDK2"
TARGET_UNIPROT = "P24941"
TARGET_CHEMBL = "CHEMBL301"
RECEPTOR_PDB = "1DI8"      # validated by redocking: 1.00 A. See docs/02_docking.md.
RECEPTOR_LIGAND = "DTQ"    # 4-anilinoquinazoline co-crystallised in 1DI8
RECEPTOR_CHAIN = "A"

CHEMBL_EXPORT = DATA_RAW / f"{TARGET_NAME}_chembl.csv"

# --- generator --------------------------------------------------------------
# Same 684-token vocabulary in both; 4.7M is the fast smoke-test profile.
GENERATOR_MODEL = "ncfrey/ChemGPT-19M"
GENERATOR_MODEL_SMOKE = "ncfrey/ChemGPT-4.7M"

# --- shared experiment budget -----------------------------------------------
# Number of QSAR scoring calls granted to EACH arm. The comparison is only
# meaningful if both arms spend the SAME budget -- not a large one.
#
# 30k, not the 100k first proposed. The budget is almost entirely a cost on
# the generative arm: the catalogue scores 100k in minutes, while generation
# was measured at 268 ms/molecule on this CPU, so 100k would be 7.4 h of
# sampling alone (~13 h for the whole stage). 30k keeps the stage to one
# overnight run and changes nothing about the validity of the comparison.
SCORING_BUDGET = 30_000
TOP_K = 50


def ensure_dirs() -> None:
    """Create the generated-output directories if they are missing."""
    for d in (DATA_PROCESSED, DATA_EXTERNAL, MODELS, RESULTS, DOCKING):
        d.mkdir(parents=True, exist_ok=True)
