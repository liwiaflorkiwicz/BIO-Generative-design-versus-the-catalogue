"""Stage 01: curate the raw ChEMBL export.

    python scripts/run_curation.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.curate import curate

if __name__ == "__main__":
    df, report = curate()
    p = report["pic50"]
    print(f"\npIC50: median {p['median']} (IQR {p['q1']}-{p['q3']}), range {p['min']}-{p['max']}")
    r = report["replicates"]
    print(f"compounds measured more than once: {r['compounds_with_repeats']} "
          f"(median spread {r['median_spread_of_repeats']} log units)")
