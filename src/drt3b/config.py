"""Project-wide paths and PDB/EMDB constants."""

from __future__ import annotations

from pathlib import Path

# Repository root is two levels above this file (src/drt3b/config.py)
ROOT: Path = Path(__file__).resolve().parents[2]

DATA: Path = ROOT / "data"
RAW: Path = DATA / "raw"
PROCESSED: Path = DATA / "processed"
SEQUENCES: Path = DATA / "sequences"

# Create directories on import so callers never have to think about it
for _dir in (RAW, PROCESSED, SEQUENCES):
    _dir.mkdir(parents=True, exist_ok=True)

# PDB accession codes
PDB_ELONGATING: str = "9Z6Y"
PDB_RESTING: str = "9Z6Z"

# EMDB map IDs (string, no leading zeros needed by the API)
EMDB_TRAPPED_HEXAMER: str = "75981"
EMDB_TRAPPED_PROTOMER: str = "75982"
EMDB_TRAPPED_DRT3A_NCRNA: str = "75983"

# Addgene plasmid IDs
ADDGENE_PLASMIDS: list[int] = [255316, 255317]
