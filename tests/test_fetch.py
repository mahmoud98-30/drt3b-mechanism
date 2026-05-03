"""Tests for drt3b.fetch — focus on caching behavior."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from drt3b import fetch


def test_fetch_pdb_cache_hit_skips_network(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """If the .cif file already exists, fetch_pdb must not make any network request."""
    pdb_id = "9Z6Y"
    # Redirect RAW to tmp_path so we don't touch the real data directory
    monkeypatch.setattr(fetch, "RAW", tmp_path)

    # Pre-create the expected destination file
    dest = tmp_path / f"{pdb_id}.cif"
    dest.write_text("placeholder")

    mock_get = MagicMock()
    with patch("drt3b.fetch.requests.get", mock_get):
        result = fetch.fetch_pdb(pdb_id)

    mock_get.assert_not_called()
    assert result == dest


def test_fetch_emdb_map_cache_hit_skips_network(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """If the .map file already exists, fetch_emdb_map must not make any network request."""
    emdb_id = "75981"
    monkeypatch.setattr(fetch, "RAW", tmp_path)

    dest = tmp_path / f"emd_{emdb_id}.map"
    dest.write_text("placeholder")

    mock_get = MagicMock()
    with patch("drt3b.fetch.requests.get", mock_get):
        result = fetch.fetch_emdb_map(emdb_id)

    mock_get.assert_not_called()
    assert result == dest


def test_fetch_addgene_cache_hit_skips_network(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """If the .gbk file already exists, fetch_addgene_genbank must not make any network request."""
    plasmid_id = 255316
    monkeypatch.setattr(fetch, "SEQUENCES", tmp_path)

    dest = tmp_path / f"addgene_{plasmid_id}.gbk"
    dest.write_text("placeholder")

    mock_get = MagicMock()
    with patch("drt3b.fetch.requests.get", mock_get):
        result = fetch.fetch_addgene_genbank(plasmid_id)

    mock_get.assert_not_called()
    assert result == dest
