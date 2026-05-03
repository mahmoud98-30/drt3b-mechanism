"""Download PDB structures, EMDB maps, and Addgene plasmid sequences."""

from __future__ import annotations

import gzip
import logging
import shutil
from pathlib import Path

import requests
from tqdm import tqdm

from drt3b.config import RAW, SEQUENCES

logger = logging.getLogger(__name__)

_RCSB_CIF_URL = "https://files.rcsb.org/download/{id}.cif.gz"
_EMDB_MAP_URL = (
    "https://files.wwpdb.org/pub/emdb/structures/EMD-{id}/map/emd_{id}.map.gz"
)
_ADDGENE_SEQUENCES_URL = "https://www.addgene.org/{id}/sequences/"

_CHUNK = 1 << 20  # 1 MiB


def _streaming_download(url: str, dest: Path) -> None:
    """Download *url* to *dest* with a tqdm progress bar, streaming in chunks."""
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    with requests.get(url, stream=True, timeout=60) as resp:
        resp.raise_for_status()
        total = int(resp.headers.get("content-length", 0)) or None
        with (
            tmp.open("wb") as fh,
            tqdm(
                total=total,
                unit="B",
                unit_scale=True,
                unit_divisor=1024,
                desc=dest.name,
                leave=False,
            ) as bar,
        ):
            for chunk in resp.iter_content(chunk_size=_CHUNK):
                fh.write(chunk)
                bar.update(len(chunk))
    tmp.rename(dest)


def fetch_pdb(pdb_id: str) -> Path:
    """Download an mmCIF file from RCSB and cache it in RAW.

    Returns the path to the decompressed .cif file; skips download if already cached.
    """
    pdb_id = pdb_id.upper()
    dest = RAW / f"{pdb_id}.cif"
    if dest.exists():
        logger.info("Cache hit: %s", dest)
        return dest

    gz_dest = RAW / f"{pdb_id}.cif.gz"
    url = _RCSB_CIF_URL.format(id=pdb_id)
    logger.info("Downloading %s → %s", url, gz_dest)
    _streaming_download(url, gz_dest)

    logger.info("Decompressing %s", gz_dest)
    with gzip.open(gz_dest, "rb") as gz_fh, dest.open("wb") as out_fh:
        shutil.copyfileobj(gz_fh, out_fh)
    gz_dest.unlink()
    return dest


def fetch_emdb_map(emdb_id: str) -> Path:
    """Download an EMDB .map file and cache it in RAW.

    Returns the path to the decompressed .map file; skips download if already cached.
    """
    dest = RAW / f"emd_{emdb_id}.map"
    if dest.exists():
        logger.info("Cache hit: %s", dest)
        return dest

    gz_dest = RAW / f"emd_{emdb_id}.map.gz"
    url = _EMDB_MAP_URL.format(id=emdb_id)
    logger.info("Downloading %s → %s", url, gz_dest)
    _streaming_download(url, gz_dest)

    logger.info("Decompressing %s", gz_dest)
    with gzip.open(gz_dest, "rb") as gz_fh, dest.open("wb") as out_fh:
        shutil.copyfileobj(gz_fh, out_fh)
    gz_dest.unlink()
    return dest


def fetch_addgene_genbank(plasmid_id: int) -> Path:
    """Scrape and download a GenBank file for an Addgene plasmid.

    Raises RuntimeError with manual-download instructions if scraping fails.
    Returns the path to the cached .gbk file.
    """
    dest = SEQUENCES / f"addgene_{plasmid_id}.gbk"
    if dest.exists():
        logger.info("Cache hit: %s", dest)
        return dest

    page_url = _ADDGENE_SEQUENCES_URL.format(id=plasmid_id)
    logger.info("Scraping sequence links from %s", page_url)

    try:
        resp = requests.get(page_url, timeout=30)
        resp.raise_for_status()
    except requests.RequestException as exc:
        raise RuntimeError(_manual_instructions(plasmid_id)) from exc

    # Look for a direct link to a .gbk file embedded in the page HTML
    import re

    gbk_urls = re.findall(r'href="([^"]*\.gbk[^"]*)"', resp.text)
    if not gbk_urls:
        raise RuntimeError(_manual_instructions(plasmid_id))

    gbk_url = gbk_urls[0]
    if gbk_url.startswith("/"):
        gbk_url = "https://www.addgene.org" + gbk_url

    logger.info("Downloading GenBank file: %s", gbk_url)
    _streaming_download(gbk_url, dest)
    return dest


def _manual_instructions(plasmid_id: int) -> str:
    return (
        f"Could not automatically download GenBank file for Addgene plasmid {plasmid_id}. "
        f"Please visit https://www.addgene.org/{plasmid_id}/sequences/ in your browser, "
        f"download the .gbk file manually, and save it to "
        f"data/sequences/addgene_{plasmid_id}.gbk"
    )
