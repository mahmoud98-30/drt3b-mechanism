# DRT3b Mechanism Analysis

A reproducible Python analysis of the DRT3 anti-phage reverse transcriptase complex
described in Deng et al., *Science* 2026 (DOI: 10.1126/science.aed1656).

---

## Scientific Background

### What is DRT3?

DRT3 (Defence-associated Reverse Transcriptase 3) is a bacterial anti-phage immune
system. When a phage infects a bacterium, the DRT3 complex detects the threat and
synthesises a short double-stranded poly(GT/CA) DNA signal that triggers defence.

The system is built from three components assembled into a **D3-symmetric 6:6:6 hexamer**:

| Component | Role | Chains in hexamer |
|---|---|---|
| Drt3a | RNA-templated reverse transcriptase; also acts as the protein template for Drt3b | 6 copies |
| Drt3b | Protein-templated reverse transcriptase; reads Drt3a's surface instead of RNA | 6 copies |
| ncRNA | Conserved non-coding RNA scaffold that organises the complex | 6 copies |

### Why is Drt3b unusual?

Nearly all known reverse transcriptases use an RNA strand as their template to specify
which DNA sequence to make. **Drt3b is different: it reads the surface of a protein
(Drt3a) as its template.** This is an exceptionally rare mechanism — Drt3b is one of
the first characterised examples of a protein-templated polymerase.

The catalytic engine is centred on the conserved **YADD motif** (residues 195–198),
shared with RNA-templated retron RTs. Everything else — the template-reading surface,
the thumb domain movement, the active-site contacts — has been adapted for protein
templating.

### Two structural states

The Deng et al. paper deposited two cryo-EM structures that bracket the catalytic cycle:

- **9Z6Y (elongating)** — caught mid-synthesis with a poly(GT) strand in the active site.
  Both template contacts and the incoming nucleotide geometry are resolved.
- **9Z6Z (resting)** — the same 6:6:6 complex without a growing DNA chain.
  Comparing resting vs. elongating reveals every atom that moves during catalysis.

A third dataset (EMD-75981/75982/75983) traps the complex with chain-terminating
nucleotide analogs (ddATP + dCTP), locking the active site in a pre-translocation
intermediate at sub-3 Å resolution.

---

## Setup

Requires Python ≥ 3.10 and [uv](https://github.com/astral-sh/uv).

```bash
uv venv
source .venv/bin/activate
uv pip install -e ".[dev]"
```

To install MAFFT (needed for MSA analysis):

```bash
# macOS
brew install mafft

# conda
conda install -c bioconda mafft
```

---

## Running the Notebooks

```bash
jupyter lab
```

Open notebooks in order — each builds on the data cached by the previous one.
Structure files and EMDB maps are downloaded on first run and cached in `data/raw/`;
subsequent runs skip the network entirely.

---

## Project Layout

```
drt3b-mechanism/
├── pyproject.toml              # package metadata + dependencies
├── README.md
├── .gitignore
├── data/
│   ├── raw/                    # downloaded .cif and .map files (git-ignored)
│   ├── processed/              # extracted protomers, e.g. 9Z6Y_protomer.cif
│   ├── sequences/              # Addgene GenBank files (git-ignored)
│   ├── rmsd_drt3b.png          # per-residue RMSD plot
│   ├── contacts_drt3b.png      # active-site contact map
│   └── mechanism_summary.png   # four-panel mechanistic summary figure
├── src/drt3b/
│   ├── config.py               # paths and PDB/EMDB accession constants
│   ├── fetch.py                # download helpers: PDB, EMDB, Addgene
│   ├── structure.py            # biotite chain analysis, protomer extraction, mechanism
│   └── viz.py                  # py3Dmol 3-D rendering helpers
├── notebooks/
│   ├── 01_fetch_and_inspect.ipynb   # download structures, inspect chain inventory
│   └── 02_mechanism.ipynb           # full mechanistic analysis (Steps 1–5)
├── tests/
│   └── test_fetch.py           # caching behaviour tests (3 tests)
└── docs/
    └── msa_plan.md             # detailed plan for MSA signature analysis
```

---

## Source Modules

### `src/drt3b/config.py`

Project-wide paths and biological accession constants. Imported by every other module.

```python
ROOT, DATA, RAW, PROCESSED, SEQUENCES   # Path constants — auto-created on import

PDB_ELONGATING = "9Z6Y"   # active state hexamer
PDB_RESTING    = "9Z6Z"   # resting state hexamer

EMDB_TRAPPED_HEXAMER     = "75981"   # full hexamer + ddATP/dCTP
EMDB_TRAPPED_PROTOMER    = "75982"   # single protomer
EMDB_TRAPPED_DRT3A_NCRNA = "75983"   # Drt3a–ncRNA sub-complex

ADDGENE_PLASMIDS = [255316, 255317]   # expression plasmids deposited with paper
```

### `src/drt3b/fetch.py`

Network download functions with transparent local caching. Every function checks
whether the output file already exists and skips the network if so.

| Function | Downloads | Caches to |
|---|---|---|
| `fetch_pdb(pdb_id)` | mmCIF from RCSB | `data/raw/<ID>.cif` |
| `fetch_emdb_map(emdb_id)` | EMDB density map | `data/raw/emd_<ID>.map` |
| `fetch_addgene_genbank(plasmid_id)` | GenBank file from Addgene | `data/sequences/addgene_<ID>.gbk` |

All downloads stream in 1 MiB chunks with a tqdm progress bar. Compressed `.gz` files
are decompressed in-place; the `.gz` is deleted after successful decompression. An
atomic rename (`file.tmp` → `file`) prevents partial files from being mistaken for
successful downloads if a transfer is interrupted.

### `src/drt3b/structure.py`

All structure-level analysis, built on [biotite](https://www.biotite-python.org/) and
scipy. Uses `AtomArray` throughout; never converts to biopython objects.

**Loading and inventory**

| Function | Returns | Notes |
|---|---|---|
| `load_structure(cif_path)` | `AtomArray` | Reads model 1; flattens `AtomArrayStack` if multi-model |
| `chain_inventory(atoms)` | `DataFrame` | chain_id, mol_type, n_residues, n_atoms, example_residues |
| `identify_drt_chains(atoms)` | `dict[str, list[str]]` | Classifies chains into drt3a/drt3b/rna/dna by residue-count ranges |

**Protomer extraction**

`extract_protomer(atoms, drt3a_chain, drt3b_chain, ncrna_chain, include_ligands, contact_cutoff)`

Selects the named chains plus any non-chain atoms (ligands, metal ions) within
`contact_cutoff` Å of the core selection using a cKDTree distance query.
The extracted protomer is saved to `data/processed/`.

**Mechanism analysis**

| Function | Purpose |
|---|---|
| `superpose_on_chain(atoms_ref, atoms_mob, chain_id)` | Kabsch superposition on Cα atoms; returns fitted mobile structure + per-residue RMSD array |
| `find_contacts(atoms, source_chain, target_chains, cutoff)` | cKDTree contact search; returns DataFrame of residues within cutoff Å |
| `extract_sequence(atoms, chain_id)` | One-letter amino-acid sequence from a chain; returns (res_id_list, sequence_string) |

### `src/drt3b/viz.py`

Interactive 3-D visualisation using [py3Dmol](https://3dmol.csb.pitt.edu/), designed
for Jupyter notebook output.

| Function | Renders |
|---|---|
| `show_complex(atoms, chain_colors)` | Single structure — protein as cartoon, nucleic acids and ligands as sticks |
| `show_superposed(atoms_ref, atoms_mob)` | Two structures overlaid — reference solid blue, mobile semi-transparent salmon |
| `show_contacts(atoms, contact_res_ids, highlight_chain)` | Grey ribbon with contact residues as coloured spheres; DNA/RNA as yellow sticks |

`atoms_to_pdb_string(atoms)` is the internal serialiser that converts a biotite
`AtomArray` to PDB-format text for py3Dmol ingestion.

---

## Data

### Deposited Structures

| Accession | State | Resolution | Contents |
|---|---|---|---|
| PDB 9Z6Y | Elongating (active) | ~2.5 Å | 6:6:6 hexamer + poly(GT) DNA product |
| PDB 9Z6Z | Resting | ~2.8 Å | 6:6:6 hexamer, no DNA |
| EMDB 75981 | Trapped (ddATP+dCTP) | ~2.9 Å | Full hexamer cryo-EM map |
| EMDB 75982 | Trapped (ddATP+dCTP) | <3 Å | Single protomer cryo-EM map |
| EMDB 75983 | Trapped (ddATP+dCTP) | <3 Å | Drt3a–ncRNA sub-complex map |

### Addgene Plasmids

| Plasmid ID | Contents |
|---|---|
| 255316 | Expression construct 1 deposited by Deng et al. |
| 255317 | Expression construct 2 deposited by Deng et al. |

### Generated Outputs

| File | Description |
|---|---|
| `data/processed/9Z6Y_protomer.cif` | Single Drt3a+Drt3b+ncRNA protomer extracted from 9Z6Y |
| `data/rmsd_drt3b.png` | Per-residue Cα RMSD between resting and elongating states |
| `data/contacts_drt3b.png` | Bar chart of Drt3b residues contacting DNA and Drt3a |
| `data/mechanism_summary.png` | Four-panel summary figure: RMSD + contacts + YADD + trapped map |

---

## Notebooks

### `01_fetch_and_inspect.ipynb`

Downloads all structures and maps, prints chain inventories, extracts one protomer,
and renders an initial interactive 3-D view. Entry point for first-time setup.

### `02_mechanism.ipynb` — Five-Step Mechanistic Analysis

**Step 1 — Conformational change**
Superpose 9Z6Z (resting) onto 9Z6Y (elongating) using Drt3b Cα atoms (Kabsch algorithm).
Plot per-residue RMSD along the chain; mark residues > 2 Å. Identifies the thumb domain
as the primary mover — it opens ~4–5 Å between states to accommodate the growing strand.
Renders the two states as overlaid semi-transparent ribbons in py3Dmol.

**Step 2 — Active-site contacts**
Run `find_contacts()` at 4 Å cutoff from Drt3b to: (a) DNA product chains, (b) Drt3a
template chains. Produces a ranked contact list and bar-chart figure. Identifies the
residues physically gripping the product strand and reading the protein template.

**Step 3 — YADD catalytic motif**
Use `extract_sequence()` to extract the Drt3b sequence, then search with a regex for
the YADD motif (Tyr-Ala-Asp-Asp). Prints the motif's residue numbers and surrounding
sequence context. Cross-references YADD residues against the contact list to confirm
they interface with the incoming nucleotide.

**Step 4 — Trapped-state map**
Downloads EMDB 75982 (single-protomer trapped-state density map) and reports the file
size and path. Placeholder for future mrcfile-based map analysis.

**Step 5 — Summary figure**
Assembles a four-panel matplotlib figure:
- **Panel A** Per-residue RMSD profile
- **Panel B** Contact residue bar chart (DNA contacts vs. Drt3a contacts)
- **Panel C** YADD motif sequence context (text annotation)
- **Panel D** Placeholder for trapped-state map cross-section

---

## Tests

```bash
pytest tests/
```

Three unit tests in `tests/test_fetch.py` verify caching behaviour by monkeypatching
`RAW` / `SEQUENCES` to a temporary directory and asserting that `requests.get` is
never called when the output file already exists. This protects against accidental
network calls during CI.

---

## Roadmap — MSA Signature Analysis

Detailed plan: [`docs/msa_plan.md`](docs/msa_plan.md)

Goal: identify which Drt3b residues outside the YADD motif are uniquely conserved
in protein-templated RTs but not in retron RTs — the molecular fingerprint of
protein-templating specificity.

**Three phases:**

1. **Sequence collection** (`drt3b/sequences.py`)
   Fetch Drt3b homologs, retron RTs (Ec86, Ec48, Ca6, Sen2), and classical RTs
   (HIV-1 p66, MLV, TERT) from UniProt. Cache FASTA files under `data/raw/sequences/`.

2. **Alignment + conservation scoring** (`drt3b/align.py`)
   Align with MAFFT; compute Shannon entropy per column for three subgroups.
   Signature residues = high conservation in protein-templated group, low in retron group.

3. **Structural mapping + visualisation**
   - Sequence logo (logomaker) around YADD motif
   - Conservation score overlaid on RMSD plot
   - 3-D structure coloured by signature score (reusing `show_contacts()`)
   - Overlap table: signature residues that are also active-site contacts → mutagenesis candidates

**New dependencies:** `mafft` (external binary), `logomaker` (pip).

**Deliverable:** `data/mechanism_msa_signature.png` — four-panel figure (logo, conservation
profile, 3-D map, candidate table).

---

## Dependencies

| Package | Purpose |
|---|---|
| `biotite` | Structure loading, superposition, sequence extraction (preferred over biopython) |
| `numpy` | Array arithmetic |
| `pandas` | Tabular data (chain inventories, contact tables) |
| `scipy` | cKDTree for O(log N) distance queries |
| `matplotlib` / `seaborn` | Plotting |
| `py3Dmol` | Interactive 3-D molecular rendering in Jupyter |
| `requests` / `tqdm` | Streaming downloads with progress bars |
| `jupyterlab` | Notebook environment |
| `biopython` | Available but not used for structure work; reserved for sequence utilities |

Dev extras: `pytest`, `ruff` (linter, line-length 100), `mypy` (strict mode, Python 3.10).

---

## Reference

Deng et al. "Protein-templated reverse transcription in a D3-symmetric anti-phage
defence hexamer." *Science* (2026). DOI: [10.1126/science.aed1656](https://doi.org/10.1126/science.aed1656)
