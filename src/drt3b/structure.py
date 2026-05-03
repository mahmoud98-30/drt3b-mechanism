"""Structure loading, chain classification, and protomer extraction using biotite."""

from __future__ import annotations

from pathlib import Path

import biotite.structure as struc
import biotite.structure.io.pdbx as pdbx
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

# Standard residue name sets for mol_type classification
_AA_NAMES: frozenset[str] = frozenset(
    [
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
        "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
        "TYR", "VAL", "SEC", "PYL", "MSE",
    ]
)
_RNA_NAMES: frozenset[str] = frozenset(["A", "U", "G", "C"])
_DNA_NAMES: frozenset[str] = frozenset(["DA", "DT", "DG", "DC"])


def load_structure(cif_path: Path) -> struc.AtomArray:
    """Load model 1 from an mmCIF file and return a flat AtomArray."""
    pdbx_file = pdbx.CIFFile.read(str(cif_path))
    atoms = pdbx.get_structure(pdbx_file, model=1)
    # get_structure may return AtomArrayStack for multi-model files
    if isinstance(atoms, struc.AtomArrayStack):
        atoms = atoms[0]
    return atoms


def chain_inventory(atoms: struc.AtomArray) -> pd.DataFrame:
    """Summarise each chain: mol_type, residue count, atom count, sample residue names."""
    rows: list[dict[str, object]] = []
    for chain_id in np.unique(atoms.chain_id):
        chain_mask = atoms.chain_id == chain_id
        chain_atoms = atoms[chain_mask]

        res_ids = chain_atoms.res_id
        res_names = chain_atoms.res_name
        # Unique (res_id, res_name) pairs to count residues
        unique_pairs = np.unique(np.stack([res_ids, res_names], axis=1), axis=0)
        unique_resnames: list[str] = list(dict.fromkeys(unique_pairs[:, 1]))
        n_residues = len(unique_pairs)

        resname_set = set(unique_resnames)
        if resname_set & _AA_NAMES:
            mol_type = "protein"
        elif resname_set <= _RNA_NAMES:
            mol_type = "RNA"
        elif resname_set <= _DNA_NAMES:
            mol_type = "DNA"
        else:
            mol_type = "other"

        rows.append(
            {
                "chain_id": chain_id,
                "mol_type": mol_type,
                "n_residues": n_residues,
                "n_atoms": int(chain_mask.sum()),
                "example_residues": unique_resnames[:5],
            }
        )

    return pd.DataFrame(rows)


def identify_drt_chains(
    atoms: struc.AtomArray,
    drt3a_length_range: tuple[int, int] = (580, 700),
    drt3b_length_range: tuple[int, int] = (380, 450),
) -> dict[str, list[str]]:
    """Classify chains into drt3a, drt3b, rna, and dna by residue count.

    Returns a dict with keys 'drt3a', 'drt3b', 'rna', 'dna', each a list of chain IDs.
    """
    inv = chain_inventory(atoms)

    def _protein_chains_in_range(lo: int, hi: int) -> list[str]:
        mask = (
            (inv["mol_type"] == "protein")
            & (inv["n_residues"] >= lo)
            & (inv["n_residues"] <= hi)
        )
        return inv.loc[mask, "chain_id"].tolist()

    return {
        "drt3a": _protein_chains_in_range(*drt3a_length_range),
        "drt3b": _protein_chains_in_range(*drt3b_length_range),
        "rna": inv.loc[inv["mol_type"] == "RNA", "chain_id"].tolist(),
        "dna": inv.loc[inv["mol_type"] == "DNA", "chain_id"].tolist(),
    }


def extract_protomer(
    atoms: struc.AtomArray,
    drt3a_chain: str,
    drt3b_chain: str,
    ncrna_chain: str | None = None,
    include_ligands: bool = True,
    contact_cutoff: float = 5.0,
) -> struc.AtomArray:
    """Extract one protomer: named chains plus nearby ligand atoms.

    Uses a cKDTree distance query to include any atoms within *contact_cutoff* Å
    of the core selection.
    """
    core_chains = {drt3a_chain, drt3b_chain}
    if ncrna_chain is not None:
        core_chains.add(ncrna_chain)

    core_mask = np.isin(atoms.chain_id, list(core_chains))
    core_atoms = atoms[core_mask]

    if not include_ligands:
        return core_atoms

    # Build KD-tree on core atom coordinates
    tree = cKDTree(core_atoms.coord)

    # Find non-core atoms within contact_cutoff of any core atom
    non_core_mask = ~core_mask
    non_core_atoms = atoms[non_core_mask]
    if len(non_core_atoms) == 0:
        return core_atoms

    # Query: for each non-core atom, is it within cutoff of any core atom?
    distances, _ = tree.query(non_core_atoms.coord, workers=-1)
    nearby_mask_local = distances <= contact_cutoff

    # Map back to original indices
    non_core_indices = np.where(non_core_mask)[0]
    nearby_indices = non_core_indices[nearby_mask_local]

    if len(nearby_indices) == 0:
        return core_atoms

    extra_mask = np.zeros(len(atoms), dtype=bool)
    extra_mask[nearby_indices] = True

    return atoms[core_mask | extra_mask]


# ─────────────────────────────────────────────────────────────────────────────
# MECHANISM ANALYSIS HELPERS  (Week 2+)
# ─────────────────────────────────────────────────────────────────────────────

# Mapping from 3-letter amino-acid codes to 1-letter codes.
# We need this to turn a protein structure into a searchable text string.
_3TO1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O", "MSE": "M",
}


def superpose_on_chain(
    atoms_ref: struc.AtomArray,
    atoms_mob: struc.AtomArray,
    chain_id: str,
) -> tuple[struc.AtomArray, np.ndarray, np.ndarray]:
    """Superpose atoms_mob onto atoms_ref using Cα atoms of chain_id.

    Returns (fitted_full_mobile, residue_id_array, per_residue_rmsd_array).

    WHAT IS SUPERPOSITION?
    Imagine you have two photos of the same protein in different states.
    Superposition is rotating and sliding one photo until it overlaps the
    other as closely as possible — like aligning two transparencies on a
    lightbox. Once aligned, we measure how far each residue still differs.
    That distance is the RMSD (Root Mean Square Deviation), in Ångströms
    (1 Å = 0.1 nanometre = the width of a hydrogen atom).

    WHY USE Cα ATOMS ONLY?
    The Cα (alpha-carbon) is the central backbone atom shared by every
    amino acid. Using one Cα per residue ignores the floppy side-chains
    that stick out from the backbone and focuses on the overall shape.
    Think of it as comparing skeletons rather than comparing fully clothed
    figures — the skeleton tells you about posture without the clothing
    noise.
    """
    # ── 1. Extract Cα atoms for the target chain from both structures ──────
    # atom_name "CA" = alpha-carbon in protein residues.
    ca_ref = atoms_ref[
        (atoms_ref.chain_id == chain_id) & (atoms_ref.atom_name == "CA")
    ]
    ca_mob = atoms_mob[
        (atoms_mob.chain_id == chain_id) & (atoms_mob.atom_name == "CA")
    ]

    # ── 2. Keep only residues seen in BOTH structures ────────────────────────
    # Cryo-EM sometimes cannot place flexible loops (the electron density is
    # too blurry). Those residues are absent from the model.  We can only
    # measure movement for residues that are resolved in both states.
    common_res = sorted(set(ca_ref.res_id.tolist()) & set(ca_mob.res_id.tolist()))
    ca_ref_c = ca_ref[np.isin(ca_ref.res_id, common_res)]
    ca_mob_c = ca_mob[np.isin(ca_mob.res_id, common_res)]

    # ── 3. Superimpose — Kabsch algorithm ────────────────────────────────────
    # The Kabsch algorithm finds the single rotation matrix that minimises
    # the sum of squared distances between all paired Cα atoms.  biotite
    # returns the transformation object so we can apply the same rotation
    # to the full structure (not just the chain used for fitting).
    _, transform = struc.superimpose(ca_ref_c, ca_mob_c)

    # ── 4. Apply the rotation/translation to the entire mobile structure ─────
    # We fitted using Drt3b Cα, but we want all atoms (Drt3a, ncRNA, DNA)
    # to be in the new coordinate frame so the 3-D view is correct.
    atoms_mob_fit: struc.AtomArray = transform.apply(atoms_mob)

    # ── 5. Per-residue RMSD = Euclidean distance between paired Cα atoms ─────
    # High RMSD → that residue moved a lot (part of the machinery that moves).
    # Low RMSD  → that residue is rigid (part of the stable core scaffold).
    ca_fit = atoms_mob_fit[
        (atoms_mob_fit.chain_id == chain_id) & (atoms_mob_fit.atom_name == "CA")
    ]
    ca_fit_c = ca_fit[np.isin(ca_fit.res_id, common_res)]
    per_res_rmsd = np.linalg.norm(ca_ref_c.coord - ca_fit_c.coord, axis=1)

    return atoms_mob_fit, np.array(common_res, dtype=int), per_res_rmsd


def find_contacts(
    atoms: struc.AtomArray,
    source_chain: str,
    target_chains: list[str],
    cutoff: float = 4.0,
) -> pd.DataFrame:
    """Find residues in source_chain whose atoms are within cutoff Å of target_chains.

    Returns a DataFrame: res_id | res_name | min_dist_A, sorted by residue number.

    WHAT IS A CONTACT?
    Two atoms can interact chemically when they are very close together:
      • Hydrogen bond  : ~2–3 Å   (weak but directional)
      • Van der Waals  : ~3–4 Å   (general stickiness between atoms)
      • Salt bridge    : ~3–4 Å   (opposite charges attracting)
    By finding all residues within 4 Å of the DNA or of Drt3a, we identify
    exactly which amino acids of Drt3b are "touching" and therefore functionally
    important — these are the residues responsible for gripping the product or
    reading the template.

    WHY A KD-TREE?
    A naïve approach checks every source atom against every target atom.
    With ~80 000 atoms that is ~6 billion comparisons.  A KD-tree spatially
    partitions atoms like a 3-D phone directory so nearest-neighbour searches
    run in O(log N) instead of O(N²).
    """
    source = atoms[atoms.chain_id == source_chain]
    target = atoms[np.isin(atoms.chain_id, np.array(target_chains))]

    if len(target) == 0:
        return pd.DataFrame(columns=["res_id", "res_name", "min_dist_A"])

    # Build spatial index on target atoms, query from source atoms
    tree = cKDTree(target.coord)
    min_dists, _ = tree.query(source.coord, workers=-1)

    rows: list[dict[str, object]] = []
    for res_id in np.unique(source.res_id):
        mask = source.res_id == res_id
        min_d = float(min_dists[mask].min())
        if min_d <= cutoff:
            rows.append(
                {
                    "res_id": int(res_id),
                    "res_name": str(source.res_name[mask][0]),
                    "min_dist_A": round(min_d, 2),
                }
            )

    return pd.DataFrame(rows).sort_values("res_id").reset_index(drop=True)


def extract_sequence(
    atoms: struc.AtomArray, chain_id: str
) -> tuple[list[int], str]:
    """Extract the one-letter amino-acid sequence from a protein chain.

    Returns (list_of_residue_ids, one_letter_sequence_string).

    WHAT IS A PROTEIN SEQUENCE?
    Proteins are chains of amino acids linked end-to-end.  There are 20
    standard amino acids, each with a single-letter code (e.g. A = Alanine,
    D = Aspartate, Y = Tyrosine).  The sequence is read from the N-terminus
    (first amino acid synthesised by the ribosome) to the C-terminus (last).
    The sequence determines the protein's 3-D fold and its function.

    WHY ONE-LETTER CODES?
    A 416-residue protein as three-letter codes = 1248 characters; as
    one-letter codes = 416 characters.  The compact form can be searched
    with regular expressions, aligned with BLAST, or fed into ML models.
    """
    # Use Cα atoms — one per residue, unambiguous N→C order
    ch = atoms[(atoms.chain_id == chain_id) & (atoms.atom_name == "CA")]
    order = np.argsort(ch.res_id)

    seen: dict[int, str] = {}
    for i in order:
        rid = int(ch.res_id[i])
        rname = str(ch.res_name[i])
        if rid not in seen:
            # X = unknown/non-standard residue (e.g. modified amino acid)
            seen[rid] = _3TO1.get(rname, "X")

    res_ids = list(seen.keys())
    sequence = "".join(seen[r] for r in res_ids)
    return res_ids, sequence
