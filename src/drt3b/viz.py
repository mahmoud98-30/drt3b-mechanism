"""3-D visualization helpers using py3Dmol."""

from __future__ import annotations

import io

import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import py3Dmol

_RNA_RESIDUES: frozenset[str] = frozenset(["A", "U", "G", "C"])
_DNA_RESIDUES: frozenset[str] = frozenset(["DA", "DT", "DG", "DC"])
_NUCLEIC_RESIDUES: frozenset[str] = _RNA_RESIDUES | _DNA_RESIDUES


def atoms_to_pdb_string(atoms: struc.AtomArray) -> str:
    """Serialize a biotite AtomArray to PDB-format text."""
    pdb_file = pdb.PDBFile()
    pdb.set_structure(pdb_file, atoms)
    buf = io.StringIO()
    pdb_file.write(buf)
    return buf.getvalue()


def show_complex(
    atoms: struc.AtomArray,
    chain_colors: dict[str, str] | None = None,
    width: int = 800,
    height: int = 600,
) -> py3Dmol.view:
    """Render the AtomArray in py3Dmol with sensible defaults.

    Protein chains: cartoon. Nucleic acids: sticks. HETATM ligands: sticks
    with yellowCarbon color scheme. chain_colors maps chain ID → CSS color string.
    """
    pdb_str = atoms_to_pdb_string(atoms)

    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_str, "pdb")

    # Default styles
    view.setStyle({"cartoon": {}})

    # Nucleic acid residues as sticks
    for resn in _NUCLEIC_RESIDUES:
        view.addStyle({"resn": resn}, {"stick": {}})

    # HETATM ligands as sticks with yellowCarbon coloring
    view.addStyle({"hetflag": True}, {"stick": {"colorscheme": "yellowCarbon"}})

    # Per-chain colors override the defaults
    if chain_colors:
        for chain_id, color in chain_colors.items():
            view.addStyle({"chain": chain_id}, {"cartoon": {"color": color}})
            # Re-apply nucleic acid sticks in the chain color if it's a nucleic chain
            chain_mask = atoms.chain_id == chain_id
            if chain_mask.any():
                chain_resnames = set(atoms[chain_mask].res_name)
                if chain_resnames & _NUCLEIC_RESIDUES:
                    view.addStyle({"chain": chain_id}, {"stick": {"color": color}})

    view.zoomTo()
    return view


def show_superposed(
    atoms_ref: struc.AtomArray,
    atoms_mob: struc.AtomArray,
    color_ref: str = "cornflowerblue",
    color_mob: str = "salmon",
    width: int = 900,
    height: int = 600,
) -> py3Dmol.view:
    """Render two superposed structures in the same py3Dmol window.

    The reference structure is opaque; the mobile is semi-transparent so
    you can see the differences where the two ribbons peel apart.

    WHAT TO LOOK FOR:
    • Regions where the two ribbons overlap perfectly = rigid, unchanged.
    • Regions where they diverge (ribbons separate) = conformational change
      — these are the moving parts of the molecular machine.
    """
    pdb_ref = atoms_to_pdb_string(atoms_ref)
    pdb_mob = atoms_to_pdb_string(atoms_mob)

    view = py3Dmol.view(width=width, height=height)

    # Model 0 = reference (elongating, 9Z6Y) — solid blue ribbon
    view.addModel(pdb_ref, "pdb")
    view.setStyle({"model": 0}, {"cartoon": {"color": color_ref, "opacity": 1.0}})

    # Model 1 = mobile (resting, 9Z6Z) — transparent red ribbon
    # opacity 0.55 lets you see through the resting state to the elongating beneath
    view.addModel(pdb_mob, "pdb")
    view.setStyle({"model": 1}, {"cartoon": {"color": color_mob, "opacity": 0.55}})

    # Nucleic acids as sticks in both models so the DNA product is visible
    for resn in _NUCLEIC_RESIDUES:
        view.addStyle({"resn": resn}, {"stick": {}})

    view.zoomTo()
    return view


def show_contacts(
    atoms: struc.AtomArray,
    contact_res_ids: list[int],
    highlight_chain: str,
    highlight_color: str = "red",
    width: int = 900,
    height: int = 600,
) -> py3Dmol.view:
    """Render the structure with contact residues shown as coloured spheres.

    WHAT YOU SEE:
    The whole protein is a grey translucent ribbon.
    Each highlighted residue is drawn as a sphere — the sphere sits at the
    Cα position and represents one amino acid that is physically touching
    either the DNA product or the Drt3a protein template.
    The size of the sphere is proportional to a typical amino acid side-chain.
    """
    pdb_str = atoms_to_pdb_string(atoms)
    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_str, "pdb")

    # Grey translucent ribbon for the whole structure
    view.setStyle({"cartoon": {"color": "lightgray", "opacity": 0.65}})

    # Highlight each contact residue as a sphere
    for res_id in contact_res_ids:
        view.addStyle(
            {"chain": highlight_chain, "resi": int(res_id)},
            {"sphere": {"color": highlight_color, "radius": 1.0}},
        )

    # DNA / RNA as yellow sticks so the product strand is visible
    for resn in _NUCLEIC_RESIDUES:
        view.addStyle({"resn": resn}, {"stick": {"colorscheme": "yellowCarbon"}})

    # Ligands / metal ions
    view.addStyle({"hetflag": True}, {"stick": {"colorscheme": "greenCarbon"}})

    view.zoomTo()
    return view
