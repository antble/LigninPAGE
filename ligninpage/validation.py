"""Lignin validity check applied before a SMILES is converted to 3D.

A molecule is lignin-valid when it has at least one recognised S/G/H monomer
ring and exactly N - 1 recognised inter-unit linkages for N monomer units,
i.e. the units form one connected lignin chain. Monomer rings come from
``monomers.count_monomer_rings`` and linkages from the same SMARTS used by the
RL scoring component (``comp_lignin_population.LINKAGES``), so conversion,
conditioning and analysis share one definition.
"""

from rdkit import Chem
from reinvent_plugins.components.comp_lignin_population import LINKAGES

from .monomers import count_monomer_rings

def linkage_counts(mol: Chem.Mol) -> dict:
    """Count each recognised linkage motif in an RDKit molecule."""
    counts = {name: len(mol.GetSubstructMatches(pattern, maxMatches=1_000_000))
            for name, pattern in LINKAGES.items()}
    # Every beta-5 match also satisfies the alpha-O-4 pattern; remove the overlap
    # exactly as the scoring component does.
    counts["alpha-O-4"] = max(0, counts["alpha-O-4"] - counts["beta-5"])
    return counts


def lignin_validity(mol: Chem.Mol) -> dict:
    """Monomer and linkage counts and whether they form a valid lignin chain."""
    monomer_count = sum(count_monomer_rings(mol).values())
    linkage_count = sum(linkage_counts(mol).values())
    return {
        "monomer_count": monomer_count,
        "linkage_count": linkage_count,
        "lignin_valid": monomer_count > 0 and linkage_count == monomer_count - 1,
    }


def check_lignin(mol: Chem.Mol) -> dict:
    """Return the validity counts, or raise ValueError for an invalid lignin."""
    result = lignin_validity(mol)
    if not result["lignin_valid"]:
        units, links = result["monomer_count"], result["linkage_count"]
        raise ValueError(
            f"Not a valid lignin: {links} recognised linkages for {units} monomer "
            f"units (expected {units - 1})"
        )
    return result
