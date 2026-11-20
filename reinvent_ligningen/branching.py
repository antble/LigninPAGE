"""Branch points of a lignin molecule, counted on its monomer graph.

A monomer is a branch point when it is bonded to more than two other monomers.

Each classified aromatic ring (see ``monomers.classified_rings``) is one
monomer. Its non-aromatic carbons (the side chain) belong to it: a carbon is
assigned to the ring it reaches first along carbon-only bonds. Two monomers
are linked when a bond joins atoms of the two, or when a single atom that
belongs to neither (an ether oxygen) is bonded to atoms of both.

Counting links between monomers, rather than rings that lie near each other,
matters when one side chain carries two ether links (for example alpha-O-4 and
beta-O-4 on the same unit). Three rings then touch that side chain, but only
the unit that owns it is bonded to the other two; the chain is linear.
"""

from collections import deque


def monomer_links(mol, monomer_rings):
    """Return, for each monomer ring, the set of indices of the monomers it is bonded to."""
    owner = {atom: index for index, ring in enumerate(monomer_rings) for atom in ring}

    # Assign side-chain carbons to the nearest ring along carbon-only paths.
    queue = deque(owner)
    while queue:
        atom_idx = queue.popleft()
        for neighbor in mol.GetAtomWithIdx(atom_idx).GetNeighbors():
            neighbor_idx = neighbor.GetIdx()
            if (
                neighbor_idx in owner
                or neighbor.GetAtomicNum() != 6
                or neighbor.GetIsAromatic()
            ):
                continue
            owner[neighbor_idx] = owner[atom_idx]
            queue.append(neighbor_idx)

    links = [set() for _ in monomer_rings]

    # A bond between atoms of two monomers (5-5, beta-5, beta-beta, beta-1).
    for bond in mol.GetBonds():
        first = owner.get(bond.GetBeginAtomIdx())
        second = owner.get(bond.GetEndAtomIdx())
        if first is not None and second is not None and first != second:
            links[first].add(second)
            links[second].add(first)

    # One bridging atom between two monomers (the ether oxygen of beta-O-4,
    # alpha-O-4, 4-O-5, and of the rings in beta-5 and beta-beta).
    for atom in mol.GetAtoms():
        if atom.GetIdx() in owner:
            continue
        bridged = {
            owner[neighbor.GetIdx()]
            for neighbor in atom.GetNeighbors()
            if neighbor.GetIdx() in owner
        }
        for index in bridged:
            links[index] |= bridged - {index}

    return links


def count_branching_monomers(mol, monomer_rings):
    """Number of monomers bonded to more than two other monomers."""
    return sum(1 for linked in monomer_links(mol, monomer_rings) if len(linked) > 2)
