"""Build monomer connections from a lignin molecule."""

from collections import defaultdict

from rdkit import Chem

_SIDECHAIN = Chem.MolFromSmarts("[c]-[C]~[C]-[CH2]-[O]")


def _has_phenolic_oxygen(mol: Chem.Mol, atom_index: int) -> bool:
    for oxygen in mol.GetAtomWithIdx(atom_index).GetNeighbors():
        if oxygen.GetAtomicNum() != 8:
            continue
        if not any(
            neighbor.GetIdx() != atom_index
            and neighbor.GetAtomicNum() == 6
            and neighbor.GetTotalNumHs(includeNeighbors=True) == 3
            for neighbor in oxygen.GetNeighbors()
        ):
            return True
    return False


def monomer_neighbors(
    mol: Chem.Mol, aromatic_rings: list[set[int]],
) -> list[set[int]]:
    """Return the directly connected monomers for each monomer.

    Assign ring and sidechain atoms to aromatic units. A carbon bond or ether
    oxygen connects two units. Multiple bonds between a pair count once.
    """
    owners = {
        atom_index: ring_index
        for ring_index, ring in enumerate(aromatic_rings)
        for atom_index in ring
    }
    sidechain_sites = {}
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6 or ring[0] not in owners:
            continue
        ring_index = owners[ring[0]]
        if set(ring) == aromatic_rings[ring_index]:
            # Sidechains are always on the opposite side of the phenolic oxygen
            # +3 carbon position to locate the sidechain site
            sidechain_sites.update(
                (atom_index, ring_index) for position, atom_index in enumerate(ring)
                if _has_phenolic_oxygen(mol, ring[(position + 3) % 6])
            )

    sidechain_claims = defaultdict(set)
    # Tuples of the indices of the molecule’s atoms that match a substructure query
    for anchor, *sidechain, _ in mol.GetSubstructMatches(_SIDECHAIN, uniquify=False, maxMatches=0):
        if anchor in sidechain_sites:
            for atom_index in sidechain:
                sidechain_claims[atom_index].add(sidechain_sites[anchor])
    owners.update(
        (atom_index, next(iter(claims)))
        for atom_index, claims in sidechain_claims.items() 
        if len(claims) == 1
    )

    neighbors = [set() for _ in aromatic_rings]

    
    def connect(first: int, second: int) -> None:
        if first != second:
            neighbors[first].add(second)
            neighbors[second].add(first)
    # two ways 2 monomer units become connected
    for atom_index, owner in owners.items():
        for atom in mol.GetAtomWithIdx(atom_index).GetNeighbors():
            bonded_owner = owners.get(atom.GetIdx())
            # 1. direct C-C bond
            # beta-1, 5-5, beta-beta
            if bonded_owner is not None:
                connect(owner, bonded_owner)
            # 2. through one oxygen with 2 bonds 
            # beta-O-4, alpha-O-4, 4-O-5, beta-5 (O ring)
            elif atom.GetAtomicNum() == 8 and atom.GetDegree() == 2:
                for other in atom.GetNeighbors():
                    other_owner = owners.get(other.GetIdx())
                    if other_owner is not None:
                        connect(owner, other_owner)
    return neighbors
