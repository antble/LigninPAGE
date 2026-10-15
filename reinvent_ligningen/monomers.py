"""Operational S/G/H ring classification shared by scoring and 3D reporting."""

def classified_rings(mol):
    """Yield (unit type, atom indices); this is a heuristic, not lignin validation.

    Both explicit and implicit hydrogens contribute to the methoxy count.
    Ring atom indices always refer to the input molecule.
    """
    for atom_ring in mol.GetRingInfo().AtomRings():
        if len(atom_ring) != 6:
            continue
        ring = set(atom_ring)
        if not all(
            mol.GetAtomWithIdx(i).GetIsAromatic()
            and mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in ring
        ):
            continue
        methoxy = oxygen = 0
        for i in ring:
            for neighbor in mol.GetAtomWithIdx(i).GetNeighbors():
                if neighbor.GetIdx() in ring or neighbor.GetAtomicNum() != 8:
                    continue
                others = [a for a in neighbor.GetNeighbors()
                          if a.GetIdx() != i and a.GetAtomicNum() != 1]
                if (len(others) == 1 and others[0].GetAtomicNum() == 6
                        and others[0].GetTotalNumHs(includeNeighbors=True) == 3):
                    methoxy += 1
                else:
                    oxygen += 1
        if oxygen and methoxy in (0, 1, 2):
            yield ("H", "G", "S")[methoxy], ring


def count_monomer_rings(mol):
    """Count aromatic S-, G-, and H-like rings, including explicit-H molecules."""
    counts = {"S": 0, "G": 0, "H": 0}
    for kind, _ in classified_rings(mol):
        counts[kind] += 1
    return counts
