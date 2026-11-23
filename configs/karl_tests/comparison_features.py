"""Chemical descriptors used for the Figure 5B-D comparison.

The SMARTS patterns and physical-junction definition are the same as in
Figure2/plot_training_vs_generated_distributions.py.
The lignin rule is the Figure 2 tree-consistency check: N detected monomers
must have N-1 detected inter-monomer linkages.
"""

from collections import Counter, deque

from rdkit import Chem
from rdkit.Chem import Descriptors


MONOMERS = ("H", "G", "S")
LINKAGES = ("beta-O-4", "beta-5", "beta-beta", "5-5", "4-O-5", "alpha-O-4", "beta-1")
PATTERNS = {
    "beta-O-4": Chem.MolFromSmarts("c1ccc(CCOc2ccccc2)cc1"),
    "beta-5": Chem.MolFromSmarts("C1Oc2ccccc2C1CO"),
    "beta-beta": Chem.MolFromSmarts("c1ccc(C2OCC3C(c4ccccc4)OCC23)cc1"),
    "5-5": Chem.MolFromSmarts("c1ccc(-c2ccccc2)cc1"),
    "4-O-5": Chem.MolFromSmarts("c1ccc(Oc2ccccc2)cc1"),
    "beta-1": Chem.MolFromSmarts("CC(Cc1ccc(O)cc1)c1ccc(O)cc1"),
    "alpha-O-4": Chem.MolFromSmarts("c1ccc(COc2ccccc2)cc1"),
}


def restore_ligningraph_aromaticity(smiles):
    """Repair single bonds inside rings already marked aromatic in LG exports."""
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is None:
        return None
    mol.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(mol)
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6 or not all(
            mol.GetAtomWithIdx(i).GetIsAromatic()
            and mol.GetAtomWithIdx(i).GetAtomicNum() == 6
            for i in ring
        ):
            continue
        for a, b in zip(ring, ring[1:] + ring[:1]):
            bond = mol.GetBondBetweenAtoms(a, b)
            bond.SetBondType(Chem.BondType.AROMATIC)
            bond.SetIsAromatic(True)
    try:
        Chem.SanitizeMol(mol)
    except ValueError:
        return None
    return mol


def monomer_rings(mol):
    counts = Counter()
    rings = []
    for atom_ring in mol.GetRingInfo().AtomRings():
        if len(atom_ring) != 6:
            continue
        ring = set(atom_ring)
        if not all(
            mol.GetAtomWithIdx(i).GetIsAromatic()
            and mol.GetAtomWithIdx(i).GetAtomicNum() == 6
            for i in ring
        ):
            continue

        methoxy = 0
        other_oxygen = 0
        for i in ring:
            for neighbor in mol.GetAtomWithIdx(i).GetNeighbors():
                if neighbor.GetIdx() in ring or neighbor.GetAtomicNum() != 8:
                    continue
                other = [a for a in neighbor.GetNeighbors() if a.GetIdx() != i]
                if len(other) == 1 and other[0].GetAtomicNum() == 6 and other[0].GetTotalNumHs() == 3:
                    methoxy += 1
                else:
                    other_oxygen += 1
        if other_oxygen < 1:
            continue
        if methoxy == 2:
            counts["S"] += 1
        elif methoxy == 1:
            counts["G"] += 1
        elif methoxy == 0:
            counts["H"] += 1
        else:
            continue
        rings.append(ring)
    return counts, rings


def physical_junctions(mol, rings):
    if not rings:
        return 0
    atom_to_ring = {atom: i for i, ring in enumerate(rings) for atom in ring}
    outside = set(range(mol.GetNumAtoms())) - set(atom_to_ring)
    components = []
    visited = set()
    for start in outside:
        if start in visited:
            continue
        component = set()
        queue = deque([start])
        visited.add(start)
        while queue:
            atom = queue.popleft()
            component.add(atom)
            for neighbor in mol.GetAtomWithIdx(atom).GetNeighbors():
                index = neighbor.GetIdx()
                if index in outside and index not in visited:
                    visited.add(index)
                    queue.append(index)
        components.append(component)

    attached = []
    for component in components:
        attached.append({
            atom_to_ring[neighbor.GetIdx()]
            for atom in component
            for neighbor in mol.GetAtomWithIdx(atom).GetNeighbors()
            if neighbor.GetIdx() in atom_to_ring
        })
    pathways = [set() for _ in rings]
    connector_junctions = 0
    for i, linked_rings in enumerate(attached):
        if len(linked_rings) < 2:
            continue
        connector_junctions += len(linked_rings) >= 3
        for ring in linked_rings:
            pathways[ring].add(("connector", i))

    direct = set()
    for bond in mol.GetBonds():
        a = atom_to_ring.get(bond.GetBeginAtomIdx())
        b = atom_to_ring.get(bond.GetEndAtomIdx())
        if a is not None and b is not None and a != b:
            direct.add(tuple(sorted((a, b))))
    for a, b in direct:
        pathways[a].add(("ring", b))
        pathways[b].add(("ring", a))
    return connector_junctions + sum(len(links) >= 3 for links in pathways)


def monomer_links(mol, rings):
    """For each monomer ring, the monomers it is bonded to.

    Added 2026-11-20 (lignin-baselines/LOG.md §8.16); the same count as
    reinvent_ligningen/branching.py on the reinvent-lignin branch karl/branching-fix.
    Side-chain carbons belong to the ring they reach first along carbon-only bonds; two monomers
    are linked by a bond between their atoms or by one bridging atom that belongs to neither.
    """
    owner = {atom: i for i, ring in enumerate(rings) for atom in ring}
    queue = deque(owner)
    while queue:
        atom = queue.popleft()
        for neighbor in mol.GetAtomWithIdx(atom).GetNeighbors():
            index = neighbor.GetIdx()
            if index in owner or neighbor.GetAtomicNum() != 6 or neighbor.GetIsAromatic():
                continue
            owner[index] = owner[atom]
            queue.append(index)
    links = [set() for _ in rings]
    for bond in mol.GetBonds():
        a, b = owner.get(bond.GetBeginAtomIdx()), owner.get(bond.GetEndAtomIdx())
        if a is not None and b is not None and a != b:
            links[a].add(b)
            links[b].add(a)
    for atom in mol.GetAtoms():
        if atom.GetIdx() in owner:
            continue
        bridged = {owner[n.GetIdx()] for n in atom.GetNeighbors() if n.GetIdx() in owner}
        for i in bridged:
            links[i] |= bridged - {i}
    return links


def branching_units(mol, rings):
    """Monomers bonded to more than two other monomers."""
    return sum(len(linked) > 2 for linked in monomer_links(mol, rings))


def describe(smiles, ligningraph=False):
    if not isinstance(smiles, str) or not smiles:
        return None
    try:
        mol = restore_ligningraph_aromaticity(smiles) if ligningraph else Chem.MolFromSmiles(smiles)
    except (RuntimeError, ValueError):
        return None
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        return None

    counts, rings = monomer_rings(mol)
    linkages = {name: len(mol.GetSubstructMatches(pattern, maxMatches=1_000_000))
                for name, pattern in PATTERNS.items()}
    linkages["alpha-O-4"] = max(linkages["alpha-O-4"] - linkages["beta-5"], 0)
    monomer_count = sum(counts.values())
    linkage_count = sum(linkages.values())
    junctions = physical_junctions(mol, rings)
    return {
        "canonical_smiles": Chem.MolToSmiles(mol),
        "molecular_weight_Da": Descriptors.MolWt(mol),
        "monomer_count": monomer_count,
        "lignin_valid": monomer_count > 0 and linkage_count == monomer_count - 1,
        "branching_index": junctions / len(rings) if rings else float("nan"),
        "branching_index_units": branching_units(mol, rings) / len(rings) if rings else float("nan"),
        **{name: counts[name] for name in MONOMERS},
        **linkages,
    }
