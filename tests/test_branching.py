"""Branch-point counting on hand-built lignin molecules.

Run with pytest, or directly:  python tests/test_branching.py
Needs RDKit only; the two modules are loaded by path so that no model code is imported.
"""

import importlib.util
from pathlib import Path

from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "reinvent_ligningen" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


classified_rings = _load("monomers").classified_rings
branching = _load("branching")

# name: (SMILES, monomers, branch points, monomers bonded to 1 / 2 / 3 others)
CASES = {
    "monomer (coniferyl alcohol)": ("COc1cc(C=CCO)ccc1O", 1, 0, (0, 0, 0)),
    "linear beta-O-4 trimer": (
        "COc1cc(C(O)C(CO)Oc2ccc(C(O)C(CO)Oc3ccc(C=CCO)cc3OC)cc2OC)ccc1O", 3, 0, (2, 1, 0)),
    "beta-5 dimer (phenylcoumaran)": (
        "COc1cc(C2Oc3c(OC)cc(C=CCO)cc3C2CO)ccc1O", 2, 0, (2, 0, 0)),
    "beta-beta dimer (resinol)": (
        "COc1cc(C2OCC3C(c4ccc(O)c(OC)c4)OCC23)ccc1O", 2, 0, (2, 0, 0)),
    # One side chain carries an alpha-O-4 and a beta-O-4 ether, but the unit that owns it has a
    # free phenol: the chain is linear (unit 2 - unit 1 - unit 3 - unit 4).
    "linear tetramer, two ethers on one side chain": (
        "COc1cc(C(CCO)Oc2ccc(C=CCO)cc2)cc(OC)c1OC(c1ccc(O)cc1)C(CO)Oc1ccc(C=CCO)cc1",
        4, 0, (2, 2, 0)),
    # The same, with the phenol of that unit etherified by a fifth unit: one true branch point.
    "pentamer, one branch point at the two-ether unit": (
        "COc1cc(C(CCO)Oc2ccc(C=CCO)cc2)cc(OC)c1OC(c1ccc(OC(CO)Cc5ccc(O)cc5)cc1)C(CO)Oc1ccc(C=CCO)cc1",
        5, 1, (3, 1, 1)),
    # A ring with a 5-5 bond, a 4-O-5 ether and a beta-O-4 side chain: three neighbours.
    "tetramer, branch point at a 5-5 / 4-O-5 ring": (
        "Oc1c(-c2cc(C=CCO)ccc2O)cc(C(O)C(CO)Oc2ccc(C=CCO)cc2)cc1Oc1ccc(C=CCO)cc1",
        4, 1, (3, 0, 1)),
}


def check(name):
    smiles, monomers, branch_points, degrees = CASES[name]
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, name
    rings = [ring for _, ring in classified_rings(mol)]
    assert len(rings) == monomers, (name, len(rings))
    links = branching.monomer_links(mol, rings)
    assert all(index not in linked for index, linked in enumerate(links)), name
    assert all(index in links[other] for index, linked in enumerate(links) for other in linked), name
    found = tuple(sum(len(linked) == k for linked in links) for k in (1, 2, 3))
    assert found == degrees, (name, found)
    assert branching.count_branching_monomers(mol, rings) == branch_points, name
    # a lignin molecule is a tree of monomers: one link fewer than monomers
    assert sum(len(linked) for linked in links) // 2 == monomers - 1, name


def test_branching():
    for name in CASES:
        check(name)


def test_atom_order_does_not_matter():
    """Renumbering the atoms must not change the count."""
    import random
    rng = random.Random(0)
    for name, (smiles, _, branch_points, _) in CASES.items():
        mol = Chem.MolFromSmiles(smiles)
        for _ in range(20):
            order = list(range(mol.GetNumAtoms()))
            rng.shuffle(order)
            shuffled = Chem.RenumberAtoms(mol, order)
            rings = [ring for _, ring in classified_rings(shuffled)]
            assert branching.count_branching_monomers(shuffled, rings) == branch_points, name


if __name__ == "__main__":
    test_branching()
    test_atom_order_does_not_matter()
    for name, (_, monomers, branch_points, _) in CASES.items():
        print(f"ok  {name}: {monomers} monomers, {branch_points} branch point(s)")
    print("ALL CHECKS PASSED")
