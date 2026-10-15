"""Lignin topology generation adapted from LigninBuilder.

The topology-generation logic in this module is adapted from the original
LigninBuilder implementation by Vermaas et al. Local changes support the
current RDKit/SMILES pipeline. Cite the original LigninBuilder work when
reusing, adapting, or publishing this code:

    Vermaas, J. V., Dellon, L. D., Broadbelt, L. J., Beckham, G. T.,
    and Crowley, M. F. (2019). Automated Transformation of Lignin
    Topologies into Atomic Structures with LigninBuilder.
    ACS Sustainable Chemistry & Engineering, 7(3), 3443-3453.
    https://doi.org/10.1021/acssuschemeng.8b05665

Original project: https://github.com/jvermaas/LigninBuilder
"""

import os

import numpy as np

def generate_topology_from_smiles(self, smiles_str: str):
    """
    Generate lignin topology directly from a provided SMILES string.
    
    This seamlessly plugs a custom SMILES string into the pipeline by writing it 
    to a format the internal parser understands, then generating the psfgen.tcl.

    Parameters
    ----------
    smiles_str : str
        The explicit SMILES string representing the polymer.
    """
    print("--- Step 1 [Custom SMILES]: Generating topology ---")
    
    if not smiles_str:
        raise ValueError("Provided SMILES string is empty.")

    # 1. Save the string to demo.smiles using the existing helper method
    self.save_smiles(smiles_str, filename="demo")

    # 2. Convert that SMILES into the VMD psfgen.tcl script
    try:
        self._generate_psfgen_tcl_from_smiles()
        print("  ✓ psfgen.tcl successfully generated from custom SMILES.")
    except Exception as e:
        raise RuntimeError(f"Failed to generate topology from SMILES. Ensure RDKit is installed. Error: {e}")
    

def _generate_psfgen_tcl_from_smiles(self):
    """Internal port of writepsfgen.py — parses demo.smiles and writes psfgen.tcl."""
    from rdkit import Chem

    def load_smiles_queries(path):
        # RDKit's supplier iteration works here; list(supplier) is empty in
        # some versions even when the file has valid records.
        queries = [query for query in Chem.SmilesMolSupplier(path)]
        invalid = [i + 1 for i, query in enumerate(queries) if query is None]
        if invalid:
            raise ValueError(
                f"Invalid SMILES query record(s) in {path}: {invalid}"
            )
        return queries

    def markC4(mol, name, match):
        if name in ["CAT", "PHP"]:       atom = mol.GetAtomWithIdx(match[1])
        elif name in ["GUAI"]:            atom = mol.GetAtomWithIdx(match[3])
        elif name in ["SYR", "TRCN"]:    atom = mol.GetAtomWithIdx(match[9])
        elif name in ["PHPS", "GUAS", "SYRS"]: atom = mol.GetAtomWithIdx(match[4])
        else: return
        if atom.HasProp("residue"):
            atom.SetProp("name", "C4")

    def markC1(mol, name, match):
        if name in ["PHP", "SYR", "TRCN"]: atom = mol.GetAtomWithIdx(match[4])
        elif name in ["CAT"]:              atom = mol.GetAtomWithIdx(match[5])
        elif name in ["GUAI", "GUAS"]:    atom = mol.GetAtomWithIdx(match[7])
        elif name in ["PHPS"]:            atom = mol.GetAtomWithIdx(match[1])
        elif name in ["SYRS"]:            atom = mol.GetAtomWithIdx(match[9])
        else: return
        if atom.HasProp("residue"):
            atom.SetProp("name", "C1")

    def clearC1(mol, residue, idxs):
        for idx in idxs:
            atom = mol.GetAtomWithIdx(idx)
            if (atom.HasProp("name") and atom.HasProp("residue") and
                    atom.GetProp("name") == "C1" and
                    int(atom.GetProp("residue")) == residue):
                atom.ClearProp("name")

    smiles_dir = os.path.join(self.assets_dir, "monomerdimersmiles")
    monomers = load_smiles_queries(os.path.join(smiles_dir, "monomers.smiles"))
    dimers   = load_smiles_queries(os.path.join(smiles_dir, "dimers.smiles"))
    endcaps  = load_smiles_queries(os.path.join(smiles_dir, "endcaps.smiles"))
    testmols = [x for x in Chem.SmilesMolSupplier(os.path.join(self.work_dir, "demo.smiles"))]

    toppar = os.path.join(self.assets_dir, "toppar")
    tcl_out = os.path.join(self.work_dir, "psfgen.tcl")

    with open(tcl_out, "w") as fout:
        fout.write(
            f"package require psfgen\n"
            f"topology {toppar}/top_all36_cgenff.rtf\n"
            f"topology {toppar}/top_lignin.top\n"
            f"topology {toppar}/top_spirodienone.top\n"
        )

        for molnum, mol in enumerate(testmols):
            if mol is None:
                continue
            segname = "L%d" % molnum if len(testmols) > 1 else "L"

            for tup in mol.GetSubstructMatches(monomers[0], maxMatches=100000):
                for idx in tup:
                    mol.GetAtomWithIdx(idx).SetUnsignedProp("ringAtom", 1)
            for tup in mol.GetSubstructMatches(monomers[1], maxMatches=1000):
                for idx in tup[1:]:
                    mol.GetAtomWithIdx(idx).SetUnsignedProp("ringAtom", 1)

            residue = 1
            for monomer in monomers[:0:-1]:
                matches = mol.GetSubstructMatches(monomer)
                if monomer.GetProp("_Name") == "TRCN":
                    syrmatch = mol.GetSubstructMatches(monomers[-2])
                    for idx in np.setdiff1d(np.asarray(matches), np.asarray(syrmatch)):
                        atom = mol.GetAtomWithIdx(int(idx))
                        if atom.HasProp("ringAtom"):
                            atom.ClearProp("ringAtom")

                for match in matches:
                    count = sum(
                        1 for idx in match
                        if mol.GetAtomWithIdx(idx).HasProp("ringAtom")
                    )
                    if count != 6:
                        continue
                    _mname = monomer.GetProp("_Name")
                    if _mname == "GUAI":
                        if mol.GetAtomWithIdx(match[0]).GetTotalNumHs() < 3:
                            continue
                    elif _mname == "CAT":
                        if (mol.GetAtomWithIdx(match[0]).GetTotalNumHs() == 0 or
                                mol.GetAtomWithIdx(match[3]).GetTotalNumHs() == 0):
                            continue
                    newresidue = False
                    for idx in match:
                        atom = mol.GetAtomWithIdx(idx)
                        if atom.HasProp("ringAtom") and not atom.HasProp("restype"):
                            newresidue = True
                            atom.SetUnsignedProp("residue", residue)
                            atom.SetProp("restype", monomer.GetProp("_Name"))
                            atom.SetProp("molAtomMapNumber", str(residue))
                    if newresidue:
                        markC4(mol, monomer.GetProp("_Name"), match)
                        markC1(mol, monomer.GetProp("_Name"), match)
                        residue += 1

            fout.write("resetpsf\nsegment %s {\n" % segname)
            rlist, nlist = [], []
            for atom in mol.GetAtoms():
                if atom.HasProp("ringAtom"):
                    rlist.append(atom.GetProp("residue"))
                    nlist.append(atom.GetProp("restype"))
            nlist = np.array(nlist)
            for i, ml in enumerate(nlist[np.argsort(np.array(rlist, dtype=int))][::6]):
                fout.write("residue %d %s\n" % (i + 1, ml))
            fout.write("}\n")

            # Dimer patches (identical logic to original writepsfgen.py)
            fo5_r2_set = set()  # residues already used as r2 in a 4O5 patch
            for dimer in dimers:
                for match in mol.GetSubstructMatches(dimer):
                    dname = dimer.GetProp("_Name")
                    if dname in ["BB", "55"]:
                        resset = list({
                            mol.GetAtomWithIdx(idx).GetProp("residue")
                            for idx in match
                            if mol.GetAtomWithIdx(idx).HasProp("residue")
                        })
                        fout.write("patch %s %s:%s %s:%s\n" % (dname, segname, resset[0], segname, resset[1]))
                        if dname == "BB":
                            clearC1(mol, int(resset[0]), match)
                            clearC1(mol, int(resset[1]), match)
                    elif dname == "B5":
                        r2 = mol.GetAtomWithIdx(match[5])
                        r1 = mol.GetAtomWithIdx(match[10])
                        clearC1(mol, int(r1.GetProp("residue")), match)
                        mol.GetAtomWithIdx(match[3]).SetUnsignedProp("B5", 1)
                        fout.write("patch B5%s %s:%s %s:%s\n" % (r2.GetProp("restype")[0], segname, r1.GetProp("residue"), segname, r2.GetProp("residue")))
                    elif dname == "4O5":
                        ra, rb = mol.GetAtomWithIdx(match[5]), mol.GetAtomWithIdx(match[7])
                        is_a = ra.HasProp("name") and ra.GetProp("name") == "C4"
                        is_b = rb.HasProp("name") and rb.GetProp("name") == "C4"
                        if is_b and not is_a and ra.HasProp("residue") and ra.GetProp("residue") in fo5_r2_set:
                            r1, r2 = ra, rb  # left ring is the C4-donor, not the C5-acceptor
                        elif is_a:
                            r1, r2 = ra, rb
                        elif is_b:
                            r2, r1 = ra, rb
                        else:
                            continue
                        if r2.HasProp("residue"):
                            fo5_r2_set.add(r2.GetProp("residue"))
                        fout.write("patch 4O5 %s:%s %s:%s\n" % (segname, r1.GetProp("residue"), segname, r2.GetProp("residue")))
                    elif dname in ["AO4", "AOA", "GOA"]:
                        r2 = mol.GetAtomWithIdx(match[6])
                        r1 = mol.GetAtomWithIdx(match[10])
                        if not (r1.HasProp("residue") and r2.HasProp("residue")):
                            continue
                        if r1.GetProp("residue") == r2.GetProp("residue"):
                            continue
                        if dname == "AO4" and mol.GetAtomWithIdx(match[1]).HasProp("B5"):
                            continue
                        if dname == "GOA":
                            fout.write("patch DBAC %s:%s\n" % (segname, r1.GetProp("residue")))
                        clearC1(mol, int(r1.GetProp("residue")), match)
                        if dname != "AO4":
                            clearC1(mol, int(r2.GetProp("residue")), match)
                        fout.write("patch %s %s:%s %s:%s\n" % (dname, segname, r1.GetProp("residue"), segname, r2.GetProp("residue")))
                    elif dname in ["BO4", "B1"]:
                        r1 = mol.GetAtomWithIdx(match[6])
                        r2 = mol.GetAtomWithIdx(match[10])
                        if dname == "BO4":
                            Cb = mol.GetAtomWithIdx(match[0])
                            if any(mol.GetAtomWithIdx(nb.GetIdx()).HasProp("ringAtom")
                                   for nb in Cb.GetNeighbors()):
                                continue
                        # END CHANGED
                        clearC1(mol, int(r1.GetProp("residue")), match)
                        if dname == "B1":
                            clearC1(mol, int(r2.GetProp("residue")), match)
                        fout.write("patch %s %s:%s %s:%s\n" % (dname, segname, r1.GetProp("residue"), segname, r2.GetProp("residue")))
                    elif dname == "BDO":
                        r1 = mol.GetAtomWithIdx(match[6])
                        r2 = mol.GetAtomWithIdx(match[12])
                        clearC1(mol, int(r1.GetProp("residue")), match)
                        fout.write("patch %s %s:%s %s:%s\n" % (dname, segname, r1.GetProp("residue"), segname, r2.GetProp("residue")))
                    elif dname in ["AOG", "GOG"]:
                        r1 = mol.GetAtomWithIdx(match[12])
                        r2 = mol.GetAtomWithIdx(match[6])
                        if dname == "GOG":
                            fout.write("patch DBAC %s:%s\n" % (segname, r1.GetProp("residue")))
                        clearC1(mol, int(r1.GetProp("residue")), match)
                        clearC1(mol, int(r2.GetProp("residue")), match)
                        fout.write("patch %s %s:%s %s:%s\n" % (dname, segname, r1.GetProp("residue"), segname, r2.GetProp("residue")))
                    elif dname == "SPIR":
                        r1 = mol.GetAtomWithIdx(match[12])
                        r2 = mol.GetAtomWithIdx(match[2])
                        r3 = mol.GetAtomWithIdx(match[18])
                        clearC1(mol, int(r1.GetProp("residue")), match)
                        clearC1(mol, int(r3.GetProp("residue")), match)
                        fout.write("patch BO4 %s:%s %s:%s\n" % (segname, r1.GetProp("residue"), segname, r2.GetProp("residue")))
                        fout.write("patch SPIR %s:%s %s:%s\n" % (segname, r1.GetProp("residue"), segname, r3.GetProp("residue")))

            for i, endcap in enumerate(endcaps[::-1]):
                c1index = 5 - (i // 2)
                for match in mol.GetSubstructMatches(endcap):
                    c1atom = mol.GetAtomWithIdx(match[c1index])
                    if c1atom.HasProp("name") and c1atom.GetProp("name") == "C1":
                        fout.write("patch %s %s:%s\n" % (endcap.GetProp("_Name"), segname, c1atom.GetProp("residue")))
                        c1atom.ClearProp("name")

            fout.write("writepsf %s.psf\n" % segname)


def _sidechain_smiles(mol, c1_atom_idx: int) -> str:
    """Return the SMILES fragment of the sidechain hanging off a C1 ring atom."""
    from rdkit import Chem
    ring_idxs = {idx for ring in mol.GetRingInfo().AtomRings() for idx in ring}
    c1_atom = mol.GetAtomWithIdx(c1_atom_idx)

    # Walk outward from C1, collecting all non-ring sidechain atoms via BFS
    visited = {c1_atom_idx}
    queue = [nb.GetIdx() for nb in c1_atom.GetNeighbors() if nb.GetIdx() not in ring_idxs]
    sidechain = []
    while queue:
        curr = queue.pop(0)
        if curr in visited:
            continue
        visited.add(curr)
        sidechain.append(curr)
        for nb in mol.GetAtomWithIdx(curr).GetNeighbors():
            if nb.GetIdx() not in visited:
                queue.append(nb.GetIdx())

    if not sidechain:
        return ""
    return Chem.MolFragmentToSmiles(mol, sidechain)


def diagnose_missing_endcaps(self, smiles_str: str) -> list:
    """Parse a SMILES string and return terminals with no matching endcap.

    The returned dictionaries contain ``residue`` (a 1-based residue index),
    ``restype`` (for example ``GUAI`` or ``SYR``), and ``sidechain`` (the
    unmatched C1-sidechain SMILES fragment).

    Returns
    -------
    list of dict
        Unmatched terminal records. An empty list means all terminals are
        covered or parsing failed.
    """
    from rdkit import Chem

    if not smiles_str:
        return []

    def load_queries(path):
        return [q for q in Chem.SmilesMolSupplier(path) if q is not None]

    smiles_dir = os.path.join(self.assets_dir, "monomerdimersmiles")
    monomers = load_queries(os.path.join(smiles_dir, "monomers.smiles"))
    dimers   = load_queries(os.path.join(smiles_dir, "dimers.smiles"))
    endcaps  = load_queries(os.path.join(smiles_dir, "endcaps.smiles"))

    mol = Chem.MolFromSmiles(smiles_str)
    if mol is None:
        return []

    # ── mark ring atoms ──────────────────────────────────────────────────────
    for tup in mol.GetSubstructMatches(monomers[0], maxMatches=100000):
        for idx in tup:
            mol.GetAtomWithIdx(idx).SetUnsignedProp("ringAtom", 1)
    for tup in mol.GetSubstructMatches(monomers[1], maxMatches=1000):
        for idx in tup[1:]:
            mol.GetAtomWithIdx(idx).SetUnsignedProp("ringAtom", 1)

    # ── assign residues ───────────────────────────────────────────────────────
    residue = 1
    for monomer in monomers[:0:-1]:
        matches = mol.GetSubstructMatches(monomer)
        if monomer.GetProp("_Name") == "TRCN":
            syrmatch = mol.GetSubstructMatches(monomers[-2])
            for idx in np.setdiff1d(np.asarray(matches), np.asarray(syrmatch)):
                atom = mol.GetAtomWithIdx(int(idx))
                if atom.HasProp("ringAtom"):
                    atom.ClearProp("ringAtom")
        for match in matches:
            if sum(1 for idx in match if mol.GetAtomWithIdx(idx).HasProp("ringAtom")) != 6:
                continue
            new = False
            for idx in match:
                atom = mol.GetAtomWithIdx(idx)
                if atom.HasProp("ringAtom") and not atom.HasProp("restype"):
                    new = True
                    atom.SetUnsignedProp("residue", residue)
                    atom.SetProp("restype", monomer.GetProp("_Name"))
            if new:
                # markC4
                name = monomer.GetProp("_Name")
                if name in ["CAT", "PHP"]:       c4 = mol.GetAtomWithIdx(match[1])
                elif name in ["GUAI"]:            c4 = mol.GetAtomWithIdx(match[3])
                elif name in ["SYR", "TRCN"]:    c4 = mol.GetAtomWithIdx(match[9])
                elif name in ["PHPS", "GUAS", "SYRS"]: c4 = mol.GetAtomWithIdx(match[4])
                else:                             c4 = None
                if c4 and c4.HasProp("residue"):
                    c4.SetProp("name", "C4")
                # markC1
                if name in ["PHP", "SYR", "TRCN"]:   c1 = mol.GetAtomWithIdx(match[4])
                elif name in ["CAT"]:                  c1 = mol.GetAtomWithIdx(match[5])
                elif name in ["GUAI", "GUAS"]:         c1 = mol.GetAtomWithIdx(match[7])
                elif name in ["PHPS"]:                 c1 = mol.GetAtomWithIdx(match[1])
                elif name in ["SYRS"]:                 c1 = mol.GetAtomWithIdx(match[9])
                else:                                  c1 = None
                if c1 and c1.HasProp("residue"):
                    c1.SetProp("name", "C1")
                residue += 1

    # ── clear C1 for inter-residue dimer links (mirrors _generate_psfgen_tcl) ─
    def clearC1(residue_num, idxs):
        for idx in idxs:
            atom = mol.GetAtomWithIdx(idx)
            if (atom.HasProp("name") and atom.HasProp("residue") and
                    atom.GetProp("name") == "C1" and
                    int(atom.GetProp("residue")) == residue_num):
                atom.ClearProp("name")

    for dimer in dimers:
        for match in mol.GetSubstructMatches(dimer):
            dname = dimer.GetProp("_Name")
            if dname in ["BB", "55"]:
                pass  # no clearC1 needed for BB/55
            elif dname == "B5":
                r1 = mol.GetAtomWithIdx(match[10])
                clearC1(int(r1.GetProp("residue")), match)
            elif dname in ["AO4", "AOA", "GOA"]:
                r1 = mol.GetAtomWithIdx(match[10])
                clearC1(int(r1.GetProp("residue")), match)
                if dname != "AO4":
                    r2 = mol.GetAtomWithIdx(match[6])
                    clearC1(int(r2.GetProp("residue")), match)
            elif dname in ["BO4", "B1"]:
                r1 = mol.GetAtomWithIdx(match[6])
                clearC1(int(r1.GetProp("residue")), match)
                if dname == "B1":
                    r2 = mol.GetAtomWithIdx(match[10])
                    clearC1(int(r2.GetProp("residue")), match)
            elif dname == "BDO":
                r1 = mol.GetAtomWithIdx(match[6])
                clearC1(int(r1.GetProp("residue")), match)
            elif dname in ["AOG", "GOG"]:
                r1 = mol.GetAtomWithIdx(match[12])
                r2 = mol.GetAtomWithIdx(match[6])
                clearC1(int(r1.GetProp("residue")), match)
                clearC1(int(r2.GetProp("residue")), match)
            elif dname == "SPIR":
                r1 = mol.GetAtomWithIdx(match[12])
                r3 = mol.GetAtomWithIdx(match[18])
                clearC1(int(r1.GetProp("residue")), match)
                clearC1(int(r3.GetProp("residue")), match)

    # ── apply endcap patches, same as in _generate_psfgen_tcl ────────────────
    for i, endcap in enumerate(endcaps[::-1]):
        c1index = 5 - (i // 2)
        for match in mol.GetSubstructMatches(endcap):
            c1atom = mol.GetAtomWithIdx(match[c1index])
            if c1atom.HasProp("name") and c1atom.GetProp("name") == "C1":
                c1atom.ClearProp("name")   # matched — clear it

    # ── collect residues whose C1 is still set (= missing endcap) ────────────
    missing = []
    for atom in mol.GetAtoms():
        if atom.HasProp("name") and atom.GetProp("name") == "C1":
            missing.append({
                "residue":  int(atom.GetProp("residue")),
                "restype":  atom.GetProp("restype"),
                "sidechain": _sidechain_smiles(mol, atom.GetIdx()),
            })

    return sorted(missing, key=lambda d: d["residue"])
