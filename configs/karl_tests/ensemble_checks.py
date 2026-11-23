"""Checks on a generated lignin ensemble that go beyond the pooled targets.

Copy of lignin-baselines/ensemble_checks.py from the experiments repository; here it reads only
the sets given with --add.

For each ensemble (a list of SMILES) the script reports, next to the usual pooled numbers:

  size        Mn, Mw, dispersity, share of chains per length class, the number of separate peaks
              in the chain-length histogram, and how badly one smooth Schulz-Zimm curve with the
              ensemble's own mean and dispersity fits it
  by length   H/G/S and linkage shares of short (1-3 units), middle (4-8) and long (9+) chains
  held out    quantities no reward uses: phenolic and aliphatic hydroxyl and methoxyl content
              (mmol/g), free phenolic units per chain, and the monomer yield after cutting every
              alkyl-aryl ether in silico (what thioacidolysis releases), with the S/G of the
              released monomers
  rules       chains with more than one resinol, syringyl rings with a fifth substituent

No torch. Usage:
  python -I ensemble_checks.py [--add name=file.csv:smiles_column[:arm]] [--out DIR]
"""

import argparse
import csv
import glob
import sys
from collections import Counter, deque
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from scipy.signal import find_peaks
from scipy.stats import gamma

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
BENCH = HERE  # comparison_features.py sits next to this file
sys.path.insert(0, str(BENCH))
import comparison_features as cf  # noqa: E402

TARGET = {"H": 0.04, "G": 0.46, "S": 0.50, "beta-O-4": 0.68, "beta-5": 0.15, "beta-beta": 0.17,
          "Mn": 1240.0, "Mw": 2310.0}
PHENOLIC_OH = Chem.MolFromSmarts("[OX2H1]-c")
ALIPHATIC_OH = Chem.MolFromSmarts("[OX2H1]-[CX4]")
METHOXYL = Chem.MolFromSmarts("[CH3]-O-c")
CLASSES = (("1-3", 1, 3), ("4-5", 4, 5), ("6-8", 6, 8), ("9-13", 9, 13), ("14+", 14, 10 ** 6))
BANDS = (("short (1-3)", 1, 3), ("middle (4-8)", 4, 8), ("long (9+)", 9, 10 ** 6))


def connections(mol, rings):
    """{(a, b): set of kinds} for every pair of bonded monomers.

    Kinds: "C-C" (a bond between atoms of the two monomers), "alkyl-aryl ether", "diaryl ether",
    "dialkyl ether" (one oxygen bridging the two). Side-chain carbons belong to the ring they
    reach first along carbon-only bonds, as in comparison_features.monomer_links.
    """
    owner = {atom: i for i, ring in enumerate(rings) for atom in ring}
    queue = deque(owner)
    while queue:
        atom = queue.popleft()
        for nb in mol.GetAtomWithIdx(atom).GetNeighbors():
            j = nb.GetIdx()
            if j in owner or nb.GetAtomicNum() != 6 or nb.GetIsAromatic():
                continue
            owner[j] = owner[atom]
            queue.append(j)
    pairs = {}
    for bond in mol.GetBonds():
        a, b = owner.get(bond.GetBeginAtomIdx()), owner.get(bond.GetEndAtomIdx())
        if a is not None and b is not None and a != b:
            pairs.setdefault((min(a, b), max(a, b)), set()).add("C-C")
    for atom in mol.GetAtoms():
        if atom.GetIdx() in owner:
            continue
        nbs = [n for n in atom.GetNeighbors() if n.GetIdx() in owner]
        for i in range(len(nbs)):
            for j in range(i + 1, len(nbs)):
                a, b = owner[nbs[i].GetIdx()], owner[nbs[j].GetIdx()]
                if a == b:
                    continue
                aromatic = nbs[i].GetIsAromatic() + nbs[j].GetIsAromatic()
                kind = ("dialkyl ether", "alkyl-aryl ether", "diaryl ether")[aromatic]
                pairs.setdefault((min(a, b), max(a, b)), set()).add(kind)
    return pairs


def ring_type(mol, ring):
    methoxy = 0
    for i in ring:
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            if nb.GetIdx() in ring or nb.GetAtomicNum() != 8:
                continue
            other = [a for a in nb.GetNeighbors() if a.GetIdx() != i]
            methoxy += len(other) == 1 and other[0].GetAtomicNum() == 6 and other[0].GetTotalNumHs() == 3
    return {0: "H", 1: "G", 2: "S"}.get(methoxy, "?")


def record(smiles, ligningraph=False):
    d = cf.describe(smiles, ligningraph=ligningraph)
    if not d or not d["lignin_valid"]:
        return None
    mol = cf.restore_ligningraph_aromaticity(smiles) if ligningraph else Chem.MolFromSmiles(smiles)
    _, rings = cf.monomer_rings(mol)
    types = [ring_type(mol, r) for r in rings]
    pairs = connections(mol, rings)
    condensed = set()  # monomers held by anything other than one alkyl-aryl ether
    for (a, b), kinds in pairs.items():
        if kinds != {"alkyl-aryl ether"}:
            condensed |= {a, b}
    released = Counter(types[i] for i in range(len(rings)) if i not in condensed)
    phenolic_atoms = {m[1] for m in mol.GetSubstructMatches(PHENOLIC_OH)}
    oversubstituted = 0
    for ring, kind in zip(rings, types):
        if kind == "S":
            substituents = sum(any(n.GetIdx() not in ring and n.GetAtomicNum() > 1
                                   for n in mol.GetAtomWithIdx(i).GetNeighbors()) for i in ring)
            oversubstituted += substituents > 4
    d.update(units=d["monomer_count"], mass=d["molecular_weight_Da"],
             phenolic_oh=len(phenolic_atoms), aliphatic_oh=len(mol.GetSubstructMatches(ALIPHATIC_OH)),
             methoxyl=len(mol.GetSubstructMatches(METHOXYL)),
             free_phenolic_units=sum(any(a in ring for a in phenolic_atoms) for ring in rings),
             released=sum(released.values()), released_S=released["S"], released_G=released["G"],
             released_H=released["H"], oversubstituted_S=oversubstituted)
    return d


def size_shape(units):
    """Two numbers on the shape of the chain-length distribution (number of chains per length).

    peaks: separate maxima of the length histogram after a three-bin moving average, counting only
    maxima that rise at least one percentage point above the valleys on both sides.
    misfit: total-variation distance (0 = identical, 1 = disjoint) between the histogram and a
    Schulz-Zimm (gamma) distribution with the ensemble's OWN mean and dispersity of length,
    discretised to whole units. It asks whether one smooth two-parameter curve describes the
    ensemble; it is not a comparison with a measurement.
    """
    top = int(units.max()) + 3
    hist = np.bincount(units.astype(int), minlength=top + 1)[1:top + 1] / len(units)
    smooth = np.convolve(hist, np.ones(3) / 3, mode="same")
    peaks = len(find_peaks(np.concatenate([[0.0], smooth, [0.0]]), prominence=0.01)[0])
    mean, second = units.mean(), (units ** 2).mean()
    k = mean ** 2 / max(second - mean ** 2, 1e-9)
    dist = gamma(a=k, scale=mean / k)
    edges = np.arange(top + 1) + 0.5
    ref = np.diff(dist.cdf(edges))
    ref[0] += dist.cdf(0.5)
    ref[-1] += 1 - dist.cdf(edges[-1])
    return peaks, float(0.5 * np.abs(hist - ref).sum())


def summarise(name, smiles, ligningraph=False):
    recs = [r for r in (record(s, ligningraph) for s in smiles) if r]
    arr = lambda key: np.array([r[key] for r in recs], float)  # noqa: E731
    units, mass = arr("units"), arr("mass")
    mono = np.array([[r[m] for m in cf.MONOMERS] for r in recs], float)
    link = np.array([[r[k] for k in cf.LINKAGES] for r in recs], float)
    row = {"ensemble": name, "sampled": len(smiles), "lignin_valid": len(recs),
           "distinct_pct": 100 * len({r["canonical_smiles"] for r in recs}) / len(recs),
           "Mn": mass.mean(), "Mw": (mass ** 2).sum() / mass.sum()}
    row["dispersity"] = row["Mw"] / row["Mn"]
    row["longest_units"] = int(units.max())
    for label, lo, hi in CLASSES:
        row[f"units_{label}_pct"] = 100 * np.mean((units >= lo) & (units <= hi))
    row["size_peaks"], row["size_misfit_to_one_smooth_curve"] = size_shape(units)
    pm, pl = mono.sum(0) / mono.sum(), link.sum(0) / link.sum()
    for k, v in zip(cf.MONOMERS, pm):
        row[k] = v
    for k, v in zip(cf.LINKAGES[:3], pl[:3]):
        row[k] = v
    for label, lo, hi in BANDS:
        sel = (units >= lo) & (units <= hi)
        tag = label.split()[0]
        row[f"{tag}_pct"] = 100 * sel.mean()
        if sel.sum() >= 20:
            m, l = mono[sel].sum(0) / mono[sel].sum(), link[sel].sum(0) / max(link[sel].sum(), 1)
            row.update({f"{tag}_H": m[0], f"{tag}_G": m[1], f"{tag}_S": m[2], f"{tag}_beta-O-4": l[0],
                        f"{tag}_beta-5": l[1], f"{tag}_beta-beta": l[2]})
    grams = mass.sum() / 1000  # mmol per g = count / (Da / 1000)
    row["phenolic_OH_mmol_g"] = arr("phenolic_oh").sum() / grams
    row["aliphatic_OH_mmol_g"] = arr("aliphatic_oh").sum() / grams
    row["methoxyl_mmol_g"] = arr("methoxyl").sum() / grams
    row["free_phenolic_units_per_chain"] = arr("free_phenolic_units").mean()
    row["free_phenolic_units_pct"] = 100 * arr("free_phenolic_units").sum() / units.sum()
    row["monomer_yield_pct"] = 100 * arr("released").sum() / units.sum()
    row["released_S_over_G"] = arr("released_S").sum() / max(arr("released_G").sum(), 1)
    row["pooled_S_over_G"] = pm[2] / pm[1]
    row["chains_with_2plus_resinol_pct"] = 100 * np.mean(arr("beta-beta") >= 2)
    row["chains_with_oversubstituted_S_pct"] = 100 * np.mean(arr("oversubstituted_S") > 0)
    return row


def read_column(path, column, arm=None):
    with open(path, newline="") as f:
        return [r[column] for r in csv.DictReader(f) if arm is None or r.get("arm") == arm]


def default_sets():
    sets = []
    lg = sorted(glob.glob(str(BENCH / "LigningGraph-sampling/Miscanthus_Results/miscanthus_lib/i*/miscanthus_lib_libray.csv")))
    if lg:
        sets.append(("LigninGraphs simulation", sum((read_column(f, "smiles") for f in lg), []), True))
    me = sorted(glob.glob(str(HERE / "baseline_b/selections/maxent_s*.csv")))
    if me:
        sets.append(("Prior reweighted (max. entropy)", sum((read_column(f, "canonical_smiles") for f in me), []), False))
    pub = sorted(glob.glob(str(BENCH / "REINVENT-lignin-sampling/data/miscanthus/reinvent4_rerun_one_batch/seed_*/samples_raw.csv")))
    if pub:
        sets.append(("Published agent", sum((read_column(f, "SMILES") for f in pub), []), False))
    sweep = HERE / "runs_anthony_2stage/evaluation/molecules.csv"
    if sweep.exists():
        for arm, label in (("molecule", "0"), ("mix025", "0.25"), ("mix050", "0.5"), ("mix075", "0.75"),
                           ("population", "1")):
            smiles = read_column(sweep, "canonical_smiles", arm)
            if smiles:
                sets.append((f"Sweep, population share {label}", smiles, False))
    return sets


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--add", action="append", default=[],
                    help="name=file.csv:smiles_column[:arm]; may be repeated")
    ap.add_argument("--only-added", action="store_true")
    ap.add_argument("--out", default=str(HERE / "runs_checks"))
    args = ap.parse_args()
    sets = [] if args.only_added else default_sets()
    for item in args.add:
        name, spec = item.split("=", 1)
        parts = spec.split(":")
        sets.append((name, read_column(parts[0], parts[1], parts[2] if len(parts) > 2 else None), False))
    rows = [summarise(*s) for s in sets]
    out = Path(args.out)
    out.mkdir(exist_ok=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(out / "ensemble_checks.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
    for key in keys[1:]:
        print(f"{key:38s}" + "".join(f"{(format(r.get(key, float('nan')), '.3g') if isinstance(r.get(key), float) else str(r.get(key, ''))):>11s}" for r in rows))
    print("columns:", " | ".join(r["ensemble"] for r in rows))
    print(out / "ensemble_checks.csv")


if __name__ == "__main__":
    main()
