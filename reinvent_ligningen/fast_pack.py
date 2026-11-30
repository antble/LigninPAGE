"""Pack minimized lignin PDBs into one box by random insertion.

Each molecule keeps its minimized geometry and is placed with a random rotation
and a random position inside the box. A placement is accepted only if every
atom is at least ``tolerance`` from all atoms already placed; otherwise a new
random placement is tried. Molecules are inserted largest first, while there
is most free space.

The molecules' bounding boxes (at least 5 Å per side) fill
``packing_fraction`` of the placement region (the box minus ``padding`` on
each side), which is also at least as long as the largest molecule.

The output keeps every PDB field except the coordinates and lists the
molecules in the same order as ``sorted(directory.glob(pattern))``, so
downstream steps that merge the PSFs in that order work unchanged.

    from reinvent_ligningen.fast_pack import pack_lignins
    pack_lignins("combined_lignin", "packed_lignin.pdb")

    lignin-pack-fast combined_lignin -o packed_lignin.pdb
"""

import argparse
from pathlib import Path
import sys
import time

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

_MIN_SIDE = 5.0  # Å, so flat molecules still have a bounding-box volume

def _read_pdb(path):
    lines = [line for line in Path(path).read_text().splitlines()
             if line.startswith(("ATOM", "HETATM"))]
    if not lines:
        raise ValueError(f"No ATOM/HETATM records in {path}")
    xyz = np.array([[float(line[30:38]), float(line[38:46]), float(line[46:54])]
                    for line in lines])
    return lines, xyz


def box_size(coordinates, *, padding=10.0, packing_fraction=0.30):
    """Return the cubic box edge (Å) for a list of (n_atoms, 3) coordinate arrays."""
    volumes, max_dimension = [], 0.0
    for xyz in coordinates:
        size = np.maximum(xyz.max(axis=0) - xyz.min(axis=0), _MIN_SIDE)
        volumes.append(np.prod(size))
        max_dimension = max(max_dimension, size.max())
    inner = max((sum(volumes) / packing_fraction) ** (1 / 3), max_dimension)
    return inner + 2 * padding


class _PlacedAtoms:
    """Atoms placed so far: one tree for most of them, plus the recent molecules."""

    def __init__(self, tolerance, rebuild_every):
        self.tolerance, self.rebuild_every = tolerance, rebuild_every
        self.tree, self.frozen, self.recent = None, [], []

    def clashes(self, xyz):
        if self.tree is not None and self.tree.query_ball_point(
                xyz, self.tolerance, return_length=True).any():
            return True
        return any(recent.query_ball_point(xyz, self.tolerance, return_length=True).any()
                   for recent in self.recent)

    def add(self, xyz):
        self.recent.append(cKDTree(xyz))
        self.frozen.append(xyz)
        if len(self.recent) >= self.rebuild_every:
            self.tree = cKDTree(np.vstack(self.frozen))
            self.recent = []


def pack_lignins(structures_dir, output_pdb="packed_lignin.pdb", *, pattern="lignin*.pdb",
                 padding=10.0, packing_fraction=0.30, tolerance=2.0, seed=42,
                 max_attempts=10_000, rebuild_every=25, verbose=True):
    """Pack every PDB matching ``pattern`` in ``structures_dir`` into ``output_pdb``.

    ``structures_dir`` is the folder written by the collect step
    (``combined_lignin/lignin_<i>.pdb``). Returns a dict with the output path,
    box edge (Å), molecule and atom counts, mean attempts per molecule and
    the run time. Raises RuntimeError if a molecule cannot be placed within
    ``max_attempts`` tries; lower ``packing_fraction`` in that case.
    """
    structures_dir = Path(structures_dir)
    files = sorted(structures_dir.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No {pattern} files in {structures_dir}")
    return pack_pdb_files(files, output_pdb, padding=padding,
                          packing_fraction=packing_fraction, tolerance=tolerance,
                          seed=seed, max_attempts=max_attempts,
                          rebuild_every=rebuild_every, verbose=verbose)


def pack_pdb_files(files, output_pdb="packed_lignin.pdb", *, padding=10.0,
                   packing_fraction=0.30, tolerance=2.0, seed=42, max_attempts=10_000,
                   rebuild_every=25, verbose=True):
    """Pack the given single-molecule PDB files, written out in the order given.

    Takes the same options as ``pack_lignins`` and returns the same dict.
    """
    files, output_pdb = [Path(path) for path in files], Path(output_pdb)
    if not files:
        raise ValueError("No PDB files to pack")
    molecules = [_read_pdb(path) for path in files]
    box = box_size([xyz for _, xyz in molecules], padding=padding,
                   packing_fraction=packing_fraction)
    low, high = padding, box - padding
    n_atoms = sum(len(xyz) for _, xyz in molecules)
    if verbose:
        print(f"{len(files)} molecules, {n_atoms:,} atoms; box {box:.1f} Å", flush=True)

    rng = np.random.default_rng(seed)
    placed_xyz = [None] * len(molecules)
    placed = _PlacedAtoms(tolerance, rebuild_every)
    attempts_total = 0
    start = time.perf_counter()
    order = sorted(range(len(molecules)), key=lambda i: -len(molecules[i][1]))
    for count, index in enumerate(order, 1):
        centred = molecules[index][1] - molecules[index][1].mean(axis=0)
        for attempt in range(1, max_attempts + 1):
            xyz = Rotation.random(random_state=rng).apply(centred)
            span_low, span_high = low - xyz.min(axis=0), high - xyz.max(axis=0)
            if (span_high < span_low).any():
                continue  # this orientation does not fit inside the box
            xyz = xyz + rng.uniform(span_low, span_high)
            if not placed.clashes(xyz):
                break
        else:
            raise RuntimeError(f"Could not place {files[index].name} after "
                               f"{max_attempts} attempts; lower packing_fraction")
        attempts_total += attempt
        placed.add(xyz)
        placed_xyz[index] = xyz
        if verbose and (count % 100 == 0 or count == len(order)):
            print(f"  placed {count}/{len(order)} "
                  f"({time.perf_counter() - start:.0f} s)", flush=True)

    # Write in the input order, keeping every field except coordinates.
    out = ["REMARK   Packed by random insertion, "
           f"seed {seed}, tolerance {tolerance} A, box {box:.1f} A"]
    serial = 0
    for (lines, _), xyz in zip(molecules, placed_xyz):
        for line, (x, y, z) in zip(lines, xyz):
            serial += 1
            # Hexadecimal above 99999, which ParmEd and VMD read
            serial_text = f"{serial:5d}" if serial < 100000 else f"{serial:5X}"
            out.append(f"{line[:6]}{serial_text}{line[11:30]}"
                       f"{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}")
    out.append("END")
    output_pdb.parent.mkdir(parents=True, exist_ok=True)
    output_pdb.write_text("\n".join(out) + "\n")
    seconds = time.perf_counter() - start
    mean_attempts = attempts_total / len(order)
    if verbose:
        print(f"Done: {output_pdb} in {seconds:.0f} s "
              f"({mean_attempts:.2f} attempts per molecule)")
    return {"output": output_pdb, "box": box, "molecules": len(files), "atoms": n_atoms,
            "attempts_per_molecule": mean_attempts, "seconds": seconds}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("structures_dir", help="folder with lignin_<i>.pdb (e.g. combined_lignin)")
    parser.add_argument("-o", "--output", default="packed_lignin.pdb")
    parser.add_argument("--pattern", default="lignin*.pdb")
    parser.add_argument("--padding", type=float, default=10.0, help="Å to the box faces")
    parser.add_argument("--packing-fraction", type=float, default=0.30)
    parser.add_argument("--tolerance", type=float, default=2.0,
                        help="minimum Å between atoms of different molecules")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--max-attempts", type=int, default=10_000)
    args = parser.parse_args(argv)
    pack_lignins(args.structures_dir, args.output, pattern=args.pattern,
                 padding=args.padding, packing_fraction=args.packing_fraction,
                 tolerance=args.tolerance, seed=args.seed, max_attempts=args.max_attempts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
