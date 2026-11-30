"""Pack successfully minimized lignins into one PDB/PSF system.

Molecules are placed by rigid random insertion (reinvent_ligningen.fast_pack),
then their PSFs are merged in the same order with one segment per molecule.
"""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np
import parmed as pmd

from .fast_pack import pack_pdb_files
from .preparation import cli_call, existing_file, new_output


PSF_SECTIONS = (
    ("!NBOND", 2),
    ("!NTHETA", 3),
    ("!NPHI", 4),
    ("!NIMPHI", 4),
    ("!NCRTERM", 8),
)


_BASE36 = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def segment_names(count):
    """One segment ID per molecule that fits the 4-character PDB segment field.

    Up to 999 molecules: L1 ... L999. Larger systems use three base-36 digits
    for every molecule (L001 ... LZZZ), so the names never collide.
    """
    if count <= 999:
        return [f"L{number}" for number in range(1, count + 1)]
    if count > 36 ** 3 - 1:
        raise ValueError(f"Too many molecules ({count}) for 4-character segment IDs")
    names = []
    for number in range(1, count + 1):
        digits = ""
        for _ in range(3):
            number, remainder = divmod(number, 36)
            digits = _BASE36[remainder] + digits
        names.append("L" + digits)
    return names


def read_sources(source_dir):
    """Return successful minimized PSF/PDB pairs listed in conversion_results.csv."""
    source_dir = Path(source_dir).expanduser().resolve()
    results = existing_file(source_dir / "conversion_results.csv")
    sources = []
    with results.open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            if row.get("status") != "ok" or row.get("minimized", "").lower() != "true":
                continue
            psf = existing_file(source_dir / row["psf"])
            pdb = existing_file(source_dir / row["pdb"])
            sources.append((row, psf, pdb))
    if not sources:
        raise ValueError("conversion_results.csv contains no successful minimized structures")
    return source_dir, sources


def pdb_atoms(path):
    """Read PDB atom records and coordinates."""
    lines = [line for line in Path(path).read_text().splitlines()
            if line.startswith(("ATOM  ", "HETATM"))]
    if not lines:
        raise ValueError(f"No atoms found in {path}")
    coordinates = np.array([
        [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        for line in lines
    ])
    return lines, coordinates


def read_psf(path):
    """Read atom records and bonded sections from one NAMD PSF."""
    lines = Path(path).read_text().splitlines()
    atom_header = next((i for i, line in enumerate(lines) if "!NATOM" in line), None)
    if atom_header is None:
        raise ValueError(f"No !NATOM section found in {path}")
    atom_count = int(lines[atom_header].split()[0])
    atoms = [line.split() for line in lines[atom_header + 1:atom_header + 1 + atom_count]]
    if len(atoms) != atom_count or any(len(atom) < 8 for atom in atoms):
        raise ValueError(f"Incomplete atom section in {path}")

    sections = {}
    for label, entry_size in PSF_SECTIONS:
        header = next((i for i, line in enumerate(lines) if label in line), None)
        if header is None:
            sections[label] = []
            continue
        value_count = int(lines[header].split()[0]) * entry_size
        values = []
        for line in lines[header + 1:]:
            if len(values) == value_count or "!N" in line:
                break
            values.extend(int(value) for value in line.split())
        if len(values) != value_count:
            raise ValueError(f"Incomplete {label} section in {path}")
        sections[label] = values
    return atoms, sections


def write_combined_psf(psf_files, output):
    """Merge PSFs while assigning one unique segment to each molecule."""
    psf_files = list(psf_files)
    combined_atoms = []
    combined_sections = {label: [] for label, _ in PSF_SECTIONS}
    atom_types = []
    atom_offset = 0

    for psf, segment in zip(psf_files, segment_names(len(psf_files))):
        atoms, sections = read_psf(psf)
        for atom in atoms:
            atom += ["0"] * (9 - len(atom))
            atom_types.append(atom[5])
            combined_atoms.append(
                f"{len(combined_atoms) + 1:10d} {segment:<8} {atom[2]:<8} "
                f"{atom[3]:<8} {atom[4]:<8} {atom[5]:<8} "
                f"{float(atom[6]):14.6f} {float(atom[7]):13.4f} {int(atom[8]):8d}"
            )
        for label, values in sections.items():
            combined_sections[label].extend(value + atom_offset for value in values)
        atom_offset += len(atoms)

    output_lines = [
        "PSF NAMD", "", "       1 !NTITLE",
        " REMARKS Combined minimized lignin system", "",
        f"{len(combined_atoms):8d} !NATOM", *combined_atoms, "",
    ]
    for label, entry_size in PSF_SECTIONS:
        values = combined_sections[label]
        output_lines.append(f"{len(values) // entry_size:8d} {label}")
        values_per_line = 9 if label == "!NTHETA" else 8
        output_lines.extend(
            "".join(f"{value:10d}" for value in values[start:start + values_per_line])
            for start in range(0, len(values), values_per_line)
        )
        output_lines.append("")
    output_lines.extend([
        "       0 !NDON: donors", "", "       0 !NACC: acceptors", "",
        "       0 !NNB", "",
    ])
    output_lines.extend(
        "".join(f"{0:8d}" for _ in combined_atoms[start:start + 8])
        for start in range(0, len(combined_atoms), 8)
    )
    output_lines.extend([
        "", "       1       0 !NGRP",
        "       0       0       0", "",
    ])
    Path(output).write_text("\n".join(output_lines))
    return len(combined_atoms), atom_types


def normalize_packed_pdb(path, atom_counts):
    """Give packed atoms sequential IDs and segments matching the combined PSF.

    Serial numbers above 99,999 are written in hexadecimal, which VMD and
    ParmEd read.
    """
    atoms, _ = pdb_atoms(path)
    if len(atoms) != sum(atom_counts):
        raise RuntimeError(
            f"Packed atom count differs: expected {sum(atom_counts)}, found {len(atoms)}"
        )
    output = []
    offset = 0
    for segment, atom_count in zip(segment_names(len(atom_counts)), atom_counts):
        for line in atoms[offset:offset + atom_count]:
            atom_id = len(output) + 1
            serial = f"{atom_id:5d}" if atom_id < 100000 else f"{atom_id:5X}"
            line = line.ljust(80)
            output.append(line[:6] + serial + line[11:72]
                          + f"{segment:<4}" + line[76:])
        offset += atom_count
    Path(path).write_text("\n".join(output) + "\nEND\n")


def package_lignins(source_dir, output_dir=None, *, padding=10.0,
                    packing_fraction=0.30, tolerance=2.0, seed=42,
                    max_attempts=10_000):
    """Pack the minimized lignins that converted successfully and merge their PSFs.

    The box and placement rules are those of reinvent_ligningen.fast_pack.
    """
    if padding <= 0 or tolerance <= 0 or not 0 < packing_fraction <= 1:
        raise ValueError("padding, tolerance, and packing fraction must be positive")
    source_dir, sources = read_sources(source_dir)
    output_dir = Path(output_dir).expanduser().resolve() if output_dir else Path(
        str(source_dir) + "_packed"
    )
    if output_dir == source_dir or source_dir in output_dir.parents:
        raise ValueError("Package output must be outside the conversion output directory")
    work = new_output(output_dir)

    pdb_files = [pdb for _, _, pdb in sources]
    psf_files = [psf for _, psf, _ in sources]
    atom_counts = [len(pdb_atoms(pdb)[0]) for pdb in pdb_files]
    packed_pdb = work / "packed_lignin.pdb"
    packed_psf = work / "packed_lignin.psf"

    box = pack_pdb_files(pdb_files, packed_pdb, padding=padding,
                         packing_fraction=packing_fraction, tolerance=tolerance,
                         seed=seed, max_attempts=max_attempts)["box"]
    normalize_packed_pdb(packed_pdb, atom_counts)

    atom_count, expected_types = write_combined_psf(psf_files, packed_psf)
    combined_psf = pmd.load_file(str(packed_psf))
    combined_pdb = pmd.load_file(str(packed_pdb))
    if len(combined_psf.atoms) != atom_count or len(combined_pdb.atoms) != atom_count:
        raise RuntimeError("Combined PSF/PDB atom counts do not match")
    actual_types = [atom.type for atom in combined_psf.atoms]
    if actual_types != expected_types:
        raise RuntimeError("Combined PSF changed one or more atom types")

    segments = segment_names(len(sources))
    fields = ["combined_index", "molecule", "source_row", "SMILES",
              "segment", "atoms", "source_psf", "source_pdb"]
    with (work / "segments.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for index, ((row, psf, pdb), atoms) in enumerate(zip(sources, atom_counts), 1):
            writer.writerow({
                "combined_index": index,
                "molecule": row["molecule"],
                "source_row": row["source_row"],
                "SMILES": row["SMILES"],
                "segment": segments[index - 1],
                "atoms": atoms,
                "source_psf": psf,
                "source_pdb": pdb,
            })

    print(f"Packed molecules: {len(sources)}")
    print(f"Atoms: {atom_count}")
    print(f"Box size: {box:.1f} A")
    return {"status": "ok", "output_dir": str(work),
            "psf": str(packed_psf), "pdb": str(packed_pdb),
            "molecules": len(sources), "atoms": atom_count, "box_size": box}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", dest="source_dir", required=True,
                        help="Conversion output containing conversion_results.csv")
    parser.add_argument("--output", dest="output_dir",
                        help="Sibling package directory (default: INPUT_packed)")
    parser.add_argument("--padding", type=float, default=10.0)
    parser.add_argument("--packing-fraction", type=float, default=0.30)
    parser.add_argument("--tolerance", type=float, default=2.0)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--max-attempts", type=int, default=10_000,
                        help="Placement tries per molecule")
    return cli_call(parser, package_lignins, vars(parser.parse_args(argv)))


if __name__ == "__main__":
    sys.exit(main())
