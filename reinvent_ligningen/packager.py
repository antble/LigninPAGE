"""Pack successfully minimized lignins into one PDB/PSF system."""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np
import parmed as pmd

from .preparation import cli_call, executable_path, existing_file, new_output, run_process


PSF_SECTIONS = (
    ("!NBOND", 2),
    ("!NTHETA", 3),
    ("!NPHI", 4),
    ("!NIMPHI", 4),
    ("!NCRTERM", 8),
)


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


def automatic_box(pdb_files, padding, packing_fraction):
    """Estimate a loose cubic Packmol box from molecular bounding boxes."""
    volumes = []
    largest_dimension = 0.0
    for pdb in pdb_files:
        _, coordinates = pdb_atoms(pdb)
        size = np.maximum(coordinates.max(axis=0) - coordinates.min(axis=0), 5.0)
        volumes.append(float(np.prod(size)))
        largest_dimension = max(largest_dimension, float(size.max()))
    occupied_box = (sum(volumes) / packing_fraction) ** (1 / 3)
    return max(occupied_box, largest_dimension) + 2 * padding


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
    combined_atoms = []
    combined_sections = {label: [] for label, _ in PSF_SECTIONS}
    atom_types = []
    atom_offset = 0

    for molecule_number, psf in enumerate(psf_files, 1):
        atoms, sections = read_psf(psf)
        segment = f"L{molecule_number}"
        if len(segment) > 8:
            raise ValueError("Too many molecules for eight-character PSF segment IDs")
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
    """Give packed atoms sequential IDs and segments matching the combined PSF."""
    atoms, _ = pdb_atoms(path)
    if len(atoms) != sum(atom_counts):
        raise RuntimeError(
            f"Packmol atom count differs: expected {sum(atom_counts)}, found {len(atoms)}"
        )
    if len(atoms) > 99999:
        raise ValueError("Packed PDB exceeds the 99,999-atom PDB limit")
    output = []
    offset = 0
    for molecule_number, atom_count in enumerate(atom_counts, 1):
        segment = f"L{molecule_number}"
        for line in atoms[offset:offset + atom_count]:
            atom_id = len(output) + 1
            line = line.ljust(80)
            output.append(line[:6] + f"{atom_id:5d}" + line[11:72]
                          + f"{segment:<4}" + line[76:])
        offset += atom_count
    Path(path).write_text("\n".join(output) + "\nEND\n")


def package_lignins(source_dir, output_dir=None, *, padding=10.0,
                    packing_fraction=0.30, tolerance=2.0, seed=42,
                    packmol=None):
    """Pack the minimized lignins that converted successfully and merge their PSFs."""
    if padding <= 0 or tolerance <= 0 or not 0 < packing_fraction <= 1:
        raise ValueError("padding, tolerance, and packing fraction must be positive")
    source_dir, sources = read_sources(source_dir)
    output_dir = Path(output_dir).expanduser().resolve() if output_dir else Path(
        str(source_dir) + "_packed"
    )
    if output_dir == source_dir or source_dir in output_dir.parents:
        raise ValueError("Package output must be outside the conversion output directory")
    work = new_output(output_dir)
    packmol_exec = executable_path(packmol, "PACKMOL_EXECUTABLE", ("packmol",))

    pdb_files = [pdb for _, _, pdb in sources]
    psf_files = [psf for _, psf, _ in sources]
    atom_counts = [len(pdb_atoms(pdb)[0]) for pdb in pdb_files]
    box = automatic_box(pdb_files, padding, packing_fraction)
    packed_pdb = work / "packed_lignin.pdb"
    packed_psf = work / "packed_lignin.psf"

    structures = "\n".join(
        f"""structure {pdb}
  number 1
  inside box {padding:.3f} {padding:.3f} {padding:.3f} {box-padding:.3f} {box-padding:.3f} {box-padding:.3f}
end structure
""" for pdb in pdb_files
    )
    packmol_input = f"""tolerance {tolerance}
filetype pdb
output {packed_pdb}
seed {seed}

{structures}"""
    (work / "packmol.inp").write_text(packmol_input)
    with (work / "packmol.inp").open() as input_handle:
        run_process([packmol_exec], work, "packmol.log", 3600,
                    stdin=input_handle, marker="Success!")

    normalize_packed_pdb(packed_pdb, atom_counts)
    atom_count, expected_types = write_combined_psf(psf_files, packed_psf)
    combined_psf = pmd.load_file(str(packed_psf))
    combined_pdb = pmd.load_file(str(packed_pdb))
    if len(combined_psf.atoms) != atom_count or len(combined_pdb.atoms) != atom_count:
        raise RuntimeError("Combined PSF/PDB atom counts do not match")
    actual_types = [atom.type for atom in combined_psf.atoms]
    if actual_types != expected_types:
        raise RuntimeError("Combined PSF changed one or more atom types")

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
                "segment": f"L{index}",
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
    parser.add_argument("--packmol", help="Packmol executable, or PACKMOL_EXECUTABLE")
    return cli_call(parser, package_lignins, vars(parser.parse_args(argv)))


if __name__ == "__main__":
    sys.exit(main())
