"""Solvate an existing lignin PSF/PDB pair with Packmol and VMD/psfgen."""

import argparse
import json
import math
from pathlib import Path
import shutil
import sys
import traceback

import numpy as np
import parmed as pmd

from .preparation import (ASSETS, cli_call, executable_path, existing_file,
                        new_output, run_process, run_vmd)


def _load_pair(psf, pdb):
    structure = pmd.load_file(str(existing_file(psf)))
    coordinates = pmd.load_file(str(existing_file(pdb)))
    if not structure.atoms or len(structure.atoms) != len(coordinates.atoms):
        raise ValueError("PSF/PDB atom counts differ or input is empty")
    # ParmEd's PDB reader ignores segments and renumbers residues past 9999
    # when a new segment restarts at 1, so take residue numbers from the file.
    pdb_resids = [int(line[22:26]) for line in _atom_lines(pdb)]
    if [(a.name, a.residue.name, a.residue.number) for a in structure.atoms] != [
        (a.name, a.residue.name, resid)
        for a, resid in zip(coordinates.atoms, pdb_resids)
    ] or len(pdb_resids) != len(structure.atoms):
        raise ValueError("PSF/PDB atom or residue ordering differs")
    xyz = coordinates.coordinates
    if xyz is None or xyz.shape != (len(structure.atoms), 3) or not np.isfinite(xyz).all():
        raise ValueError("Missing or non-finite PDB coordinates")
    structure.coordinates = xyz
    return structure


def _report(work, **data):
    (work / "run.json").write_text(json.dumps(data, indent=2, default=str) + "\n")


def _failed(work, settings):
    (work / "error.log").write_text(traceback.format_exc())
    _report(work, **settings, status="failed")


def _atom_lines(path):
    return [line for line in Path(path).read_text().splitlines()
            if line.startswith(("ATOM  ", "HETATM"))]


def _edit_pdb(line, *, atom_id=None, resname=None, resid=None,
              segname=None, xyz=None):
    line = line.ljust(80)
    if atom_id is not None:
        line = line[:6] + f"{atom_id:5d}" + line[11:]
    if resname is not None:
        line = line[:17] + f"{resname:>4}" + line[21:]
    if resid is not None:
        line = line[:22] + f"{resid:4d}" + line[26:]
    if xyz is not None:
        line = line[:30] + "".join(f"{value:8.3f}" for value in xyz) + line[54:]
    if segname is not None:
        line = line[:72] + f"{segname:<4}" + line[76:]
    return line.rstrip()


MAX_SEGMENT_WATERS = 9999  # PDB resid field holds four digits
MAX_PDB_ATOMS = 99999      # PDB atom serial field holds five digits


def _write_pdb(path, lines):
    Path(path).write_text("\n".join(lines) + "\nEND\n")


def solvate_lignin(psf, pdb, output_dir, *, num_waters=2000,
                   box_size=50.0, tolerance=2.0, seed=42,
                   packmol=None, vmd=None, timeout=600):
    """Create an unminimized CHARMM TIP3-water PSF/PDB around the solute."""
    if num_waters < 1 or seed < 1 or timeout < 1:
        raise ValueError("num_waters, seed, and timeout must be positive")
    if not all(math.isfinite(value) and value > 0
               for value in (box_size, tolerance)):
        raise ValueError("box_size and tolerance must be finite and positive")
    psf, pdb = existing_file(psf), existing_file(pdb)
    solute = _load_pair(psf, pdb)
    if len(solute.atoms) + 3 * num_waters > MAX_PDB_ATOMS:
        raise ValueError(f"Solvated system would exceed the {MAX_PDB_ATOMS:,}-atom PDB limit")
    input_lines = _atom_lines(pdb)
    if len(input_lines) != len(solute.atoms):
        raise ValueError("Input PDB must contain one model matching the PSF")
    centered = solute.coordinates - np.average(
        solute.coordinates, axis=0,
        weights=np.array([atom.mass for atom in solute.atoms]),
    )
    if np.max(np.abs(centered)) + tolerance >= box_size / 2:
        raise ValueError("box_size is too small for the solute and clearance")
    packmol_exec = executable_path(
        packmol, "PACKMOL_EXECUTABLE", ("packmol",)
    )
    work = new_output(output_dir)
    settings = dict(operation="solvate", psf=psf, pdb=pdb,
                    output_dir=work, num_waters=num_waters,
                    box_size=box_size, tolerance=tolerance, seed=seed,
                    packmol=packmol_exec, vmd=vmd, timeout=timeout)
    _report(work, **settings, status="running")
    try:
        shutil.copyfile(psf, work / "input.psf")
        shutil.copyfile(pdb, work / "input.pdb")
        water = [
            _edit_pdb("ATOM      1  OH2 HOH A   1       0.000   0.000   0.000  1.00  0.00",
                      resname="TIP3"),
            _edit_pdb("ATOM      2  H1  HOH A   1       0.957   0.000   0.000  1.00  0.00",
                      resname="TIP3"),
            _edit_pdb("ATOM      3  H2  HOH A   1      -0.240   0.927   0.000  1.00  0.00",
                      resname="TIP3"),
        ]
        _write_pdb(work / "water.pdb", water)
        packmol_input = (
            f"tolerance {tolerance}\nfiletype pdb\noutput packed.pdb\n"
            f"seed {seed}\n\nstructure input.pdb\n  number 1\n"
            "  centerofmass\n"
            f"  fixed {box_size/2} {box_size/2} {box_size/2} 0 0 0\n"
            "end structure\n\nstructure water.pdb\n"
            f"  number {num_waters}\n"
            f"  inside box 0 0 0 {box_size} {box_size} {box_size}\n"
            "end structure\n"
        )
        (work / "packmol.inp").write_text(packmol_input)
        with (work / "packmol.inp").open() as input_handle:
            run_process([packmol_exec], work, "packmol.log", timeout,
                        stdin=input_handle, marker="Success!")
        packed = _atom_lines(existing_file(work / "packed.pdb"))
        expected_atoms = len(solute.atoms) + 3 * num_waters
        if len(packed) != expected_atoms:
            raise RuntimeError("Packmol output atom count does not match the request")
        solute_lines = []
        for source, packed_line in zip(input_lines, packed[:len(solute.atoms)]):
            xyz = [float(packed_line[start:start + 8]) for start in (30, 38, 46)]
            solute_lines.append(_edit_pdb(source, xyz=xyz))
        _write_pdb(work / "solute.pdb", solute_lines)
        # One psfgen segment (WT1, WT2, ...) per 9999 waters.
        offset = len(solute.atoms)
        segments = []
        for first in range(0, num_waters, MAX_SEGMENT_WATERS):
            segname = f"WT{len(segments) + 1}"
            water_lines = []
            for resid in range(1, min(MAX_SEGMENT_WATERS, num_waters - first) + 1):
                for template in water:
                    packed_line = packed[offset]
                    offset += 1
                    xyz = [float(packed_line[start:start + 8])
                           for start in (30, 38, 46)]
                    water_lines.append(_edit_pdb(
                        template, atom_id=len(water_lines) + 1,
                        resname="TIP3", resid=resid, segname=segname, xyz=xyz,
                    ))
            _write_pdb(work / f"water_{segname}.pdb", water_lines)
            segments.append(segname)
        shutil.copyfile(ASSETS / "top_water_ions.rtf", work / "top_water_ions.rtf")
        shutil.copyfile(ASSETS / "par_water_ions.prm", work / "par_water_ions.prm")
        run_vmd(
            "package require psfgen\nresetpsf\n"
            "topology top_water_ions.rtf\n"
            "readpsf input.psf\ncoordpdb solute.pdb\n"
            + "".join(
                f"segment {name} {{\nfirst NONE\nlast NONE\nauto none\n"
                f"pdb water_{name}.pdb\n}}\ncoordpdb water_{name}.pdb {name}\n"
                for name in segments
            )
            + "writepsf solvated.psf\nwritepdb solvated.pdb\n",
            work, vmd=vmd, timeout=timeout, name="assemble_solvated",
        )
        final = _load_pair(work / "solvated.psf", work / "solvated.pdb")
        if len(final.atoms) != expected_atoms:
            raise RuntimeError("Solvated PSF/PDB atom count differs from Packmol output")
        original_atoms = [(a.name, a.type, a.charge) for a in solute.atoms]
        retained_atoms = [(a.name, a.type, a.charge)
                          for a in final.atoms[:len(solute.atoms)]]
        if original_atoms != retained_atoms:
            raise RuntimeError("Solvation changed solute atom order, types, or charges")
        original_bonds = {tuple(sorted((b.atom1.idx, b.atom2.idx)))
                          for b in solute.bonds}
        retained_bonds = {tuple(sorted((b.atom1.idx, b.atom2.idx)))
                          for b in final.bonds
                          if b.atom1.idx < len(solute.atoms)
                          and b.atom2.idx < len(solute.atoms)}
        if original_bonds != retained_bonds:
            raise RuntimeError("Solvation changed solute connectivity")
        _report(work, **settings, status="ok", minimized=False,
                atom_count=len(final.atoms), output_psf="solvated.psf",
                output_pdb="solvated.pdb", water_segments=segments,
                solvent_parameter_file="par_water_ions.prm")
        return {"status": "ok", "output_dir": str(work),
                "psf": str(work / "solvated.psf"),
                "pdb": str(work / "solvated.pdb")}
    except Exception:
        _failed(work, settings)
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psf", required=True)
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--output", dest="output_dir", required=True)
    parser.add_argument("--num-waters", type=int, default=2000)
    parser.add_argument("--box-size", type=float, default=50.0,
                        help="Cubic box edge in angstrom")
    parser.add_argument("--tolerance", type=float, default=2.0,
                        help="Minimum Packmol separation in angstrom")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--packmol", help="Packmol executable, or PACKMOL_EXECUTABLE")
    parser.add_argument("--vmd", help="VMD executable, or auto-detect")
    parser.add_argument("--timeout", type=int, default=600)
    return cli_call(parser, solvate_lignin, vars(parser.parse_args(argv)))


if __name__ == "__main__":
    sys.exit(main())
