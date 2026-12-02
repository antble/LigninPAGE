"""Minimize an existing lignin PSF/PDB pair with NAMD.

Minimization has three steps:

1.  Ring-penetration removal, ported from LigninBuilder's ``minimizestructures``
    (Vermaas et al., ACS Sustainable Chem. Eng. 2019, 7, 3443-3453). The
    template-placed coordinates can thread a bond through an aromatic ring; an
    ordinary minimization then stretches that bond instead of removing it. The
    structure is minimized in repeated 500-step passes. After each pass, every
    residue with a bond longer than 1.65 A is flagged: its nonbonded
    interactions are scaled to 2 % (alchemical lambda = 0.02, so it can pass
    through the ring) and a grid force computed from the flagged atoms pushes
    it out. Passes repeat until one pass at full strength leaves no long bond.
    Difference from LigninBuilder: the colvars contact wall selects the
    neighbouring atoms by occupancy 2, which LigninBuilder's script never
    assigns; they are assigned here so that the wall acts as intended.
2.  Standard vacuum minimization at full interaction strength (``n_steps``).
3.  Final check: the structure is rejected if any bond is longer than 1.65 A.
"""

import argparse
from pathlib import Path
import re
import shutil
import sys

import numpy as np

from .preparation import (ASSETS, cli_call, executable_path, existing_file,
                        new_output, run_process, run_vmd)
from .vmd import tcl_quote

TIMEOUT = 3600
MAX_BOND_A = 1.65  # LigninBuilder's limit for a stretched (ring-penetrating) bond
RING_PASSES = 100  # LigninBuilder gives up after 100 passes

RING_NAMD = """\
# Ring-penetration removal (LigninBuilder minimize.namd): flagged residues
# (beta = 1) interact at 2 % strength and feel the grid force.
structure L.psf
coordinates L.pdb
paraTypeCharmm on
{parameters}
outputName out
exclude scaled1-4
1-4scaling 1.0
cutoff 12.0
switching on
switchdist 10.0
pairlistdist 14.0
margin 3
rigidBonds all
dielectric 80
temperature 300
# NAMD requires a thermostat whenever alchemical scaling is on.
langevin on
langevinDamping 1
langevinTemp 300
langevinHydrogen no
alch on
alchType ti
alchLambda 0.02
alchLambda2 0.02
gridForce on
gridForceFile L.pdb
gridForceCol B
gridForceChargeCol O
gridForcePotFile grid.dx
gridForceScale 2 2 2
source addenda.namd
minimize 500
"""

RING_COLVARS = """\
colvar {
  name contact
  upperWall 0
  upperWallConstant 1
  coordNum {
    group1 {
      atomsFile L.pdb
      atomsCol O
      atomsColValue 1.0
    }
    group2 {
      atomsFile L.pdb
      atomsCol O
      atomsColValue 2.0
    }
    cutoff 4
  }
}
"""

# VMD loop of LigninBuilder's minimizestructures; {namd}, {cores}, {passes},
# {max_bond} and {pdb} are filled in from Python.
RING_TCL = """\
package require mdff
set mid [mol new L.psf type psf waitfor all]
mol addfile {pdb} type pdb waitfor all molid $mid
set asel [atomselect $mid all]
$asel set beta 0
$asel set occupancy 0
$asel writepdb L.pdb
mdffi sim $asel -o grid.dx -res 10 -spacing 1 -mol $mid
if {{[molinfo top get numframes] == 0}} {{ mol delete top }}
close [open addenda.namd w]
set othersel [atomselect $mid "within 4 of occupancy > 0 and not withinbonds 3 of occupancy > 0"]
set badbeta [atomselect $mid "beta > 0"]
set finished 0
set counter 0
while {{!$finished}} {{
  incr counter
  if {{[catch {{exec {namd} +p{cores} ring_minimize.namd >& ring_$counter.log}}]}} {{
    # NAMD occasionally crashes on start-up; retry the pass once.
    exec {namd} +p{cores} ring_minimize.namd >& ring_$counter.log
  }}
  animate delete all $mid
  mol addfile out.coor type namdbin waitfor all molid $mid
  set finished 1
  set unfinished [vecsum [$asel get beta]]
  $asel set beta 0
  $asel set occupancy 0
  set nlong 0
  foreach bond [topo getbondlist -molid $mid] {{
    if {{[measure bond $bond molid $mid] > {max_bond}}} {{
      incr nlong
      set ssel [atomselect $mid "same residue as index $bond"]
      $ssel set beta 1
      $ssel set occupancy 1
      $ssel delete
      set finished 0
    }}
  }}
  $othersel update
  set fout [open addenda.namd w]
  if {{[$othersel num]}} {{
    $othersel set occupancy 2
    puts $fout "colvars on\\ncolvarsconfig ring_colvars.conf"
  }}
  close $fout
  $badbeta update
  puts "RING_PASS $counter long_bonds $nlong flagged_atoms [$badbeta num]"
  if {{!$finished && $counter >= {passes}}} {{
    error "ring penetrations not resolved after {passes} passes"
  }}
  if {{!$finished}} {{
    mdffi sim $badbeta -o grid.dx -res 10 -spacing 1 -mol $mid
    if {{[molinfo top get numframes] == 0}} {{ mol delete top }}
  }}
  if {{$unfinished}} {{ set finished 0 }}
  $asel writepdb L.pdb
}}
$asel set beta 0
$asel set occupancy 0
$asel writepdb ring_resolved.pdb
"""


def bond_lengths(psf, pdb):
    """Length (A) of every bond in the PSF, using the PDB coordinates."""
    xyz = np.array([[float(line[30:38]), float(line[38:46]), float(line[46:54])]
                    for line in Path(pdb).read_text().splitlines()
                    if line.startswith(("ATOM", "HETATM"))])
    lines = Path(psf).read_text().splitlines()
    head = next(i for i, line in enumerate(lines) if "!NBOND" in line)
    n_bonds = int(lines[head].split()[0])
    values = []
    for line in lines[head + 1:]:
        if len(values) >= 2 * n_bonds:
            break
        values += [int(value) for value in line.split()]
    bonds = np.array(values[:2 * n_bonds], dtype=int).reshape(-1, 2) - 1
    if len(bonds) and bonds.max() >= len(xyz):
        raise ValueError(f"{pdb} has fewer atoms than the bonds in {psf}")
    return np.linalg.norm(xyz[bonds[:, 0]] - xyz[bonds[:, 1]], axis=1)


def resolve_ring_penetrations(psf, pdb, work, parameters, namd_exec, *, cores=1,
                              passes=RING_PASSES, vmd=None):
    """Run LigninBuilder's ring-penetration minimization; return the passes used."""
    shutil.copyfile(psf, work / "L.psf")
    (work / "ring_minimize.namd").write_text(RING_NAMD.format(parameters=parameters))
    (work / "ring_colvars.conf").write_text(RING_COLVARS)
    run_vmd(RING_TCL.format(namd=tcl_quote(namd_exec), cores=cores, passes=passes,
                            max_bond=MAX_BOND_A, pdb=tcl_quote(pdb)),
            work, vmd=vmd, timeout=TIMEOUT, name="ring_penetration")
    log = (work / "ring_penetration.log").read_text(errors="replace")
    passes_run = re.findall(r"RING_PASS (\d+) long_bonds (\d+)", log)
    for name in ("out.coor", "out.vel", "out.xsc", "L.pdb", "grid.dx"):
        (work / name).unlink(missing_ok=True)
    return {"passes": len(passes_run),
            "long_bonds_first_pass": int(passes_run[0][1]) if passes_run else 0}


def minimize_lignin(psf, pdb, output_dir, *, n_steps=(1000, 4000, 5000), cores=1,
                    namd=None, vmd=None, ring_passes=RING_PASSES):
    """Minimize a PSF/PDB pair in vacuum and write lignin_min.psf/pdb.

    ring_passes is the maximum number of LigninBuilder ring-penetration passes
    run before the standard minimization (0 skips that step).
    """
    n_steps = tuple(n_steps)
    if not n_steps or any(step < 1 for step in n_steps) or cores < 1:
        raise ValueError("all minimization stages and cores must be positive")
    if ring_passes < 0:
        raise ValueError("ring_passes must be zero or positive")
    psf, pdb = existing_file(psf), existing_file(pdb)
    params = [
        existing_file(ASSETS / "par_all36_carb.prm"),
        existing_file(ASSETS / "par_lignin.prm"),
        existing_file(ASSETS / "par_all36_cgenff.prm"),
    ]
    generated = psf.parent / "extraparameters.prm"
    if generated.is_file():
        params.append(generated)
    namd_exec = executable_path(namd, "NAMD_EXECUTABLE", ("namd3", "namd2"))
    work = new_output(output_dir)
    parameter_block = "\n".join(
        f"parameters {tcl_quote(source)}" for source in params
    )

    ring = {"passes": 0, "long_bonds_first_pass": None}
    start_pdb = pdb
    if ring_passes:
        ring = resolve_ring_penetrations(psf, pdb, work, parameter_block, namd_exec,
                                         cores=cores, passes=ring_passes, vmd=vmd)
        start_pdb = work / "ring_resolved.pdb"

    minimization_stages = "\n".join(
        f"minimize {step}" for step in n_steps
    )
    config = f"""\
# Input structure
structure {tcl_quote(psf)}
coordinates {tcl_quote(start_pdb)}

# CHARMM force field
paraTypeCharmm on
{parameter_block}

# Output
outputName minimize
restartfreq 0
dcdfreq 0
outputEnergies 1000

# Nonbonded interactions
exclude scaled1-4
1-4scaling 1.0
switching on
switchdist 10.0
cutoff 12.0
pairlistdist 14.0

# Vacuum minimization
wrapAll off
PME no
temperature 300
{minimization_stages}

puts "REINVENT_LIGNIN_MINIMIZATION_COMPLETE"
"""
    (work / "minimize.namd").write_text(config)
    run_process(
        [namd_exec, f"+p{cores}", "minimize.namd"], work,
        "namd.log", TIMEOUT,
        marker="REINVENT_LIGNIN_MINIMIZATION_COMPLETE",
        retries=2,
    )
    existing_file(work / "minimize.coor")
    run_vmd(
        f"mol new {tcl_quote(psf)} type psf waitfor all\n"
        "mol addfile minimize.coor type namdbin waitfor all\n"
        "set all [atomselect top all]\n"
        "$all writepdb lignin_min.pdb\n",
        work, vmd=vmd, timeout=TIMEOUT, name="export_minimized",
    )
    shutil.copyfile(psf, work / "lignin_min.psf")
    for name in ("minimize.coor", "minimize.vel", "minimize.xsc"):
        (work / name).unlink(missing_ok=True)

    lengths = bond_lengths(work / "lignin_min.psf", work / "lignin_min.pdb")
    long_bonds = int((lengths > MAX_BOND_A).sum())
    if long_bonds:
        raise ValueError(
            f"Minimized structure has {long_bonds} bonds longer than {MAX_BOND_A} A "
            f"(max {lengths.max():.2f} A), likely a bond threaded through a ring"
        )
    return {"status": "ok", "output_dir": str(work),
            "psf": str(work / "lignin_min.psf"),
            "pdb": str(work / "lignin_min.pdb"),
            "ring_passes": ring["passes"],
            "long_bonds_first_pass": ring["long_bonds_first_pass"],
            "max_bond_A": round(float(lengths.max()), 3)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                    formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--psf", required=True)
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--output", dest="output_dir", required=True)
    parser.add_argument("--steps", dest="n_steps", type=int, nargs="+",
                        default=(1000, 4000, 5000),
                        help="Sequential minimization stages (default: 1000 4000 5000)")
    parser.add_argument("--ring-passes", type=int, default=RING_PASSES,
                        help="Maximum LigninBuilder ring-penetration passes "
                             f"(default: {RING_PASSES}; 0 skips them)")
    parser.add_argument("--cores", type=int, default=1)
    parser.add_argument("--namd", help="NAMD executable, or NAMD_EXECUTABLE")
    parser.add_argument("--vmd", help="VMD executable, or auto-detect")
    return cli_call(parser, minimize_lignin, vars(parser.parse_args(argv)))


if __name__ == "__main__":
    sys.exit(main())
