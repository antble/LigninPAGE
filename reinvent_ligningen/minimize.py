"""Minimize an existing lignin PSF/PDB pair with NAMD."""

import argparse
import shutil
import sys

from .preparation import (ASSETS, cli_call, executable_path, existing_file,
                          new_output, run_process, run_vmd)
from .vmd import tcl_quote


TIMEOUT = 3600


def minimize_lignin(psf, pdb, output_dir, *, n_steps=(1000, 4000, 5000), cores=1,
                    namd=None, vmd=None):
    """Minimize a PSF/PDB pair in vacuum and write lignin_min.psf/pdb."""
    n_steps = tuple(n_steps)
    if not n_steps or any(step < 1 for step in n_steps) or cores < 1:
        raise ValueError("all minimization stages and cores must be positive")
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
    minimization_stages = "\n".join(
        f"minimize {step}" for step in n_steps
    )
    config = f"""\
# Input structure
structure {tcl_quote(psf)}
coordinates {tcl_quote(pdb)}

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
    return {"status": "ok", "output_dir": str(work),
            "psf": str(work / "lignin_min.psf"),
            "pdb": str(work / "lignin_min.pdb")}
    

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psf", required=True)
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--output", dest="output_dir", required=True)
    parser.add_argument("--steps", dest="n_steps", type=int, nargs="+",
                        default=(1000, 4000, 5000),
                        help="Sequential minimization stages (default: 1000 4000 5000)")
    parser.add_argument("--cores", type=int, default=1)
    parser.add_argument("--namd", help="NAMD executable, or NAMD_EXECUTABLE")
    parser.add_argument("--vmd", help="VMD executable, or auto-detect")
    return cli_call(parser, minimize_lignin, vars(parser.parse_args(argv)))


if __name__ == "__main__":
    sys.exit(main())
