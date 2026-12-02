"""SMILES topology, LigninBuilder coordinates, FF scan, and minimization."""

import os
from pathlib import Path
import shutil
import subprocess
from types import SimpleNamespace

from rdkit import Chem


def resolve_vmd_executable(vmd=None):
    """Find VMD from an argument, environment, PATH, or macOS app bundle."""
    executable = vmd or os.environ.get("VMD_EXECUTABLE") or shutil.which("vmd")
    if executable:
        return str(Path(executable).expanduser())
    for pattern in ("VMD*.app/Contents/MacOS/startup.command",
                    "VMD*.app/Contents/vmd*/vmd_*",
                    "VMD*.app/Contents/MacOS/VMDLauncher"):
        for candidate in sorted(Path("/Applications").glob(pattern)):
            if candidate.is_file() and os.access(candidate, os.X_OK):
                return str(candidate)
    raise FileNotFoundError("VMD executable not found. Use --vmd or set VMD_EXECUTABLE.")


def tcl_quote(value):
    """Quote a Tcl string without allowing substitutions from a path."""
    text = str(value)
    for char in ('\\', '"', '$', '[', ']'):
        text = text.replace(char, '\\' + char)
    return '"' + text.replace('\n', '\\n').replace('\r', '\\r') + '"'


def build_structure(mol, work_dir, *, vmd=None, plugin_dir=None, timeout=3600,
                    minimize=True, cores=1, n_steps=(1000, 4000, 5000),
                    namd=None):
    """Run the combined LigninBuilder-equivalent preparation sequence."""
    from .topology import _generate_psfgen_tcl_from_smiles

    if any(stereo.specified == Chem.StereoSpecified.Specified
        for stereo in Chem.FindPotentialStereo(mol)):
        raise ValueError("Template construction cannot preserve specified stereochemistry")
    executable = resolve_vmd_executable(vmd)
    work_dir = Path(work_dir).resolve()
    work_dir.mkdir(parents=True, exist_ok=True)
    assets_dir = Path(__file__).parent / "assets"
    (work_dir / "demo.smiles").write_text(
        "SMILES Name\n" + Chem.MolToSmiles(mol) + " lignin\n", encoding="utf-8"
    )
    _generate_psfgen_tcl_from_smiles(SimpleNamespace(
        assets_dir=str(assets_dir), work_dir=str(work_dir)
    ))
    setup = ""
    if plugin_dir:
        setup = f"lappend auto_path {tcl_quote(Path(plugin_dir).resolve())}\n"
    marker = "REINVENT_LIGNIN_BUILD_COMPLETE"
    body = (setup + "package require ligninbuilder\npackage require psfgen\n"
            "source psfgen.tcl\n::ligninbuilder::makelignincoordinates . .\n")
    script = ("if {[catch {\n" + body + "} err]} {\n"
            "puts stderr $err\nexit 1\n}\n"
            f'puts "{marker}"\nexit 0\n')
    
    (work_dir / "build.tcl").write_text(script, encoding="utf-8")
    with (work_dir / "vmd.log").open("w", encoding="utf-8") as log:
        run = subprocess.run(
            [executable, "-dispdev", "text", "-e", "build.tcl"],
            cwd=work_dir, stdout=log, stderr=subprocess.STDOUT, timeout=timeout,
        )
    log_text = (work_dir / "vmd.log").read_text(errors="replace")
    if run.returncode != 0 or marker not in log_text:
        raise ValueError("VMD coordinate construction failed; see vmd.log")
    for name in ("L.psf", "L.pdb"):
        path = work_dir / name
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"VMD did not produce {name}; see vmd.log")
        
    psf_file, pdb_file = work_dir / "lignin.psf", work_dir / "lignin.pdb"
    shutil.move(work_dir / "L.psf", psf_file)
    shutil.move(work_dir / "L.pdb", pdb_file)

    from .forcefield import find_missing_terms
    missing = find_missing_terms(psf_file, work_dir / "extraparameters.prm")
    details = {"missing_terms": missing, "minimized": False,
            "psf": str(psf_file), "pdb": str(pdb_file),
            "stereochemistry": "template assigned; bond orders and stereo not verified"}
    if minimize:
        from .minimize import minimize_lignin
        minimized = minimize_lignin(
            psf_file, pdb_file, work_dir / "minimization",
            n_steps=n_steps, cores=cores, namd=namd, vmd=vmd,
        )
        details.update(minimized=True, minimization=minimized,
                    psf=minimized["psf"], pdb=minimized["pdb"])
        
    return details
