"""Shared input checks and external runners for independent MD preparation steps."""

import os
from pathlib import Path
import shutil
import subprocess

from .vmd import resolve_vmd_executable

ASSETS = Path(__file__).resolve().parent / "assets" / "toppar"


def existing_file(path):
    path = Path(path).expanduser().resolve()
    if not path.is_file():
        raise ValueError(f"Input file not found: {path}")
    return path


def executable_path(value, env_name, names):
    candidate = value or os.environ.get(env_name)
    if candidate:
        resolved = shutil.which(str(candidate))
        if resolved:
            return str(Path(resolved).resolve())
        raise ValueError(f"Executable not found or not executable: {candidate}")
    for name in names:
        if found := shutil.which(name):
            return str(Path(found).resolve())
    # Support local scientific binaries kept alongside the workspace.
    module_path = Path(__file__).resolve()
    for parent in module_path.parents:
        for name in names:
            for pattern in (f"NAMD*/{name}", f"PACKMOL*/{name}"):
                for found in sorted(parent.glob(pattern)):
                    if found.is_file() and os.access(found, os.X_OK):
                        return str(found.resolve())
    raise ValueError(f"Set {env_name} or provide an executable path ({', '.join(names)})")


def new_output(path):
    path = Path(path).expanduser().resolve()
    if path.exists() and any(path.iterdir()):
        raise ValueError("Output directory is not empty; choose a new directory")
    path.mkdir(parents=True, exist_ok=True)
    return path


def run_process(command, work, log_name, timeout, *, stdin=None, marker=None,
                retries=0):
    log_path = work / log_name
    for attempt in range(retries + 1):
        with log_path.open("w") as log:
            result = subprocess.run(command, cwd=work, stdin=stdin, stdout=log,
                                    stderr=subprocess.STDOUT, timeout=timeout)
        marker_found = True
        if marker:
            with log_path.open("rb") as log:
                log.seek(max(0, log_path.stat().st_size - 65536))
                marker_found = marker.encode() in log.read()
        if result.returncode == 0 and marker_found:
            return
        if result.returncode >= 0 or attempt == retries:
            break
    raise RuntimeError(
        f"External command failed with exit code {result.returncode}; "
        f"see {log_path}"
    )


def run_vmd(body, work, *, vmd=None, timeout=600, name="prepare"):
    marker = "REINVENT_LIGNIN_PREPARATION_COMPLETE"
    script = ('if {[catch {\n' + body + '\n} err]} {\n'
              'puts stderr $err\nexit 1\n}\n'
              f'puts "{marker}"\nexit 0\n')
    (work / f"{name}.tcl").write_text(script)
    run_process([resolve_vmd_executable(vmd), "-dispdev", "text", "-e", f"{name}.tcl"],
                work, f"{name}.log", timeout, marker=marker)


def cli_call(parser, function, args):
    try:
        result = function(**args)
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as exc:
        parser.exit(1, f"Error: {exc}\n")
    print(f"{result['status']}: {result['output_dir']}")
    return 0
