"""Convert lignin SMILES into checked and optionally minimized PSF/PDB files.

Only SMILES that RDKit parses and that pass the lignin validity check
(N monomer units joined by N - 1 recognised linkages; see validation.py) are
converted. Other rows are recorded as failed in conversion_results.csv and never built.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass
import json
from pathlib import Path
import sys
import traceback

from rdkit import Chem
from rdkit.Chem import Descriptors

from .monomers import count_monomer_rings
from .validation import check_lignin
from .vmd import build_structure


@dataclass
class Record:
    source_row: int
    smiles: str

def read_records(path):
    """Read a SMILES CSV/TSV or a text file with one SMILES per line."""
    path = Path(path)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        first = next((line for line in handle if line.strip() and not line.lstrip().startswith("#")), "")
        handle.seek(0)
        delimiter = "\t" if path.suffix.lower() == ".tsv" else "," if "," in first else None
        reader = csv.reader(handle, delimiter=delimiter) if delimiter else (
            line.strip().split(maxsplit=1) for line in handle
        )
        header = None
        column = 0
        first_record = True
        for line_number, row in enumerate(reader, 1):
            source_row = reader.line_num if delimiter else line_number
            if not row or not any(cell.strip() for cell in row) or row[0].lstrip().startswith("#"):
                continue
            if first_record:
                normalized = [cell.strip().lower() for cell in row]
                if "smiles" in normalized:
                    header = [cell.strip() for cell in row]
                    column = normalized.index("smiles")
                    first_record = False
                    continue
                if path.suffix.lower() in (".csv", ".tsv"):
                    raise ValueError(f"Missing 'SMILES' header in {path}")
                first_record = False
            if header is not None:
                if len(row) != len(header):
                    raise ValueError(
                        f"Row {source_row}: expected {len(header)} columns, found {len(row)}"
                    )
                smiles = row[column].strip()
            else:
                smiles = row[0].strip()
            yield Record(source_row, smiles)


def parse_molecule(smiles):
    """Parse one neutral, connected lignin SMILES without rewriting its graph."""
    params = Chem.SmilesParserParams()
    params.parseName = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError("Invalid or empty SMILES")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Disconnected SMILES: provide one lignin molecule per row")
    if any(atom.GetAtomicNum() not in (1, 6, 8) for atom in mol.GetAtoms()):
        raise ValueError("Lignin conversion supports H, C, and O atoms only")
    if any(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()):
        raise ValueError("Radical structures are not supported")
    if not sum(count_monomer_rings(mol).values()):
        raise ValueError("No S/G/H-like aromatic ring detected")
    # Reject SMILES that parse but do not form one connected lignin chain, e.g.
    # generated molecules with dearomatized or non-lignin rings.
    check_lignin(mol)
    return mol


def _convert_one(task):
    """Parse, check, build and minimize one input row; return its results row."""
    number, record, output_dir, options = task
    name = f"molecule_{number}"
    work_dir = output_dir / name
    work_dir.mkdir()
    row = {
        "molecule": name,
        "source_row": record.source_row,
        "SMILES": record.smiles,
        "status": "failed",
        "minimized": False,
        "error": "",
    }
    try:
        mol = parse_molecule(record.smiles)
        row.update(count_monomer_rings(mol))
        row.update({key: value for key, value in check_lignin(mol).items()
                    if key != "lignin_valid"})
        row.update(
            canonical_smiles=Chem.MolToSmiles(mol),
            mol_weight=Descriptors.MolWt(mol),
        )
        details = build_structure(mol, work_dir, **options)
        psf = Path(details.get("psf", work_dir / "lignin.psf"))
        pdb = Path(details.get("pdb", work_dir / "lignin.pdb"))
        minimization = details.get("minimization", {})
        row.update(
            status="ok",
            minimized=details["minimized"],
            ring_passes=minimization.get("ring_passes", ""),
            max_bond_A=minimization.get("max_bond_A", ""),
            psf=str(psf.relative_to(output_dir)),
            pdb=str(pdb.relative_to(output_dir)),
        )
    except Exception as exc:
        row.update(psf="", pdb="", error=f"{type(exc).__name__}: {exc}")
        (work_dir / "error.log").write_text(traceback.format_exc())
    return row


def convert_batch(input_path, output_dir, *, limit=None, vmd=None,
                plugin_dir=None, minimize=True, cores=1,
                n_steps=(10000,), namd=None, workers=1):
    """Build one LigninBuilder PSF/PDB pair for every input row.

    cores is the number of NAMD threads per molecule; a single lignin molecule
    minimizes fastest on one core. workers is the number of molecules built at
    the same time; use it to spread a batch over the available cores, e.g.
    workers=8, cores=1. Each molecule runs in its own folder, and nearly all of
    its time is spent in the VMD and NAMD subprocesses, so threads give real
    parallelism (and avoid fork, which crashes on macOS). Results are written
    in input order.
    """
    if cores < 1 or not n_steps or any(step < 1 for step in n_steps):
        raise ValueError("cores and minimization steps must be positive")
    if workers < 1:
        raise ValueError("workers must be positive")
    if limit is not None and limit < 1:
        raise ValueError("limit must be positive")

    records = list(read_records(input_path))
    if limit is not None:
        records = records[:limit]
    if not records:
        raise ValueError("No input rows found")

    output_dir = Path(output_dir).expanduser().resolve()
    if output_dir.exists() and any(output_dir.iterdir()):
        raise ValueError("Output directory is not empty; choose a new directory")
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "run.json").write_text(json.dumps({
        "input": str(Path(input_path).resolve()),
        "settings": {
            "limit": limit,
            "vmd": vmd,
            "plugin_dir": plugin_dir,
            "minimize": minimize,
            "cores": cores,
            "workers": workers,
            "n_steps": list(n_steps),
            "namd": namd,
        },
    }, indent=2) + "\n")

    fields = ["molecule", "source_row", "SMILES", "canonical_smiles",
            "status", "S", "G", "H", "monomer_count", "linkage_count",
            "mol_weight", "minimized", "ring_passes", "max_bond_A",
            "psf", "pdb", "error"]
    results = []
    with (output_dir / "conversion_results.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        options = dict(vmd=vmd, plugin_dir=plugin_dir, minimize=minimize,
                       cores=cores, n_steps=n_steps, namd=namd)
        tasks = [(number, record, output_dir, options)
                 for number, record in enumerate(records, 1)]
        executor = None
        if workers > 1:
            executor = ThreadPoolExecutor(max_workers=workers)
        try:
            rows = executor.map(_convert_one, tasks) if executor else map(_convert_one, tasks)
            for number, row in enumerate(rows, 1):
                writer.writerow(row)
                handle.flush()
                results.append(row)
                print(
                    f"[{number}/{len(records)}] {row['molecule']}: "
                    f"{row['status']} {row['error']}",
                    flush=True,
                )
        finally:
            if executor:
                executor.shutdown(cancel_futures=True)
    return results


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--vmd", help="VMD executable (otherwise auto-detected)")
    parser.add_argument("--plugin-dir", help="LigninBuilder plugin directory")
    parser.add_argument("--namd", help="NAMD executable (otherwise auto-detected)")
    parser.add_argument("--cores", type=int, default=1,
                        help="NAMD threads per molecule (default 1, usually fastest)")
    parser.add_argument("--workers", type=int, default=1,
                        help="Molecules built in parallel (default 1)")
    parser.add_argument("--minimization-steps", dest="n_steps", type=int,
                        nargs="+", default=(10000,),
                        help="NAMD minimization steps (default: 10000)")
    parser.add_argument("--no-minimize", dest="minimize", action="store_false")
    args = vars(parser.parse_args(argv))
    args["input_path"] = args.pop("input")
    args["output_dir"] = args.pop("output")
    try:
        results = convert_batch(**args)
    except (ValueError, OSError) as exc:
        parser.exit(2, f"Error: {exc}\n")
    failed = sum(row["status"] != "ok" for row in results)
    print(f"Converted: {len(results) - failed}; failed: {failed}. See conversion_results.csv.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
