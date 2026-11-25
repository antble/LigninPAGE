"""Extract auditable population properties from sampled lignin SMILES.

Example (from the repository root):
    python -m reinvent_ligningen.population \
        --population Miscanthus=Miscanthus_sample_1000.csv --output population_properties

Repeated generated molecules are retained. No molecules are generated, selected
by score, or substituted for invalid entries. Chemical definitions are imported
from the local LigninPopulationTarget implementation.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from functools import lru_cache
import hashlib
import html
import json
from pathlib import Path
import platform
import sys

import numpy as np
from rdkit import Chem, rdBase

from reinvent_plugins.components import comp_lignin_population as population_component
from reinvent_plugins.components.comp_lignin_population import (
    LINKAGES, LigninPopulationTarget, Parameters,
)
from reinvent_ligningen import branching as branching_module, monomers

FEEDSTOCKS = ("Beech", "Birch", "Wheatstraw", "Miscanthus", "Pine", "Poplar", "Spruce")
PROPERTIES = (
    ("H fraction", "h_fraction"), ("S fraction", "s_fraction"), ("G fraction", "g_fraction"),
    ("β-O-4 fraction", "beta_o_4_fraction"), ("β-5 fraction", "beta_5_fraction"),
    ("β-β fraction", "beta_beta_fraction"), ("β-1 fraction", "beta_1_fraction"),
    ("α-O-4 fraction", "alpha_o_4_fraction"), ("5-5 fraction", "five_five_fraction"),
    ("4-O-5 fraction", "four_o_five_fraction"), ("Mn (Da)", "mn_da"),
    ("Mw (Da)", "mw_da"), ("Branching", "branching"),
)
LINKAGE_KEYS = {
    "beta-O-4": "beta_o_4_fraction", "beta-5": "beta_5_fraction",
    "beta-beta": "beta_beta_fraction", "beta-1": "beta_1_fraction",
    "alpha-O-4": "alpha_o_4_fraction", "5-5": "five_five_fraction",
    "4-O-5": "four_o_five_fraction",
}


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_population(path: Path, smiles_column=None, step=None):
    """Read one population, never silently pooling training steps or truncating."""
    if path.suffix.lower() in {".smi", ".smiles"}:
        if step is not None:
            raise ValueError("--step is only supported for a CSV/TSV with a step column")
        return [dict(source_row=i, SMILES=line.split()[0], input_state="")
                for i, line in enumerate(path.read_text().splitlines(), 1)
                if line.strip() and not line.lstrip().startswith("#")]
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
        headers = reader.fieldnames or []
        column = smiles_column or next((c for c in headers if c.lower() == "smiles"), None)
        if not column or column not in headers:
            raise ValueError(f"{path}: missing SMILES column; use --smiles-column if necessary")
        step_column = next((c for c in headers if c.lower() == "step"), None)
        if step_column and step is None:
            raise ValueError(f"{path}: training output contains step; select one with --step")
        if step is not None and not step_column:
            raise ValueError(f"{path}: --step supplied but no step column exists")
        rows = []
        for i, row in enumerate(reader, 2):
            if step is not None and int(row[step_column]) != step:
                continue
            rows.append(dict(source_row=i, SMILES=(row[column] or "").strip(),
                             input_state=row.get("SMILES_state", "")))
    return rows


def extract_rows(rows):
    """Recompute chemistry from raw SMILES using the same extractor as RL."""
    scorer = LigninPopulationTarget(Parameters(target_g_fraction=[1.0]))

    @lru_cache(maxsize=20000)
    def extract(smiles):
        # Suppress verbose RDKit parse dumps; the rejection is retained in the audit.
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(smiles) if smiles else None
        if mol is None or mol.GetNumAtoms() == 0:
            return dict(status="invalid_smiles", canonical_smiles="", fragment_count=0)
        features = scorer._count_features(smiles)
        canonical = Chem.MolToSmiles(mol)
        if features is None:
            return dict(status="invalid_smiles", canonical_smiles=canonical, fragment_count=0)
        counts = features["monomers"]
        total = sum(counts.values())
        result = dict(status="ok" if total else "no_recognized_lignin_units",
                      canonical_smiles=canonical, fragment_count=len(Chem.GetMolFrags(mol)),
                      molecular_weight_da=float(features["mol_weight"]),
                      h_count=counts["H"], s_count=counts["S"], g_count=counts["G"],
                      monomer_count=total, branching_rings=features["branching_monomer_rings"],
                      branching_monomer_count=features["branching_monomer_count"],
                      branching_index=float(features["branching_index"]) if total else None)
        result.update({f"{name}_count": int(features["linkages"][name]) for name in LINKAGES})
        return result

    return [{**row, **extract(row["SMILES"])} for row in rows]


def summarize(rows):
    """Pooled composition/linkages, number-weighted branching, Mn and Mw."""
    good = [row for row in rows if row["status"] == "ok"]
    if not good:
        raise ValueError("No valid molecules with recognized lignin units in this population")
    masses = np.array([row["molecular_weight_da"] for row in good], dtype=float)
    branching = np.array([row["branching_index"] for row in good], dtype=float)
    if not np.all(np.isfinite(masses) & (masses > 0)) or not np.all(np.isfinite(branching)):
        raise ValueError("Nonfinite or nonpositive molecular masses, or undefined branching")
    monomer_totals = {kind: sum(row[f"{kind}_count"] for row in good) for kind in ("h", "s", "g")}
    linkage_totals = {kind: sum(row[f"{kind}_count"] for row in good) for kind in LINKAGES}
    total_monomers = sum(monomer_totals.values())
    branching_monomers = sum(row["branching_monomer_count"] for row in good)
    total_linkages = sum(linkage_totals.values())
    mn = float(masses.mean())
    mw = float(np.sum(masses ** 2) / np.sum(masses))
    metrics = {f"{kind}_fraction": count / total_monomers for kind, count in monomer_totals.items()}
    metrics.update({LINKAGE_KEYS[kind]: count / total_linkages if total_linkages else None
                    for kind, count in linkage_totals.items()})
    metrics.update(mn_da=mn, mw_da=mw, branching=float(branching.mean()))
    audit = dict(
        n_input=len(rows), n_used=len(good),
        n_invalid=sum(row["status"] == "invalid_smiles" for row in rows),
        n_no_recognized_units=sum(row["status"] == "no_recognized_lignin_units" for row in rows),
        n_unique_canonical=len({row["canonical_smiles"] for row in good}),
        n_multifragment=sum(row["fragment_count"] > 1 for row in good),
        n_without_detected_linkages=sum(sum(row[f"{k}_count"] for k in LINKAGES) == 0 for row in good),
        input_states=dict(Counter(row["input_state"] for row in rows)),
        monomer_counts=monomer_totals, total_monomer_count=total_monomers,
        linkage_counts=linkage_totals, total_linkage_count=total_linkages,
        dispersity=mw / mn, mean_monomers_per_molecule=total_monomers / len(good),
        branching_monomer_count=branching_monomers,
        branching_pooled=sum(row["branching_rings"] for row in good) / branching_monomers,
        min_mw_da=float(masses.min()), max_mw_da=float(masses.max()),
        repeats_retained=True,
    )
    return metrics, audit


def write_csv(path, fieldnames, rows, delimiter=","):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)


def formatted(value, key):
    if value is None:
        return ""
    return f"{value:.2f}" if key in {"mn_da", "mw_da"} else f"{value:.4f}"


def write_outputs(output, results):
    output.mkdir(parents=True, exist_ok=True)
    table = [{"Properties": label, **{name: results[name]["metrics"][key] if name in results else None
                                      for name in FEEDSTOCKS}}
             for label, key in PROPERTIES]
    columns = ["Properties", *FEEDSTOCKS]
    write_csv(output / "table_S3.csv", columns, table)
    display = [{"Properties": label, **{name: formatted(results[name]["metrics"][key], key)
                                        if name in results else "" for name in FEEDSTOCKS}}
               for label, key in PROPERTIES]
    write_csv(output / "table_S3.tsv", columns, display, delimiter="\t")
    source_audit = {
        "extractor": str(Path(__file__).resolve()), "extractor_sha256": sha256(__file__),
        "scoring_source": str(Path(population_component.__file__).resolve()),
        "scoring_source_sha256": sha256(population_component.__file__),
        "monomer_source_sha256": sha256(monomers.__file__),
        "branching_source_sha256": sha256(branching_module.__file__),
        "python": platform.python_version(), "rdkit": rdBase.rdkitVersion,
        "numpy": np.__version__, "populations": {},
    }
    notes = ["Fractions are on a 0–1 scale. Blank feedstock columns were not analyzed.",
             "Each sampled row contributes once, including repeated molecules. Invalid SMILES and "
             "structures with no recognized H/S/G units are excluded and audited; no replacements are generated.",
             "H/S/G fractions = pooled unit counts / pooled H+S+G count. "
             "Linkage fractions = pooled motif counts / pooled count of all seven linkage types.",
             "Mn = sum(M)/N; Mw = sum(M²)/sum(M). Masses use RDKit MolWt (Da).",
             "Branching = mean over molecules of the fraction of monomers bonded to three or more other "
             "monomers. The branching ratio from total counts is given in the JSON file.",
             "Linkage fractions are counted with the SMARTS patterns of the installed scorer; the alpha-O-4 "
             "count includes its correction for overlap with beta-5."]
    for name, result in results.items():
        rows = result["rows"]
        fields = list(dict.fromkeys(key for row in rows for key in row))
        write_csv(output / f"{name}_molecule_properties.csv", fields, rows)
        source_audit["populations"][name] = {k: v for k, v in result.items() if k != "rows"}
        audit = result["audit"]
        notes.append(f"{name}: {audit['n_input']} input rows; {audit['n_used']} valid lignin molecules used; "
                     f"{audit['n_invalid']} invalid; {audit['n_no_recognized_units']} without recognized units; "
                     f"{audit['n_unique_canonical']} unique canonical structures. Source: {result['input']}")
        if audit["n_multifragment"]:
            notes.append(f"{name}: {audit['n_multifragment']} multi-fragment entries retained, "
                         "as in the scoring feature extractor; inspect the per-molecule audit.")
    (output / "population_summary.json").write_text(json.dumps(source_audit, indent=2, allow_nan=False) + "\n")
    markdown = ["# Table S3. Computed lignin population properties", "",
                "| " + " | ".join(columns) + " |", "|" + "---|" * len(columns)]
    markdown += ["| " + " | ".join(str(row[c]) for c in columns) + " |" for row in display]
    markdown += ["", *[f"- {note}" for note in notes], ""]
    (output / "table_S3.md").write_text("\n".join(markdown))
    header = "".join(f"<th>{html.escape(c)}</th>" for c in columns)
    body = "".join("<tr>" + "".join(f"<td>{html.escape(str(row[c]))}</td>" for c in columns) + "</tr>"
                   for row in display)
    document = ("<!doctype html><html lang='en'><meta charset='utf-8'><title>Table S3</title>"
                "<style>body{font:16px Georgia,serif;max-width:1100px;margin:40px auto;padding:0 20px}"
                "table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}"
                "th,td{padding:8px 12px;text-align:right;border-bottom:1px solid #ccc}"
                "th:first-child,td:first-child{text-align:left}thead{border-top:2px solid;border-bottom:2px solid}"
                "li{margin:8px 0;font-size:13px}h1{font-size:22px}</style>"
                "<h1>Table S3. Computed lignin population properties</h1>"
                f"<table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table><ul>"
                + "".join(f"<li>{html.escape(note)}</li>" for note in notes) + "</ul></html>")
    (output / "table_S3.html").write_text(document)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--population", action="append", required=True, metavar="FEEDSTOCK=FILE",
                        help="Repeat for additional feedstocks; CSV/TSV with SMILES or .smi supported")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expected-count", type=int, default=1000,
                        help="Require this many input rows; 0 disables the size check (default: 1000)")
    parser.add_argument("--require-all-valid", action="store_true",
                        help="Fail instead of reporting a population with excluded rows")
    parser.add_argument("--smiles-column")
    parser.add_argument("--step", type=int, help="Explicitly select one RL step instead of pooling steps")
    args = parser.parse_args(argv)
    if args.expected_count < 0:
        parser.error("--expected-count must be nonnegative")
    results = {}
    try:
        for entry in args.population:
            name, sep, filename = entry.partition("=")
            if not sep or name not in FEEDSTOCKS:
                raise ValueError(f"Use FEEDSTOCK=FILE, with feedstock one of {', '.join(FEEDSTOCKS)}")
            if name in results:
                raise ValueError(f"Multiple populations for {name}: analyze replicates in separate output folders")
            path = Path(filename).expanduser().resolve()
            rows = read_population(path, args.smiles_column, args.step)
            if args.expected_count and len(rows) != args.expected_count:
                raise ValueError(f"{path}: expected {args.expected_count} input rows, found {len(rows)}")
            extracted = extract_rows(rows)
            metrics, audit = summarize(extracted)
            if args.require_all_valid and audit["n_used"] != len(rows):
                raise ValueError(f"{path}: only {audit['n_used']}/{len(rows)} rows are valid lignin molecules")
            results[name] = dict(input=str(path), input_sha256=sha256(path), selected_step=args.step,
                                 metrics=metrics, audit=audit, rows=extracted)
        write_outputs(args.output.resolve(), results)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    for name, result in results.items():
        audit = result["audit"]
        print(f"{name}: {audit['n_used']}/{audit['n_input']} molecules used; repeats retained")
        for label, key in PROPERTIES:
            print(f"  {label:18s} {formatted(result['metrics'][key], key)}")
    print(f"Results: {args.output.resolve()}")


if __name__ == "__main__":
    main()
