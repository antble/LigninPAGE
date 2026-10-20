"""Plot REINVENT lignin population convergence.
"""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    import tomllib
except ImportError:
    import tomli as tomllib


# Input file and plot options
CSV_FILES = "RL_Miscanthus_1.csv"
CONFIG_FILE = "RL_Miscanthus.toml"
OUTPUT_FILE = "rl_convergence.png"
START_STEP = None
END_STEP = None
SHOW_PDI = False #True


# ---------------------------------------------------------------------
# Manuscript color system
# ---------------------------------------------------------------------

BLUE   = "#2F5D8A"
CORAL  = "#C65F56"
ORANGE = "#D9882F"
GREEN  = "#3F8F3F"
PURPLE = "#8E5EA2"
TEAL   = "#0F6F6F"
SLATE  = "#5F748A"
GREY   = "#7A7A7A"


# ---------------------------------------------------------------------
# Target parameters read from the RL TOML
# ---------------------------------------------------------------------

TARGET_KEYS = {
    "target_s_fraction": 0.0,
    "target_g_fraction": 0.0,
    "target_h_fraction": 0.0,
    "target_beta_o_4_fraction": 0.0,
    "target_beta_5_fraction": 0.0,
    "target_beta_beta_fraction": 0.0,
    "target_5_5_fraction": 0.0,
    "target_4_o_5_fraction": 0.0,
    "target_beta_1_fraction": 0.0,
    "target_alpha_o_4_fraction": 0.0,
    "target_mn": 0.0,
    "target_mw": 0.0,
    "target_pdi": 0.0,
    "molecular_weight_tolerance": 0.0,
    "target_branching_index": 0.0,
    "branching_tolerance": 0.0,
    "tolerance": 0.0,
    "linkage_tolerance": 0.0,
}


def load_targets(path):
    with open(path, "rb") as f:
        cfg = tomllib.load(f)

    params = {}
    for stage in cfg.get("stage", []):
        for comp in stage.get("scoring", {}).get("component", []):
            for name in ("LigninPopulationTarget", "LigninPDITarget", "LigninSchulzZimm"):
                for ep in comp.get(name, {}).get("endpoint", []):
                    params.update(ep.get("params", {}))

    targets = TARGET_KEYS.copy()
    for key in targets:
        if key in params:
            targets[key] = params[key]

    if not params:
        raise ValueError(f"No lignin population targets found in {path}")

    return targets


# ---------------------------------------------------------------------
# REINVENT CSV repair
#
# Some REINVENT runs append population metadata values before the CSV
# header contains their names. Keep this small repair because the plots
# depend on those batch_* columns.
# ---------------------------------------------------------------------

LINKAGES = ("beta-O-4", "beta-5", "beta-beta", "5-5", "4-O-5", "beta-1", "alpha-O-4")

METADATA_FIELDS = (
    "batch_h_fraction", "batch_g_fraction", "batch_s_fraction",
    "h_count", "g_count", "s_count",
    *(f"{x}_count" for x in LINKAGES),
    *(f"batch_{x}_fraction" for x in LINKAGES),
    "mol_weight", "batch_mn", "batch_mw", "branching_index",
    "branching_monomer_rings", "batch_branching_index", "all_tolerances_met",
)

# Fallback order from the current run if the companion log is unavailable.
FALLBACK_ORDER = (
    "batch_beta-beta_fraction", "branching_index", "beta-beta_count",
    "mol_weight", "beta-5_count", "batch_5-5_fraction", "batch_mw",
    "5-5_count", "batch_mn", "batch_beta-O-4_fraction", "h_count",
    "g_count", "batch_alpha-O-4_fraction", "beta-O-4_count", "beta-1_count",
    "batch_beta-5_fraction", "4-O-5_count", "batch_s_fraction",
    "alpha-O-4_count", "branching_monomer_rings", "batch_beta-1_fraction",
    "batch_h_fraction", "all_tolerances_met", "batch_4-O-5_fraction",
    "batch_branching_index", "s_count", "batch_g_fraction",
)


def metadata_order_from_log(csv_path, component):
    csv_path = Path(csv_path)
    log_path = csv_path.with_name(f"{csv_path.stem.rsplit('_', 1)[0]}.log")

    if log_path.exists():
        with open(log_path, encoding="utf-8", errors="replace") as f:
            for line in f:
                positions = {name: line.find(f"{name} ({component})") for name in METADATA_FIELDS}
                if all(pos >= 0 for pos in positions.values()):
                    return tuple(sorted(positions, key=positions.get))

    return FALLBACK_ORDER


def read_reinvent_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f)
        header = next(reader)

        population_col = next(
            (
                c for c in header
                if c.startswith(("batch_s_fraction (", "batch_mn (", "branching_index ("))
                and "Ban unwanted" not in c
                and "Valid SMILES reporting" not in c
            ),
            None,
        )

        component = (
            population_col.rsplit(" (", 1)[1][:-1]
            if population_col
            else next(
                (c for c in header if c.startswith("Population_") and not c.endswith("(raw)")),
                "Population_SGH_Target",
            )
        )

        expected = {f"{name} ({component})" for name in METADATA_FIELDS}
        header_complete = expected.issubset(header)

        if header_complete:
            expanded_header = header
            suffix_start = len(header)
            metadata_header = []
        else:
            ban_indices = [
                i for i, c in enumerate(header)
                if "(Ban unwanted lignin features)" in c
            ]
            suffix_start = min(ban_indices, default=len(header))
            order = metadata_order_from_log(path, component)
            metadata_header = [f"{name} ({component})" for name in order]
            expanded_header = header[:suffix_start] + metadata_header + header[suffix_start:]

        rows = []
        for line_number, row in enumerate(reader, start=2):
            # Normal row using the original header.
            if len(row) == len(header):
                rows.append(row[:suffix_start] + [""] * len(metadata_header) + row[suffix_start:])

            # Legacy row containing the appended population metadata.
            elif len(row) == len(expanded_header):
                rows.append(row)

            else:
                raise pd.errors.ParserError(
                    f"Cannot align row {line_number} in {path}: "
                    f"expected {len(header)} or {len(expanded_header)} fields, saw {len(row)}"
                )

    df = pd.DataFrame(rows, columns=expanded_header)

    for col in df.columns:
        numeric = pd.to_numeric(df[col], errors="coerce")
        populated = df[col].notna() & df[col].ne("")
        if populated.any() and numeric[populated].notna().all():
            df[col] = numeric

    return df


def metric_column(df, metric):
    metric = metric.lower()
    return next(
        (
            col for col in df.columns
            if col.lower() == metric
            or col.lower().startswith(f"{metric} (")
            or f"{metric} (" in col.lower()
        ),
        None,
    )


def per_step(df):
    """One numeric batch value per RL step."""
    batch_cols = [c for c in df.columns if c.startswith("batch_")]

    # Convert "None", empty strings, etc. to NaN
    df[batch_cols] = df[batch_cols].apply(
        pd.to_numeric, errors="coerce"
    )

    return (
        df.groupby("step", sort=True)[batch_cols]
        .first()
        .reset_index()
    )
# ---------------------------------------------------------------------
# Plot helpers
# ---------------------------------------------------------------------

def smooth(values, window=9):
    values = pd.to_numeric(values, errors="coerce")
    return values.rolling(
        window,
        center=True,
        min_periods=1
    ).mean()

def target_band(ax, target, tolerance, color):
    ax.axhline(target, color=color, linestyle=(0, (4, 3)), linewidth=0.9, alpha=0.70)
    if tolerance > 0:
        ax.axhspan(target - tolerance, target + tolerance, color=color, alpha=0.07)


def plot_series(ax, x, y, color, label, window=9):
    ax.plot(x, y, color=color, linewidth=0.55, alpha=0.30)
    ax.plot(x, smooth(y, window), color=color, linewidth=1.5, label=label)
    
def style_axis(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", width=0.6, length=3)


# ---------------------------------------------------------------------
# Main 2×2 manuscript figure
# ---------------------------------------------------------------------

def plot_convergence(
    step_df,
    targets,
    out_path,
    *,
    start_step: int | None = None,
    end_step: int | None = None,
    show_pdi: bool = True,
):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    if start_step is not None:
        step_df = step_df[step_df["step"] >= start_step]
    if end_step is not None:
        step_df = step_df[step_df["step"] <= end_step]
    if step_df.empty:
        raise ValueError(
            f"No data found between RL steps {start_step} and {end_step}"
        )

    fig, axes = plt.subplots(2, 2, figsize=(10.2, 5.2))
    steps = step_df["step"]

    for ax in axes.flat:
        style_axis(ax)

    # a. Monomer composition
    ax = axes[0, 0]
    monomers = [
        ("S", "batch_s_fraction", targets["target_s_fraction"], BLUE),
        ("G", "batch_g_fraction", targets["target_g_fraction"], CORAL),
        ("H", "batch_h_fraction", targets["target_h_fraction"], GREEN),
    ]
    for label, metric, target, color in monomers:
        col = metric_column(step_df, metric)
        if col:
            plot_series(ax, steps, step_df[col], color, label)
            target_band(ax, target, targets["tolerance"], color)

    ax.set_title("Monomer composition")
    ax.set_ylabel("Monomer fraction")
    ax.set_xlabel("RL step")
    ax.set_ylim(0, 1)
    ax.legend(frameon=False, ncol=3, loc="upper right")
    ax.text(-0.12, 1.08, "A", transform=ax.transAxes, fontweight="bold", fontsize=11)

    # b. Linkage distribution
    ax = axes[0, 1]
    linkages = [
        (r"$\beta$-O-4", "batch_beta-O-4_fraction", targets["target_beta_o_4_fraction"], BLUE),
        (r"$\beta$-5",   "batch_beta-5_fraction", targets["target_beta_5_fraction"], ORANGE),
        (r"$\beta$-$\beta$", "batch_beta-beta_fraction", targets["target_beta_beta_fraction"], CORAL),
        ("5-5",   "batch_5-5_fraction", targets["target_5_5_fraction"], PURPLE),
        ("4-O-5", "batch_4-O-5_fraction", targets["target_4_o_5_fraction"], SLATE),
        (r"$\beta$-1", "batch_beta-1_fraction", targets["target_beta_1_fraction"], TEAL),
        (r"$\alpha$-O-4", "batch_alpha-O-4_fraction", targets["target_alpha_o_4_fraction"], GREY),
    ]
    for label, metric, target, color in linkages:
        col = metric_column(step_df, metric)
        if col:
            plot_series(ax, steps, step_df[col], color, label)
            if target > 0:
                target_band(ax, target, targets["linkage_tolerance"], color)

    ax.set_title("Linkage distribution")
    ax.set_ylabel("Linkage fraction")
    ax.set_xlabel("RL step")
    ax.set_ylim(0, 1)
    ax.legend(frameon=False, ncol=4, loc="upper right")
    ax.text(-0.12, 1.08, "B", transform=ax.transAxes, fontweight="bold", fontsize=11)

    # c. Molecular weight + dispersity
    ax = axes[1, 0]
    mn_col = metric_column(step_df, "batch_mn")
    mw_col = metric_column(step_df, "batch_mw")
    mw_tol = targets["molecular_weight_tolerance"]

    if mn_col:
        plot_series(ax, steps, step_df[mn_col], BLUE, r"$M_n$")
        target_band(ax, targets["target_mn"], mw_tol, BLUE)

    if mw_col:
        plot_series(ax, steps, step_df[mw_col], CORAL, r"$M_w$")
        target_band(ax, targets["target_mw"], mw_tol, CORAL)

    ax.set_title(
        "Molecular weight and polydispersity"
        if show_pdi
        else "Molecular weight"
    )
    ax.set_ylabel("Molecular weight (Da)")
    ax.set_xlabel("RL step")

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = [], []
    if show_pdi:
        ax2 = ax.twinx()
        ax2.spines["top"].set_visible(False)

        if mn_col and mw_col:
            pdi = step_df[mw_col] / step_df[mn_col].replace(0, np.nan)
            plot_series(ax2, steps, pdi, TEAL, "Đ")

            pdi_target = targets["target_pdi"]
            if pdi_target <= 0 and targets["target_mn"] > 0:
                pdi_target = targets["target_mw"] / targets["target_mn"]

            if pdi_target > 0:
                ax2.axhline(pdi_target, color=TEAL, linestyle=(0, (4, 3)), linewidth=0.8, alpha=0.55)

        ax2.set_ylabel("Polydispersity, Đ")
        h2, l2 = ax2.get_legend_handles_labels()

    ax.legend(h1 + h2, l1 + l2, frameon=False, ncol=3, loc="upper right")
    ax.text(-0.12, 1.08, "C", transform=ax.transAxes, fontweight="bold", fontsize=11)

    # d. Branching coefficient
    ax = axes[1, 1]
    col = metric_column(step_df, "batch_branching_index")

    if col:
        plot_series(ax, steps, step_df[col], GREEN, "branching coefficient")
        target_band(
            ax,
            targets["target_branching_index"],
            targets["branching_tolerance"],
            GREEN,
        )

    ax.set_title("Branching coefficient")
    ax.set_ylabel("Branching coefficient")
    ax.set_xlabel("RL step")
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, loc="upper right")
    ax.text(-0.12, 1.08, "D", transform=ax.transAxes, fontweight="bold", fontsize=11)

    fig.subplots_adjust(
        left=0.09,
        right=0.93,
        bottom=0.11,
        top=0.88,
        wspace=0.32,
        hspace=0.42,
    )

    out = Path(out_path)
    pdf_path = out.with_suffix(".pdf")
    png_path = out.with_suffix(".png")
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=1200, bbox_inches="tight")
    print(f"Saved: {pdf_path}")
    print(f"Saved: {png_path}")
    plt.show()


# LOAD DATA AND PLOT
print(f"Loading {CSV_FILES}...")
df = read_reinvent_csv(CSV_FILES)
step_df = per_step(df)
targets = load_targets(CONFIG_FILE)

plot_convergence(
    step_df,
    targets,
    OUTPUT_FILE,
    start_step=START_STEP,
    end_step=END_STEP,
    show_pdi=SHOW_PDI,
)
