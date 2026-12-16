"""Reproduce the within-population Pearson correlations in Figure 2D.

This version of score.py retains the single-cell Pearson calculation for
the four plotted factors and omits the exploratory scores and other tests.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "results"
FACTORS = ["Zeb2", "Foxo1", "Tbx21", "Eomes"]
POPULATIONS = {
    "mNK": "Mature NK",
    "ILC1": "ILC1",
    "EOMES_pos_NK_neg": "Eomes⁺ NK⁻ precursor",
    "intermediate_ILC": "Intermediate ILC",
    "ILCP": "ILCP",
    "ILC2P": "ILC2P",
    "EILP": "EILP",
    "sEILP2": "sEILP2",
    "Rorc_APC": "Rorc⁺ APC",
}


def read_data():
    tables = [
        pd.read_csv(DATA / (name + ".csv.gz"), index_col="cell_barcode")
        for name in ["cell_metadata", "selected_gene_expression_SCT", "Foxo1"]
    ]
    meta = tables[0]
    for table in tables:
        if (not table.index.is_unique or table.index.hasnans
                or set(table.index) != set(meta.index)):
            raise ValueError("All input files must have the same unique cell barcodes.")
    # Concatenation aligns rows by barcode even if the input orders differ.
    frame = pd.concat(tables, axis=1)
    if len(frame) != 19961 or frame["sample"].nunique() != 3:
        raise ValueError("Expected 19,961 GSE256395 cells from three samples.")
    if set(frame["annotated_clusters"]) != set(POPULATIONS):
        raise ValueError("The nine expected population labels are required.")
    values = frame[["Klf2", *FACTORS]].to_numpy()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Expected finite, nonnegative log1p SCT expression.")
    return frame


def correlations(frame):
    """Pool the three samples within each population, keeping all zeros."""
    rows = []
    for group in POPULATIONS:
        cells = frame.loc[frame["annotated_clusters"] == group, ["Klf2", *FACTORS]]
        r = cells.corr(method="pearson").loc[FACTORS, "Klf2"]
        rows.append({"population": group, "n_cells": len(cells), **r.to_dict()})
    table = pd.DataFrame(rows).set_index("population")
    if table[FACTORS].isna().any().any():
        raise ValueError("Undefined correlation. Check for constant gene expression.")
    return table


def draw_heatmap(table):
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 11, "font.family": "DejaVu Sans"})
    palette = LinearSegmentedColormap.from_list("div", ["#397297", "#fafafa", "#a42b48"])
    norm = TwoSlopeNorm(vmin=-0.30, vcenter=0, vmax=0.30)
    matrix = table.loc[list(POPULATIONS), FACTORS].to_numpy()
    fig = plt.figure(figsize=(6.35, 5.95))
    ax = fig.add_axes([0.405, 0.150, 0.57, 0.69])
    im = ax.imshow(matrix, cmap=palette, norm=norm, aspect="auto")
    for (row, col), value in np.ndenumerate(matrix):
        text_color = "white" if np.mean(palette(norm(value))[:3]) < .53 else "#162637"
        # Suppress negative zero in the labels only. The CSV keeps full precision.
        label = format(0 if abs(value) < .005 else value, ".2f").replace("-", "−")
        ax.text(col, row, label, ha="center", va="center", color=text_color)
    ax.set_xticks(range(len(FACTORS)), FACTORS, fontstyle="italic")
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(POPULATIONS)), list(POPULATIONS.values()))
    ax.tick_params(length=0, pad=7)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title(r"Pearson correlation $r$ with $Klf2$", fontsize=13, weight="bold", pad=16)
    bar = fig.colorbar(im, cax=fig.add_axes([.443, .078, .494, .028]),
                       orientation="horizontal")
    bar.set_ticks([-.30, -.15, 0, .15, .30], labels=["−0.30", "−0.15", "0", "0.15", "0.30"])
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, pad=6, labelsize=10)
    fig.savefig(OUT / "Fig2D_pearson.pdf")
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    result = correlations(read_data())
    result.to_csv(OUT / "Fig2D_pearson.csv")
    draw_heatmap(result)
    print(result.to_string())
