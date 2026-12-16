"""Shared single-column heatmaps for the seasonal and validation analyses."""
import matplotlib.pyplot as plt
import numpy as np

from regression_utils import MODEL_SPECS

# Inclusive start and end months, repeated each year.
SEASON_SPECS = [
    ("Full period", 1, 12),
    ("May–Sep",    5,  9),
    ("Jun–Sep",    6,  9),
    ("Jun–Aug",    6,  8),
]

# Markers match Figure 3. Cell shading represents Spearman's rho only.
MODEL_COLORS = {
    "T": "#D55E00", "H": "#009E73", "P": "#08306B",
    "T + H": "#977000", "T + P": "#A33665", "T + H + P": "#6A3D9A",
}
# Single-column manuscript layout.
FIGURE_SIZE = (12, 7.65)
HEADER_SIZE = 22
SAMPLE_SIZE = 22
MODEL_SIZE = 29
VALUE_SIZE = 28
SCALE_TICK_SIZE = 21
SCALE_LABEL_SIZE = 28


def getCorrelationTable(summary, valueColumn):
    """Keep only Figure 3 models, excluding baselines and self-comparisons."""
    models = [name for name, _ in MODEL_SPECS]
    periods = [name for name, _, _ in SEASON_SPECS]
    rows = summary.loc[summary["model"].isin(models) & summary["period"].isin(periods)]
    table = rows.pivot(index="model", columns="period", values=valueColumn)
    table = table.reindex(index=models, columns=periods)
    if not table.abs().le(1).all().all():
        raise ValueError("Expected one valid correlation per model and period.")
    sizes = rows.groupby("period")["n"]
    if rows["n"].isna().any() or not sizes.nunique().eq(1).all():
        raise ValueError("All six models must use the same sample size per period.")
    return table, sizes.first().reindex(periods)


def makeFigure(table, sampleSizes):
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    fig.subplots_adjust(left=0.19, right=0.847, bottom=0.04, top=0.862)
    values = table.to_numpy()
    rows, cols = values.shape
    # A fixed scale makes the same rho the same color in both figures.
    image = ax.imshow(values, aspect="auto", interpolation="nearest",
                      cmap="RdBu", vmin=-1, vmax=1)

    ax.set_xticks(range(cols), table.columns, fontsize=HEADER_SIZE, weight="bold")
    modelLabels = [name.replace(" ", "") for name in table.index]
    ax.set_yticks(range(rows), modelLabels, fontsize=MODEL_SIZE, weight="bold")
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=42)
    ax.tick_params(axis="y", length=0, pad=28)
    for j, period in enumerate(table.columns):
        ax.text(j, 1.025, f"n = {sampleSizes[period]}",
                transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=SAMPLE_SIZE, color="#364352")

    for i, model in enumerate(table.index):
        ax.scatter(-0.025, i, transform=ax.get_yaxis_transform(), clip_on=False,
                   s=195, color=MODEL_COLORS[model], edgecolors="none")
        for j, value in enumerate(values[i]):
            color = "white" if abs(value) >= 0.62 else "#101C2C"
            ax.text(j, i, f"{value:.3f}".replace("-", "−"), ha="center", va="center",
                    fontsize=VALUE_SIZE, weight="bold", color=color)

    for x in np.arange(0.5, cols - 1):
        ax.axvline(x, color="white", linewidth=2)
    for y in np.arange(0.5, rows - 1):
        ax.axhline(y, color="white", linewidth=2)
    for spine in ax.spines.values():
        spine.set_visible(False)

    cax = fig.add_axes([0.866, ax.get_position().y0, 0.021, ax.get_position().height])
    bar = fig.colorbar(image, cax=cax)
    bar.set_ticks(np.linspace(-1, 1, 5))
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=SCALE_TICK_SIZE, length=0, pad=5)
    bar.set_label("Spearman’s ρ", fontsize=SCALE_LABEL_SIZE, labelpad=2)
    return fig


def saveFigure(fig, outputDir, number):
    fig.savefig(outputDir / f"Figure-{number}.png", dpi=600)
    fig.savefig(outputDir / f"Figure-{number}.pdf")
