import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from regression_utils import (
    MODEL_SPECS, OUTPUT_DIR, readInputData, addLagVariables,
    getAnalysisData, fitModels,
)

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
FIGURE_SIZE = (12, 6.3)
LABEL_SIZE = 16
VALUE_SIZE = 17


def compareSeasons(envData, mosData):
    # A June event can depend on May weather. Restrict only event dates.
    lagData = addLagVariables(envData, mosData)
    months = lagData["eventStart"].dt.month
    summaries = []

    for name, firstMonth, lastMonth in SEASON_SPECS:
        subset = lagData.loc[months.between(firstMonth, lastMonth)]
        # Select common cases and standardize within each period before refitting.
        analysis = getAnalysisData(subset)
        summary, _, _ = fitModels(analysis)
        summary.insert(0, "period", name)
        summaries.append(summary)
        print(f"{name}: {len(analysis)} of {len(subset)} events retained")

    return pd.concat(summaries, ignore_index=True)


def getCorrelationTable(summary):
    models = [name for name, _ in MODEL_SPECS]
    periods = [name for name, _, _ in SEASON_SPECS]
    table = summary.pivot(index="model", columns="period", values="spearmanRho")
    return table.loc[models, periods]


def makeFigure(table, sampleSizes):
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)
    fig.subplots_adjust(left=0.18, right=0.875, bottom=0.045, top=0.84)
    values = table.to_numpy()
    rows, cols = values.shape
    # Preserve signed correlations if later data include negative values.
    hasNegative = (values < 0).any()
    image = ax.imshow(values, aspect="auto", interpolation="nearest",
                      cmap="RdBu" if hasNegative else "Blues",
                      vmin=-1 if hasNegative else 0, vmax=1)

    ax.set_xticks(range(cols), table.columns, fontsize=LABEL_SIZE, weight="bold")
    modelLabels = [name.replace(" ", "") for name in table.index]
    ax.set_yticks(range(rows), modelLabels, fontsize=LABEL_SIZE, weight="bold")
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=32)
    ax.tick_params(axis="y", length=0, pad=23)
    for j, period in enumerate(table.columns):
        ax.text(j, 1.025, f"n = {sampleSizes[period]}",
                transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=LABEL_SIZE - 2, color="#364352")

    for i, model in enumerate(table.index):
        ax.scatter(-0.022, i, transform=ax.get_yaxis_transform(), clip_on=False,
                   s=90, color=MODEL_COLORS[model], edgecolors="none")
        for j, value in enumerate(values[i]):
            color = "white" if abs(value) >= 0.62 else "#101C2C"
            ax.text(j, i, f"{value:.3f}", ha="center", va="center",
                    fontsize=VALUE_SIZE, color=color)

    for x in np.arange(0.5, cols - 1):
        ax.axvline(x, color="white", linewidth=2)
    for y in np.arange(0.5, rows - 1):
        ax.axhline(y, color="white", linewidth=2)
    for spine in ax.spines.values():
        spine.set_visible(False)

    cax = fig.add_axes([0.90, 0.045, 0.018, 0.795])
    bar = fig.colorbar(image, cax=cax)
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=LABEL_SIZE - 3, length=0, pad=5)
    bar.set_label("Spearman’s ρ", fontsize=LABEL_SIZE, labelpad=8)
    return fig


if __name__ == "__main__":
    envDf, mosDf = readInputData()
    summaryDf = compareSeasons(envDf, mosDf)
    tableDf = getCorrelationTable(summaryDf)
    sampleSizes = summaryDf.groupby("period")["n"].first()
    print("\nSpearman’s ρ between observed and fitted abundance")
    print(tableDf.to_string(float_format="{:.3f}".format))

    # Keep full precision in the CSV. RMSE is on the log10(A + 1) scale.
    columns = ["period", "model", "terms", "n", "spearmanRho",
               "rSquared", "adjustedRSquared", "rmse"]
    summaryDf[columns].to_csv(OUTPUT_DIR / "seasonal-model-comparison.csv",
                              index=False, encoding="utf-8-sig")
    fig = makeFigure(tableDf, sampleSizes)
    fig.savefig(OUTPUT_DIR / "Figure-4.png", dpi=600)
    plt.show()
