"""Generate Figure 3 and export the full-period regression results."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from regression_utils import (
    MODEL_SPECS,
    OUTPUT_DIR,
    readInputData,
    addLagVariables,
    getAnalysisData,
    fitModels,
)


# Keep the original 13:8 aspect ratio at any export size.
FIGURE_WIDTH = 15.6
AXIS_LABEL_SIZE = 19
TICK_LABEL_SIZE = 15
MODEL_LABEL_SIZE = 20
STAT_LABEL_SIZE = 16
MODEL_COLORS = {
    "T":         "#D55E00",
    "H":         "#009E73",
    "P":         "#08306B",
    "T + H":     "#977000",
    "T + P":     "#A33665",
    "T + H + P": "#6A3D9A",
}


def makeFigure(
    analysisData: pd.DataFrame,
    summaryData: pd.DataFrame,
    fittedData: dict):

    fig, axes = plt.subplots(
        2, 3, figsize=(FIGURE_WIDTH, FIGURE_WIDTH * 8 / 13),
        sharex=True, sharey=True)
    observedLog = analysisData["logAbundance"]

    # Give all six models identical limits on both axes.
    values = np.concatenate([observedLog.to_numpy()] +
                            [v.to_numpy() for v in fittedData.values()])
    padding = (values.max() - values.min()) * 0.05
    limits = (values.min() - padding, values.max() + padding)
    results = summaryData.set_index("model")

    for ax, (modelName, _) in zip(axes.flat, MODEL_SPECS):
        color = MODEL_COLORS[modelName]
        row = results.loc[modelName]
        ax.plot(limits, limits, linewidth=1.3, linestyle="--",
                color="0.62", zorder=1)
        ax.scatter(fittedData[modelName], observedLog, s=50, alpha=0.82,
                   color=color, edgecolors="white", linewidths=0.45, zorder=2)
        ax.set(xlim=limits, ylim=limits)
        ax.tick_params(labelsize=TICK_LABEL_SIZE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        # Reserve a header above the points so no annotation hides data.
        ax.text(0, 1.035, modelName, transform=ax.transAxes,
                fontsize=MODEL_LABEL_SIZE, fontweight="bold", va="bottom")
        ax.text(1, 1.035,
                f"ρ = {row['spearmanRho']:.3f}    n = {int(row['n'])}",
                transform=ax.transAxes, ha="right", va="bottom",
                fontsize=STAT_LABEL_SIZE)

    scale = r"$\log_{10}(\mathrm{abundance}_{24\,\mathrm{h}} + 1)$"
    fig.supxlabel("Fitted mosquito abundance\n" + scale,
                  fontsize=AXIS_LABEL_SIZE, x=0.55, y=0.012)
    fig.supylabel("Observed mosquito abundance\n" + scale,
                  fontsize=AXIS_LABEL_SIZE, x=0.009, y=0.54)
    fig.subplots_adjust(left=0.099, right=0.988, bottom=0.140, top=0.93,
                        wspace=0.10, hspace=0.24)
    return fig


if __name__ == "__main__":
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    envDf, mosDf = readInputData()
    mosDf = addLagVariables(envDf, mosDf)
    analysisDf = getAnalysisData(mosDf)
    summaryDf, coefficientDf, fittedData = fitModels(analysisDf)

    print(f"Mosquito events from 2017–2024: {len(mosDf)}")
    print(f"Events used in all six models: {len(analysisDf)}")
    print()

    displayColumns = [
        "model",
        "terms",
        "n",
        "spearmanRho",
        "rSquared", "adjustedRSquared",
        "beta0", "beta1", "beta2", "beta3", "beta4", "beta5" ]

    print(summaryDf.loc[:, displayColumns].round(4).to_string(index=False))

    summaryDf.to_csv(     OUTPUT_DIR / "neon-mosquito-model-comparison.csv",   index=False )
    coefficientDf.to_csv( OUTPUT_DIR / "neon-mosquito-model-coefficients.csv", index=False )

    fig = makeFigure(analysisDf, summaryDf, fittedData)
    fig.savefig(OUTPUT_DIR / "Figure-3.png", dpi=600)
    plt.show()
