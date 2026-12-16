import matplotlib.pyplot as plt
import pandas as pd

from regression_utils import (
    OUTPUT_DIR, readInputData, addLagVariables,
    getAnalysisData, fitModels,
)

from heatmap_utils import SEASON_SPECS, getCorrelationTable, makeFigure, saveFigure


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


if __name__ == "__main__":
    envDf, mosDf = readInputData()
    summaryDf = compareSeasons(envDf, mosDf)
    tableDf, sampleSizes = getCorrelationTable(summaryDf, "spearmanRho")
    print("\nSpearman’s ρ between observed and fitted abundance")
    print(tableDf.to_string(float_format="{:.3f}".format))

    # Keep full precision in the CSV. RMSE is on the log10(A + 1) scale.
    columns = ["period", "model", "terms", "n", "spearmanRho",
               "rSquared", "adjustedRSquared", "rmse"]
    summaryDf[columns].to_csv(OUTPUT_DIR / "seasonal-model-comparison.csv",
                              index=False, encoding="utf-8-sig")
    fig = makeFigure(tableDf, sampleSizes)
    saveFigure(fig, OUTPUT_DIR, 4)
    plt.show()
