"""Figure 5. Plot pooled leave-one-year-out correlations from the saved CSV."""
import matplotlib.pyplot as plt
import pandas as pd

from regression_utils import OUTPUT_DIR
from heatmap_utils import getCorrelationTable, makeFigure, saveFigure


if __name__ == "__main__":
    summaryFile = OUTPUT_DIR / "year-validation-summary.csv"
    if not summaryFile.is_file():
        raise FileNotFoundError(
            f"Run leave-one-yr-out-validation.py first to create {summaryFile}")

    summaryDf = pd.read_csv(summaryFile, encoding="utf-8-sig")
    tableDf, sampleSizes = getCorrelationTable(summaryDf, "rho")
    print("Spearman’s ρ between observed and held-out predicted abundance")
    print(tableDf.to_string(float_format="{:.3f}".format))

    fig = makeFigure(tableDf, sampleSizes)
    saveFigure(fig, OUTPUT_DIR, 5)
    plt.show()
