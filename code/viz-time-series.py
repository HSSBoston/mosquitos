from pathlib import Path
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd

START_DATE = "2017-01-01"
END_DATE   = "2024-12-31"

FIGURE_WIDTH    = 18
AXIS_LABEL_SIZE = 18
TICK_LABEL_SIZE = 15

MOS_COLOR      = "#6A3D9A"
MOS_LINE_COLOR = "#B59ACE"
TEMP_COLOR     = "#D55E00"
HUMIDITY_COLOR = "#009E73"
PRECIP_COLOR   = "#08306B"
DAILY_COLOR    = "#B5B5B5"
MISSING_COLOR  = "#DDDDDD"
YEAR_COLOR     = "#000000"

TEMP     = True
PRECIP   = True
HUMIDITY = True

SHOW_TEMP_ROLLING_MEAN     = True
SHOW_HUMIDITY_ROLLING_MEAN = True
ROLLING_WINDOW             = 7

USE_LOG_ABUNDANCE     = False
SHADE_ALTERNATE_YEARS = False

PRJ_DIR    = Path(__file__).parent
OUTPUT_DIR = PRJ_DIR / "output"

ENV_FILE = OUTPUT_DIR / "neon-environment-by-day.csv"
MOS_FILE = OUTPUT_DIR / "neon-mos-abundance-by-event-multiple-mo.csv"


def requireColumns(data: pd.DataFrame, requiredColumns: list[str], dataName: str):
    missingColumns = [ column for column in requiredColumns
                       if column not in data.columns ]
    if missingColumns:
        raise ValueError(f"Missing required columns in {dataName}: {missingColumns}")


def readInputData():
    envData = pd.read_csv(ENV_FILE)
    mosData = pd.read_csv(MOS_FILE)

    requiredEnvColumns = ["date"]
    if TEMP:     requiredEnvColumns.append("tempMean")
    if HUMIDITY: requiredEnvColumns.append("rhMean")
    if PRECIP:   requiredEnvColumns.append("precipBulk")
    requireColumns(envData, requiredEnvColumns, "environment data")

    requireColumns(mosData,
                   ["eventID", "eventStart", "completePlots", "abundance24h"],
                   "mosquito abundance data")

    envData["date"]       = pd.to_datetime(envData["date"])
    mosData["eventStart"] = pd.to_datetime(mosData["eventStart"])

    envData = envData.loc[
        (envData["date"] >= START_DATE)
        & (envData["date"] <= END_DATE)
    ].copy()

    mosData = mosData.loc[
        (mosData["eventStart"] >= START_DATE)
        & (mosData["eventStart"] <= END_DATE)
    ].copy()

    envData = envData.sort_values("date").reset_index(drop=True)
    mosData = mosData.sort_values("eventStart").reset_index(drop=True)

    mosData["year"] = mosData["eventStart"].dt.year

    if TEMP and SHOW_TEMP_ROLLING_MEAN:
        envData["tempMeanRolling"] = (
            envData["tempMean"]
            .rolling(ROLLING_WINDOW, min_periods=1)
            .mean() )

    if HUMIDITY and SHOW_HUMIDITY_ROLLING_MEAN:
        envData["rhMeanRolling"] = (
            envData["rhMean"]
            .rolling(ROLLING_WINDOW, min_periods=1)
            .mean() )

    return envData, mosData


def addYearGuides(ax, startYear: int, endYear: int):
    if SHADE_ALTERNATE_YEARS:
        for year in range(startYear, endYear + 1):
            if (year - startYear) % 2 == 1:
                ax.axvspan(
                    pd.Timestamp(f"{year}-01-01"),
                    pd.Timestamp(f"{year + 1}-01-01"),
                    alpha=0.06)

    for year in range(startYear + 1, endYear + 1):
        ax.axvline(
            pd.Timestamp(f"{year}-01-01"),
            linewidth=0.6,
            color=YEAR_COLOR, zorder=0)


def makeFigure(envData: pd.DataFrame, mosData: pd.DataFrame):
    startYear = pd.Timestamp(START_DATE).year
    endYear   = pd.Timestamp(END_DATE).year

    panelCount = 1 + TEMP + HUMIDITY + PRECIP

    fig, axes = plt.subplots(
        panelCount,
        1,
        figsize=(FIGURE_WIDTH, 2.3 * panelCount + 1.5),
        sharex=True,
        gridspec_kw={"hspace": 0.14} )

    if panelCount == 1:
        axes = [axes]
    else:
        axes = list(axes)

    panelIndex = 0

    # Mosquito abundance panel

    axMos = axes[panelIndex]
    panelIndex += 1

    for _, yearData in mosData.groupby("year"):
        yearData = yearData.sort_values("eventStart")

        axMos.plot(
            yearData["eventStart"],
            yearData["abundance24h"],
            linewidth=1.0,
            color=MOS_LINE_COLOR)

    axMos.scatter(
        mosData["eventStart"],
        mosData["abundance24h"],
        s=32,
        zorder=3,
        color=MOS_COLOR)

    if USE_LOG_ABUNDANCE:
        axMos.set_yscale("symlog", linthresh=10)
    else:
        axMos.set_yticks([0, 1000, 2000, 3000])

    axMos.set_ylabel("Mosquito\nabundance (24h)")


    # Temperature panel

    if TEMP:
        axTemp = axes[panelIndex]
        panelIndex += 1

        axTemp.plot(
            envData["date"],
            envData["tempMean"],
            linewidth=0.8,
            color=DAILY_COLOR)

        if SHOW_TEMP_ROLLING_MEAN:
            axTemp.plot(
                envData["date"],
                envData["tempMeanRolling"],
                linewidth=1.8,
                color=TEMP_COLOR)

        axTemp.set_ylabel("Temperature\n(°C)")

    # Relative humidity panel

    if HUMIDITY:
        axHumidity = axes[panelIndex]
        panelIndex += 1

        axHumidity.plot(
            envData["date"],
            envData["rhMean"],
            linewidth=0.8,
            color=DAILY_COLOR)

        if SHOW_HUMIDITY_ROLLING_MEAN:
            axHumidity.plot(
                envData["date"],
                envData["rhMeanRolling"],
                linewidth=1.8,
                color=HUMIDITY_COLOR)

        axHumidity.set_ylabel("Relative\nhumidity (%)")

    # Precipitation panel

    if PRECIP:
        axPrecip = axes[panelIndex]
        panelIndex += 1

        validPrecip = envData["precipBulk"].notna()

        # Shade consecutive missing days to the edges of the daily bars.
        # Recorded zeros remain unshaded.
        dates = pd.date_range(START_DATE, END_DATE, freq="D")
        missing = envData.set_index("date")["precipBulk"].reindex(dates).isna()
        starts = dates[missing & ~missing.shift(1, fill_value=False)]
        ends = dates[missing & ~missing.shift(-1, fill_value=False)]
        halfDay = pd.Timedelta(hours=12)
        for start, end in zip(starts, ends):
            axPrecip.axvspan(start - halfDay, end + halfDay,
                             facecolor=MISSING_COLOR, edgecolor="none", zorder=-1)

        axPrecip.bar(
            envData.loc[validPrecip, "date"],
            envData.loc[validPrecip, "precipBulk"],
            width=1.0,
            align="center",
            color=PRECIP_COLOR)

        axPrecip.set_ylabel("Precipitation\n(mm)")

    # Shared formatting

    for ax in axes:
        ax.tick_params(labelsize=TICK_LABEL_SIZE)
        ax.yaxis.label.set_size(AXIS_LABEL_SIZE)
        ax.yaxis.labelpad = 10
        addYearGuides(ax, startYear, endYear)

        ax.set_xlim(pd.Timestamp(START_DATE), pd.Timestamp(END_DATE))

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    axes[-1].set_xlabel("Date", fontsize=AXIS_LABEL_SIZE)
    axes[-1].xaxis.set_major_locator( mdates.YearLocator() )
    axes[-1].xaxis.set_major_formatter( mdates.DateFormatter("%Y") )

    fig.align_ylabels(axes)
    fig.subplots_adjust(left=0.107, right=0.988, bottom=0.087,
                        top=0.98)

    return fig


if __name__ == "__main__":
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    envDf, mosDf = readInputData()
    fig = makeFigure(envDf, mosDf)

    fig.savefig(
        OUTPUT_DIR / "neon-seasonal-mosquito-weather-timeseries.png",
        dpi=600)
    fig.savefig(OUTPUT_DIR / "neon-seasonal-mosquito-weather-timeseries.pdf")

    plt.show()
