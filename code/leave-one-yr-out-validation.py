import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import spearmanr
from regression_utils import MODEL_SPECS, OUTPUT_DIR, readInputData, addLagVariables

PERIODS = [("Full period", 1, 12), ("May–Sep", 5, 9),
           ("Jun–Sep", 6, 9), ("Jun–Aug", 6, 8)]
WEATHER = ["tempMean7d", "rhMean7d", "precipSum14d"]


def design(data, train):
    raw = data[WEATHER].copy()
    raw["precipSum14d"] = np.log10(raw["precipSum14d"] + 1)
    training = raw.loc[train]
    z = (raw - training.mean()) / training.std()
    z.columns = ["zTemp", "zHumidity", "zPrecip"]
    z["tempHumidity"] = z.zTemp * z.zHumidity
    z["tempPrecip"] = z.zTemp * z.zPrecip
    z["const"] = 1.0
    return z


def evaluate(data, period):
    years = data.eventStart.dt.year
    y = np.log10(data.abundance24h + 1)
    predictions = data[["eventID", "eventStart"]].copy()
    predictions.insert(0, "period", period)
    predictions["observedLog"] = y
    # A simple calendar benchmark with one annual sine/cosine pair.
    dates = data.eventStart.dt
    angle = 2 * np.pi * (dates.dayofyear - 1) / np.where(dates.is_leap_year, 366, 365)
    calendar = pd.DataFrame({"const": 1.0, "sin": np.sin(angle), "cos": np.cos(angle)},
                            index=data.index)
    for year in sorted(years.unique()):
        test = years == year
        train = ~test
        z = design(data, train)
        predictions.loc[test, "trainingMean"] = y[train].mean()
        seasonal = sm.OLS(y[train], calendar.loc[train]).fit()
        predictions.loc[test, "calendar"] = seasonal.predict(calendar.loc[test])
        for model, terms in MODEL_SPECS + [("calendar + T", ["zTemp"]),
                                         ("calendar + T + H + P", dict(MODEL_SPECS)["T + H + P"])]:
            x = z[["const"] + terms]
            if model.startswith("calendar +"):
                x = x.join(calendar[["sin", "cos"]])
            fit = sm.OLS(y[train], x.loc[train]).fit()
            if fit.model.rank != x.shape[1]:
                raise ValueError(f"Rank deficient: {period}, {year}, {model}")
            predictions.loc[test, model] = fit.predict(x.loc[test])
    if predictions.isna().any().any() or predictions.eventID.duplicated().any():
        raise ValueError("Check held-out events")
    rows = []
    # Average errors over events, giving each event equal weight.
    for model in predictions.columns[3:]:
        pred = predictions[model]
        error = pred - y
        rows.append(dict(period=period, model=model, n=len(y), folds=years.nunique(),
                         rho=spearmanr(y, pred).statistic if model != "trainingMean" else np.nan,
                         rmse=np.sqrt((error**2).mean()), mae=error.abs().mean()))
    return predictions, pd.DataFrame(rows)


if __name__ == "__main__":
    env, mos = readInputData()
    data = addLagVariables(env, mos).dropna(subset=["abundance24h"] + WEATHER)
    predictions, summaries = [], []
    for name, first, last in PERIODS:
        subset = data.loc[data.eventStart.dt.month.between(first, last)]
        p, s = evaluate(subset, name)
        print(name, subset.eventStart.dt.year.value_counts().sort_index().to_dict())
        predictions.append(p)
        summaries.append(s)
    summary = pd.concat(summaries, ignore_index=True)
    print(summary.round(4).to_string(index=False))
    summary.to_csv(OUTPUT_DIR / "year-validation-summary.csv", index=False, encoding="utf-8-sig")
    pd.concat(predictions).to_csv(OUTPUT_DIR / "year-validation-predictions.csv",
                                  index=False, encoding="utf-8-sig")
