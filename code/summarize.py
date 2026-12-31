"""Totals, percentage changes and 95% intervals from the screening runs.

    python summarize.py <runs.csv or .csv.gz> <sensitivity_runs.csv or .csv.gz> <output folder>

Writes statewide_screening_change.csv (Table 3), district_screening.csv (Table S2) and sensitivity.csv (Tables 4 and S1).
Intervals resample highways within districts 5,000 times, conditional on the fitted models."""
import sys, os, numpy as np, pandas as pd
NAME = dict(enumerate("Paris,Fort Worth,Wichita Falls,Amarillo,Lubbock,Odessa,San Angelo,Abilene,Waco,Tyler,Lufkin,Houston,Yoakum,Austin,San Antonio,Corpus Christi,Bryan,Dallas,Atlanta,Beaumont,Pharr,Laredo,Brownwood,El Paso,Childress".split(","), 1))
ORDER = ["Matched"] + [f"{a} {b}" for a in ("Relocated", "Filtered") for b in (2021, 2020, 2018)] + ["Random 2020"]; MODELS = ["AADT", "History", "NB", "EB", "XGB", "XGB_EB"]

def clusters(rows):
    """Average captured crashes by district and highway (rows) and by treatment (columns). Each run is one of 30."""
    H = {}
    for district, a, b, by in rows:
        if isinstance(by, str):
            for part in by.split(";"): h, v = part.rsplit(":", 1); k = (district, h, a, b); H[k] = H.get(k, 0) + int(v) / 30
    return pd.Series(H).unstack([2, 3]).fillna(0.).sort_index()

def boot(W, rng, reps=5000, districts=True):
    V = W.values; di = W.index.get_level_values(0).values; groups = [np.flatnonzero(di == k) for k in np.unique(di)]; by = np.array([V[i].sum(0) for i in groups]); B, D = np.empty((reps, V.shape[1])), np.empty((reps, V.shape[1]))
    for b in range(reps):
        B[b] = V[np.concatenate([i[rng.integers(0, len(i), len(i))] for i in groups])].sum(0)
        if districts: D[b] = by[rng.integers(0, len(groups), len(groups))].sum(0)
    return V.sum(0), B, D
ci = lambda B, i, j: np.percentile(100 * (B[:, i] / B[:, j] - 1), [2.5, 97.5]).round(1)

if __name__ == "__main__":
    runs, sens, out = pd.read_csv(sys.argv[1]), pd.read_csv(sys.argv[2]), sys.argv[3]; os.makedirs(out, exist_ok=True)
    W = clusters(runs[["district", "model", "records", "by_hwy"]].itertuples(index=False)); tot, B, D = boot(W, np.random.default_rng(417)); at = {c: i for i, c in enumerate(W.columns)}; R = []
    for m in MODELS:
        for k in ORDER[1:]: i, j = at[(m, k)], at[(m, "Matched")]; R.append((m, k, round(tot[j], 1), round(tot[i], 1), round(100 * (tot[i] / tot[j] - 1), 1), *ci(B, i, j), *ci(D, i, j)))
    T3 = pd.DataFrame(R, columns="model records matched captured change_pct hwy_lo hwy_hi district_lo district_hi".split()); T3.to_csv(f"{out}/statewide_screening_change.csv", index=False)
    c = runs.groupby(["district", "records", "model"]).captured.mean().unstack("records"); pct = 100 * c.div(c.Matched, axis=0) - 100; S2 = pd.DataFrame({"name": pd.Series(NAME), "events_per_year": runs.groupby(["district", "test_year"]).events.first().groupby("district").mean().round(0)})
    for m in ("EB", "XGB"):
        S2[f"{m}_matched"] = c.Matched.xs(m, level="model").round(1)
        for k in ORDER[1:]: S2[f"{m}_{k.replace(' ', '_')}_pct"] = pct.xs(m, level="model")[k].round(1)
    S2.rename_axis("district").to_csv(f"{out}/district_screening.csv"); rng = np.random.default_rng(417); R = []
    for (w, q), g in sens.groupby(["segment", "budget"]):
        W = clusters(g[["district", "records", "tolerance", "by_hwy"]].itertuples(index=False)); tot, B, D = boot(W, rng, districts=False); cols = list(W.columns); j = cols.index(("Matched", 0.))
        for i, (rec, tol) in enumerate(cols):
            if i != j: R.append((w / 1000, rec, tol, q, round(tot[j], 1), round(tot[i], 1), round(100 * (tot[i] / tot[j] - 1), 1), *ci(B, i, j)))
    pd.DataFrame(R, columns="segment_mi records tolerance_mi budget matched captured change_pct lo hi".split()).to_csv(f"{out}/sensitivity.csv", index=False); print(T3[T3.model == "EB"].to_string(index=False))
