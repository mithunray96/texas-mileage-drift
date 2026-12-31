"""Mileage drift between inventories, length basis, and the test of the projection-to-ground formula.

    python drift_and_formula.py <folder with TxDOT_roads files> <output folder> [years ...]

Compares each year (default 2018 2020 2021) with 2024. Writes drift_python_check.csv, formula_test.csv and formula_profiles.csv."""
import sys, os, glob, numpy as np, pandas as pd, shapely
from pyproj import Transformer, Geod, Proj
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import prepare_statewide as ps
MILE = 1609.344; G = Geod(ellps="GRS80"); BACK = Transformer.from_crs(3081, 4326, always_xy=True); PJ = Proj(3081)

def vertex_index(d): n = (d.en - d.st).values; return np.repeat(np.arange(len(d)), n)

def midpoints(road):
    """Middle of every 0.1-mile interval of recorded mileage."""
    d, xy, M, S = road; ix = vertex_index(d); lo = np.floor(d.FRM_DFO.values / .1 + 1e-9).astype(int); hi = np.ceil(d.TO_DFO.values / .1 - 1e-9).astype(int); n = hi - lo
    i = np.repeat(np.arange(len(d)), n); k = np.repeat(lo, n) + np.arange(n.sum()) - np.repeat(np.r_[0, n.cumsum()[:-1]], n)
    l = np.maximum(d.FRM_DFO.values[i], k * .1); h = np.minimum(d.TO_DFO.values[i], (k + 1) * .1); ok = h - l > 1e-6; i, l, h = i[ok], l[ok], h[ok]; m = (l + h) / 2; key = ix * 1000. + M; q = i * 1000. + m
    return pd.DataFrame(dict(dfo=m, mi=h - l, x=np.interp(q, key, xy[:, 0]), y=np.interp(q, key, xy[:, 1]), hwy=d.HWY.values[i], cs=d.cs.values[i], DI=d.DI.values[i], adt=d.ADT_CUR.values[i]))

def shift(t, road, radius=50):
    """Mileage on the newer inventory minus mileage on the older one: same control section first, then same highway."""
    d, xy, M, S = road; g = d.g.values; pts = shapely.points(t.x.values, t.y.values); sh = np.full(len(t), np.nan); lat = sh.copy(); todo = np.ones(len(t), bool); key = vertex_index(d) * 1e6 + S; d = d.assign(hwy=d.HWY)
    for by in (["hwy", "cs"], "hwy"):
        have = d.groupby(by).indices; sub = np.flatnonzero(todo)
        for h, j in t.iloc[sub].groupby(by).indices.items():
            if h not in have: continue
            j = sub[j]; q = have[h]; near = q[shapely.STRtree(g[q]).nearest(pts[j])]; dist = shapely.distance(pts[j], g[near]); s = np.minimum(shapely.line_locate_point(g[near], pts[j]), S[d.en.values[near] - 1])
            m = np.interp(near * 1e6 + s, key, M); ok = dist <= radius; sh[j[ok]] = m[ok] - t.dfo.values[j[ok]]; lat[j[ok]] = dist[ok]; todo[j[ok]] = False
    return sh, lat

def basis(road, tol=5e-4):
    """Recorded, ground and projected length by highway and half degree of latitude, with the matching basis."""
    d, xy, M, S = road; ix = vertex_index(d); lon, la = BACK.transform(xy[:, 0], xy[:, 1]); _, _, gd = G.inv(lon[:-1], la[:-1], lon[1:], la[1:]); gd = np.r_[0, gd]; gd[d.st.values] = 0
    q = pd.DataFrame(dict(h=d.HWY.values, b=np.floor(np.bincount(ix, la) / np.bincount(ix) * 2) / 2, mi=(d.TO_DFO - d.FRM_DFO).values, gr=np.bincount(ix, gd) / MILE, pl=S[d.en.values - 1] / MILE)).groupby(["h", "b"])[["mi", "gr", "pl"]].sum()
    a, b = (q.mi / q.gr - 1).abs(), (q.mi / q.pl - 1).abs(); q["basis"] = np.where((a < tol) & (a < b), "ground", np.where(b < tol, "projected", "other")); q["testable"] = (q.pl / q.gr - 1).abs() > 1e-3; return q

if __name__ == "__main__":
    folder, out = sys.argv[1:3]; years = [int(y) for y in sys.argv[3:]] or [2018, 2020, 2021]; os.makedirs(out, exist_ok=True); load = lambda y: ps.load(glob.glob(f"{folder}/*TxDOT_roads_{y}.jsonl.gz")[0]); new = load(2024); B4 = basis(new); D, F, PR = [], [], []
    based = B4.basis.map({"ground": 1., "projected": 0.}).where(B4.testable); z = B4[based.notna()]; route = (based * B4.mi)[based.notna()].groupby("h").sum() / z.groupby("h").mi.sum()
    for y in years:
        old = load(y); t = midpoints(old); t["s"], t["lat"] = shift(t, new); t = t.sort_values(["hwy", "dfo"], kind="stable").reset_index(drop=True); a = t.s.abs(); w = t.mi; B = basis(old); u = B[B.testable & (B.mi >= 4)]; share = 100 * u.groupby("basis").mi.sum() / u.mi.sum()
        D.append(dict(inventory=y, miles=w.sum(), unmatched=w[a.isna()].sum(), **{f"gt_{q:.2f}": w[a > q].sum() for q in (.03, .1, .5)}, within_5m_pct=100 * w[(a > .03) & (t.lat < 5)].sum() / w[a > .03].sum(), ground_pct=share.get("ground", 0), projected_pct=share.get("projected", 0)))
        # formula: ground mileage is the sum of projected mileage divided by the scale factor k at each latitude
        lon, la = BACK.transform(t.x.values, t.y.values); inc = 1 / PJ.get_factors(lon, la).meridional_scale - 1; g = t.groupby("hwy", sort=False); gap = ((t.dfo - w / 2) - (g.dfo.shift() + g.mi.shift() / 2).fillna(0)).clip(lower=0)
        key = pd.MultiIndex.from_arrays([t.hwy, np.floor(la * 2) / 2]); f = based.reindex(key).values; f = np.where(np.isnan(f), t.hwy.map(route).fillna(0).values, f)
        if y != 2018: f = f * (1 - (B.basis == "ground").astype(float).reindex(key).fillna(0).values)          # already on ground length in the older file
        P = {"every route": ((gap + w) * inc).groupby(t.hwy).cumsum() - w / 2 * inc, "re-based routes only": ((gap + w) * inc * f).groupby(t.hwy).cumsum() - w / 2 * inc * f}; ok = t.s.notna()
        P["re-based + one tie point"] = P["re-based routes only"] + t.hwy.map((t.s - P["re-based routes only"])[ok].groupby(t.hwy[ok]).median()).fillna(0); sh, un = ok & (a > .03), ok & (a <= .03)
        for lab, p in P.items():
            r = (t.s - p).abs() <= .03
            for s in ("All", "IH", "US", "SH", "FM"):
                c = True if s == "All" else t.hwy.str[:2] == s; F.append((y, lab, s, w[sh & c].sum(), 100 * w[sh & c & r].sum() / w[sh & c].sum(), w[un & c].sum(), w[un & c & ~r].sum(), 100 * w[ok & c & r].sum() / w[ok & c].sum(), 100 * w[un & c].sum() / w[ok & c].sum()))
        if y == 2018:
            for h in ("IH0045", "IH0030"): m = ok & (t.hwy == h); PR.append(pd.DataFrame(dict(highway=h, dfo=t.dfo[m], observed_shift=t.s[m], formula_shift=P["re-based routes only"][m])))
        print(y, "done", flush=True)
    pd.DataFrame(D).round(1).to_csv(f"{out}/drift_python_check.csv", index=False)
    pd.DataFrame(F, columns="inventory applied_to system shifted_miles corrected_pct unshifted_miles unshifted_broken_miles within_003_after_pct within_003_before_pct".split()).round(1).to_csv(f"{out}/formula_test.csv", index=False)
    if PR: pd.concat(PR).round(4).to_csv(f"{out}/formula_profiles.csv", index=False)
