#!/usr/bin/env python3
"""mileage_check.py: which edition of a mileage system does a crash file follow, and what would filtering remove?

    python mileage_check.py --crashes crashes.csv --roads 2018=roads18.gpkg 2021=roads21.shp 2024=roads24.gpkg --out report

For each roadway edition the script projects every crash coordinate onto the same route, reads the mileage there and
compares it with the mileage written in the crash record. It writes to the output folder:
    editions.csv   share of crashes whose mileage disagrees with each edition (the edition near zero is the match)
    routes.csv     disagreement by route and edition, with the median offset and a drift label
    filter.csv     share of crashes a consistency filter would delete, by highway class and edition
    length.csv     with --projection: is each route's mileage on ground length or on projected length?
    report.txt     a plain-language summary with warnings
Crash CSV: route, mileage, longitude and latitude columns (WGS 84 / NAD 83 degrees).
Road files: anything geopandas opens. One line per section with route, begin mileage and end mileage. Mileage is
interpolated along the line between them, unless the vertices carry measures (M), which are then used.
Mileage is in miles. The check shows agreement between files, not whether a crash location is correct.
Needs numpy, pandas, geopandas, shapely and pyproj."""
import argparse, os, sys, numpy as np, pandas as pd, geopandas as gp, shapely
from pyproj import CRS, Geod, Proj, Transformer
MILE = 1609.344

def read_roads(path, route, begin, end, epsg):
    """Return one row per line part, with a planar line, its vertices' distances (m) and mileages."""
    g = gp.read_file(path); miss = [c for c in (route, begin, end) if c not in g]
    if miss: sys.exit(f"{path}: missing column(s) {miss}. Found: {list(g.columns)}")
    if g.crs is None: sys.exit(f"{path}: no coordinate system is defined")
    g = g[g.geometry.notna() & ~g.geometry.is_empty]; parts = g.geometry.map(lambda s: len(getattr(s, "geoms", [s]))).values
    to_plane, to_deg = Transformer.from_crs(g.crs, epsg, always_xy=True), Transformer.from_crs(g.crs, 4326, always_xy=True); out = []; skipped = 0
    for r, b, e, s, n in zip(g[route].astype(str).str.strip(), g[begin].astype(float), g[end].astype(float), g.geometry, parts):
        for p in getattr(s, "geoms", [s]):
            c = shapely.get_coordinates(p); m = shapely.get_coordinates(p, include_m=True)[:, 2] if getattr(p, "has_m", False) else None
            xy = np.c_[to_plane.transform(c[:, 0], c[:, 1])]; d = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
            if d[-1] == 0: continue
            if m is None or not np.isfinite(m).all() or np.ptp(m) == 0:
                if n > 1: skipped += 1; continue                      # begin and end mileage cannot be shared among parts
                m = b + (e - b) * d / d[-1]
            if m[-1] < m[0]: xy, d, m, c = xy[::-1], d[-1] - d[::-1], m[::-1], c[::-1]
            lo, la = to_deg.transform(c[:, 0], c[:, 1]); out.append((r, shapely.LineString(xy), d, m, np.c_[lo, la]))
    if skipped: print(f"note: {path}: {skipped} multi-part pieces without vertex measures were skipped")
    return pd.DataFrame(out, columns=["route", "line", "dist", "mile", "lonlat"])

def read_at(roads, route, xy, radius):
    """Mileage on the nearest line of the same route, NaN when none lies within the radius (m)."""
    v = np.full(len(route), np.nan); pts = shapely.points(xy); lines = roads.line.values; at = roads.groupby("route").indices
    for r, i in pd.Series(route).groupby(route).indices.items():
        if r not in at: continue
        q = at[r]; k = q[shapely.STRtree(lines[q]).nearest(pts[i])]; near = shapely.distance(pts[i], lines[k]) <= radius
        for a, b, s in zip(i[near], k[near], shapely.line_locate_point(lines[k[near]], pts[i[near]])): v[a] = np.interp(s, roads.dist.values[b], roads.mile.values[b])
    return v

def length_basis(roads, projection, tol=5e-4, min_miles=4):
    """Recorded mileage against ground length and against length in the named projection, by route and half degree."""
    G = Geod(ellps="GRS80"); T = Transformer.from_crs(4326, projection, always_xy=True); unit = CRS.from_user_input(projection).axis_info[0].unit_conversion_factor; rows = []
    for r, m, c in zip(roads.route, roads.mile, roads.lonlat):
        x, y = T.transform(c[:, 0], c[:, 1]); rows.append((r, np.floor(c[:, 1].mean() * 2) / 2, m[-1] - m[0], G.line_length(c[:, 0], c[:, 1]) / MILE, np.hypot(np.diff(x), np.diff(y)).sum() * unit / MILE))
    t = pd.DataFrame(rows, columns=["route", "latitude_band", "recorded", "ground", "projected"]).groupby(["route", "latitude_band"]).sum(); t = t[(t.recorded >= min_miles) & ((t.projected / t.ground - 1).abs() > 2 * tol)]
    a, b = (t.recorded / t.ground - 1).abs(), (t.recorded / t.projected - 1).abs(); t["basis"] = np.where((a < tol) & (a < b), "ground", np.where(b < tol, "projected", "neither")); return t.reset_index()

def label(o, tol):
    """Name the pattern of offsets along a route."""
    if len(o) < 5: return "too few crashes"
    if (o.abs() > tol).mean() < .05: return "agrees"
    return "constant offset" if o.quantile(.9) - o.quantile(.1) < tol else "offset varies along route"

def main(argv=None):
    p = argparse.ArgumentParser(description="Find the mileage edition behind a crash file and test a consistency filter."); A = p.add_argument
    A("--crashes", required=True); A("--roads", required=True, nargs="+", metavar="LABEL=FILE"); A("--out", default="mileage_report")
    A("--crash-cols", nargs=4, default=["route", "mile", "lon", "lat"], metavar=("ROUTE", "MILE", "LON", "LAT")); A("--road-cols", nargs=3, default=["route", "begin", "end"], metavar=("ROUTE", "BEGIN", "END"))
    A("--class-col", help="crash column with the highway class; default is the letters that start the route name"); A("--tolerance", type=float, default=.03, help="miles"); A("--radius", type=float, default=50, help="metres")
    A("--warn", type=float, default=10, help="warn when a filter would delete more than this percentage of a class"); A("--epsg", default="5070", help="metre-based projection for distances (default: US Albers)"); A("--projection", help="projection to test for the length basis, such as EPSG:3081")
    a = p.parse_args(argv); os.makedirs(a.out, exist_ok=True); c = pd.read_csv(a.crashes, dtype=str); miss = [k for k in a.crash_cols if k not in c]
    if miss: sys.exit(f"{a.crashes}: missing column(s) {miss}. Found: {list(c.columns)}")
    if abs(CRS.from_user_input(a.epsg).axis_info[0].unit_conversion_factor - 1) > 1e-9: sys.exit("--epsg must name a projection in metres")
    R, M, X, Y = a.crash_cols; n0 = len(c); c["_m"], c["_x"], c["_y"] = (pd.to_numeric(c[k], errors="coerce") for k in (M, X, Y)); c = c[c[R].notna() & c._m.notna() & c._x.between(-180, 180) & c._y.between(-90, 90) & (c._x != 0)].reset_index(drop=True)
    if c.empty: sys.exit("no crash has a route, a mileage and coordinates")
    route = c[R].str.strip().values; c["_class"] = c[a.class_col] if a.class_col else pd.Series(route).str.extract(r"^([A-Za-z]+)")[0].fillna("other"); xy = np.c_[Transformer.from_crs(4326, a.epsg, always_xy=True).transform(c._x.values, c._y.values)]
    E, U, F, B = [], [], [], []
    for item in a.roads:
        lab, _, f = item.partition("=")
        if not f: sys.exit(f"--roads needs LABEL=FILE, got {item}")
        rd = read_roads(f, *a.road_cols, a.epsg); o = pd.Series(read_at(rd, route, xy, a.radius) - c._m.values); ok = o.notna(); bad = o.abs() > a.tolerance; E.append((lab, int(ok.sum()), int(bad.sum()), 100 * bad[ok].mean() if ok.any() else np.nan, o.abs().median()))
        for r, i in pd.Series(route)[ok].groupby(route[ok]).groups.items(): z = o[i]; U.append((lab, r, len(z), 100 * (z.abs() > a.tolerance).mean(), z.median(), z.min(), z.max(), label(z, a.tolerance)))
        for k, i in c._class[ok].groupby(c._class[ok]).groups.items(): F.append((lab, k, len(i), int(bad[i].sum()), 100 * bad[i].mean()))
        if a.projection: B.append(length_basis(rd, a.projection).assign(edition=lab))
    E = pd.DataFrame(E, columns=["edition", "crashes_checked", "disagree", "disagree_pct", "median_offset_mi"]); U = pd.DataFrame(U, columns=["edition", "route", "crashes", "disagree_pct", "median_offset_mi", "min_offset_mi", "max_offset_mi", "pattern"]); F = pd.DataFrame(F, columns=["edition", "class", "crashes", "deleted", "deleted_pct"])
    for t, nm in ((E, "editions"), (U, "routes"), (F, "filter")): t.round(4).to_csv(f"{a.out}/{nm}.csv", index=False)
    L = [f"Crashes in file: {n0:,}. With route, mileage and coordinates: {len(c):,}.", "", f"Share disagreeing by more than {a.tolerance} mile:"] + [f"  {r.edition}: {r.disagree_pct:.2f}% of {r.crashes_checked:,}" for r in E.itertuples()] + [""]
    if E.disagree_pct.notna().any():
        b = E.loc[E.disagree_pct.idxmin()]; tie = E[(E.disagree_pct <= b.disagree_pct + .5)].edition.tolist()
        L.append(f"Best match: {' or '.join(tie)}." if b.disagree_pct < 2 else f"No edition matches. The closest is {b.edition} ({b.disagree_pct:.1f}% disagree). Use coordinates, not mileage, or add more editions.")
        if (E.crashes_checked < .8 * len(c)).any(): L.append("Caution: some editions could check fewer than 80% of crashes. Look at route names and the search radius.")
        L.append(""); W = F[(F.deleted_pct > a.warn) & (F.crashes >= 20)].sort_values("deleted_pct", ascending=False)
        L += [f"WARNING: a {a.tolerance}-mile filter against {r.edition} would delete {r.deleted_pct:.0f}% of {r.cls} crashes ({r.deleted:,} of {r.crashes:,})." for r in W.rename(columns={"class": "cls"}).itertuples()] or [f"No highway class would lose more than {a.warn:g}% of its crashes."]
        T = U[(U.disagree_pct > 50) & (U.crashes >= 20)].sort_values("crashes", ascending=False)
        if len(T): L += ["", "Routes that would lose more than half of their crashes (largest first):"] + [f"  {r.edition} {r.route}: {r.disagree_pct:.0f}% of {r.crashes}, median offset {r.median_offset_mi:+.3f} mi, {r.pattern}" for r in T.head(15).itertuples()]
    if B:
        B = pd.concat(B); B.round(5).to_csv(f"{a.out}/length.csv", index=False); L += ["", f"Length basis, tested against {a.projection} (share of testable mileage):"]
        for k, z in B.groupby("edition"): s = 100 * z.groupby("basis").recorded.sum() / z.recorded.sum(); L.append(f"  {k}: " + ", ".join(f"{u} {v:.1f}%" for u, v in s.items()))
    L += ["", "This report compares files. It does not show whether crash locations are correct."]; t = "\n".join(L); open(f"{a.out}/report.txt", "w").write(t + "\n"); print(t); return E, U, F
if __name__ == "__main__": main()
