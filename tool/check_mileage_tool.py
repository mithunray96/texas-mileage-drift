"""Self-test for mileage_check.py on three made-up routes with known answers. Run: python check_mileage_tool.py
Between the old and new editions, IH1 is stretched by 0.2%, US2 jumps by 0.5 mile and FM3 does not change."""
import os, sys, tempfile, numpy as np, pandas as pd, geopandas as gp, shapely
from pyproj import Geod
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mileage_check
G = Geod(ellps="GRS80"); rng = np.random.default_rng(3); sec, crash = [], []; lon = np.linspace(-99, -97, 201)
for r, lat, scale, jump in (("IH1", 31.0, 1.002, 0.0), ("US2", 31.5, 1.0, 0.5), ("FM3", 32.0, 1.0, 0.0)):
    m = np.r_[0, np.cumsum(G.inv(lon[:-1], [lat] * 200, lon[1:], [lat] * 200)[2])] / 1609.344
    sec += [(r, m[j], m[j + 1], m[j] * scale + jump, m[j + 1] * scale + jump, shapely.LineString([(lon[j], lat), (lon[j + 1], lat)])) for j in range(200)]
    u = rng.uniform(0, 200, 300); crash += [(r, a * scale + jump, x, lat) for a, x in zip(np.interp(u, range(201), m), np.interp(u, range(201), lon))]
S = gp.GeoDataFrame(pd.DataFrame(sec, columns=["route", "b0", "e0", "b1", "e1", "geometry"]), geometry="geometry", crs=4326); C = pd.DataFrame(crash, columns=["route", "mile", "lon", "lat"])
with tempfile.TemporaryDirectory() as T:
    for f, b, e in (("old.shp", "b0", "e0"), ("new.gpkg", "b1", "e1")): S[["route", b, e, "geometry"]].rename(columns={b: "begin", e: "end"}).to_file(f"{T}/{f}")
    C.to_csv(f"{T}/c.csv", index=False); E, U, F = mileage_check.main(["--crashes", f"{T}/c.csv", "--roads", f"old={T}/old.shp", f"new={T}/new.gpkg", "--out", f"{T}/out"])
ih = C[C.route == "IH1"].mile; want = {"IH1": 100 * (ih - ih / 1.002 > 0.03).mean(), "US2": 100.0, "FM3": 0.0}; old = U[U.edition == "old"].set_index("route")
assert E.set_index("edition").disagree_pct["new"] == 0 and all(abs(old.disagree_pct[r] - v) < 0.5 for r, v in want.items()) and abs(old.median_offset_mi["US2"] + 0.5) < 1e-4
print("\nSELF-TEST PASSED")
