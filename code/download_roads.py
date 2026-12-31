"""Download on-system mainlane centerlines with measures from TxDOT's public roadway inventory services.

    python download_roads.py <folder> 2018 2020 2021 2024

Writes TxDOT_roads_<year>.jsonl.gz: line 1 describes the file, every other line is [attributes, paths].
A path is a flat list dx,dy,dm in 1e-7 degree and 1e-5 mile, and its first triple is absolute.
TxDOT's terms restrict passing these data to third parties. Download your own copy and do not republish it."""
import sys, os, gzip, json, time, datetime, requests
BASE = os.environ.get("TXDOT_SERVICE", "https://services.arcgis.com/KTcxiTD9dsQw4r7Z/arcgis/rest/services/")
SERVICE = {**{y: f"TxDOT_Roadway_Inventory_{y}" for y in range(2012, 2020)}, 2020: "TxDOT_2020_Roadway_Inventory_",
           2021: "TxDOT_2021_Roadway_Inventory", 2022: "TxDOT_Roadway_Linework_wAssets", 2023: "Roadway_Inventory_2023",
           2024: "Roadway_Inventory_2024", 2025: "TxDOT_Roadway_Inventory"}
FIELDS = ("HWY C_SEC DI CO FRM_DFO TO_DFO LEN_SEC F_SYSTEM RU MED_TYPE SRF_TYPE ACES_CTRL ADT_CUR TRK_AADT_PCT "
          "NUM_LANES LANE_WIDTH S_WID_O SPD_MAX SURF_TREAT_YEAR REC RDBD_ID").split()
def rnd(v): return int(v + 0.5) if v >= 0 else -int(0.5 - v)

def ask(session, url, data):
    for attempt in range(7):
        try:
            j = session.post(url, data=data, timeout=180).json()
            if "error" not in j: return j
            message = j["error"]
        except (requests.RequestException, ValueError) as e: message = e
        time.sleep(1.5 * (attempt + 1))
    sys.exit(f"The service kept failing: {message}")

def pack(path):
    out = []; a = b = c = 0
    for q in path:
        x, y, m = rnd(q[0] * 1e7), rnd(q[1] * 1e7), rnd(q[2] * 1e5); out += [x - a, y - b, m - c]; a, b, c = x, y, m
    return out

def download(year, folder):
    s = requests.Session(); layer = BASE + SERVICE[year] + "/FeatureServer/0"; have = {f["name"] for f in ask(s, layer, {"f": "json"})["fields"]}
    where = "REC=1 AND RDBD_ID='KG'" if year >= 2018 else "REC=1 AND RDBD_ID IN ('KG','CG')"; use = [f for f in FIELDS if f in have]
    if len(use) < len(FIELDS): print(f"{year}: fields not in this edition: {sorted(set(FIELDS) - have)}")
    r = ask(s, layer + "/query", {"where": where, "returnIdsOnly": "true", "f": "json"}); ids, key, n = sorted(r["objectIds"]), r["objectIdFieldName"], 0
    name = os.path.join(folder, f"TxDOT_roads_{year}.jsonl.gz")
    with gzip.open(name + ".part", "wt") as h:
        h.write(json.dumps({"year": year, "service": SERVICE[year], "where": where, "fields": FIELDS, "retrieved": datetime.datetime.now(datetime.timezone.utc).isoformat()}) + "\n")
        for i in range(0, len(ids), 1000):
            lo, hi = ids[i], ids[min(i + 999, len(ids) - 1)]
            j = ask(s, layer + "/query", {"where": f"({where}) AND {key}>={lo} AND {key}<={hi}", "outFields": ",".join(use), "returnGeometry": "true", "returnM": "true", "outSR": 4326, "f": "json"})
            if j.get("exceededTransferLimit"): sys.exit("The service returned an incomplete block")
            for f in j["features"]: h.write(json.dumps([[f["attributes"].get(k) for k in FIELDS], [pack(p) for p in f["geometry"]["paths"]]], separators=(",", ":")) + "\n"); n += 1
            print(f"\r{year}: {n:,} of {len(ids):,}", end="", flush=True)
    if n != len(ids): sys.exit(f"\nExpected {len(ids)} sections, received {n}")
    os.replace(name + ".part", name); print(f"\n{name} written")

if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    os.makedirs(sys.argv[1], exist_ok=True)
    for y in map(int, sys.argv[2:]): download(y, sys.argv[1])
