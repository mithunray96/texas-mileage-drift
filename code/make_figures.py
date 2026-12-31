"""Draw Figures 1 to 5 and S1 from the tables in the data folder.   python make_figures.py <data folder> <figure folder>"""
import sys, os, numpy as np, pandas as pd, matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pyproj import Proj
mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "axes.titlelocation": "left",
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .8, "savefig.dpi": 400, "savefig.bbox": "tight"})
B, R, G, Y, P = "#4477AA", "#EE6677", "#228833", "#CCBB44", "#AA3377"; dB, dR, dG, dP = "#33597F", "#B8394A", "#1B6B28", "#862D5E"
def letters(ax, dx):
    for a, l in zip(ax, "abc"): a.text(dx, 1.02, l, transform=a.transAxes, fontsize=10, fontweight="bold", va="bottom")

def fig1(D):
    M = np.loadtxt(D + "map_grid_share_2018_2024.csv", delimiter=","); V = pd.read_csv(D + "drift_to_2024.csv"); ext = [-106.7, -106.7 + 84 * .16, 25.7, 25.7 + 69 * .16]; cm = mpl.colormaps["YlOrBr"].copy(); cm.set_bad("white")
    f, ax = plt.subplots(1, 2, figsize=(7.1, 3.5), gridspec_kw=dict(width_ratios=[1.12, 1]), layout="constrained"); im = ax[0].imshow(np.ma.masked_invalid(100 * M), extent=ext, origin="upper", cmap=cm, vmin=0, vmax=100, aspect=1 / np.cos(np.radians(31)), interpolation="nearest")
    ax[0].set(xlabel="Longitude (°)", ylabel="Latitude (°)", xlim=(-107, -93), ylim=(25.4, 36.8), xticks=[-106, -102, -98, -94], yticks=range(26, 37, 2))
    for n, lo, la, x, y in (("Austin", -97.74, 30.27, -102.6, 27.2), ("Houston", -95.37, 29.76, -95.6, 27.6), ("Dallas", -96.8, 32.78, -96.6, 35.6), ("El Paso", -106.45, 31.77, -106.4, 29.4)):
        ax[0].plot(lo, la, "o", ms=3.4, mfc="white", mec="k", mew=.9); ax[0].annotate(n, (lo, la), xytext=(x, y), fontsize=8, ha="center" if n == "Austin" else "left", arrowprops=dict(arrowstyle="-", lw=.6, shrinkB=2))
    f.colorbar(im, ax=ax[0], location="bottom", fraction=.05, pad=.02, aspect=30).set_label("Mileage shifted by > 0.03 mile, 2018 to 2024 (%)")
    ax[1].plot(V.inventory, 100 * V["gt_0.03"] / V.miles, "-o", color=B, ms=4); ax[1].plot(V.inventory, 100 * V["gt_0.10"] / V.miles, "--s", color=R, ms=3.8); ax[1].text(2016.8, 33, "> 0.03 mile", color=dB, fontsize=8); ax[1].text(2012.1, 16.5, "> 0.10 mile", color=dR, fontsize=8)
    ax[1].set(xlabel="Inventory year compared with 2024", ylabel="On-system mileage shifted (%)", ylim=(-1, 82), xlim=(2011.5, 2023.7), xticks=range(2012, 2024, 2)); ax[1].grid(axis="y", lw=.4, color="#dddddd"); letters(ax, -.13); return f

def fig2(D):
    p = pd.read_csv(D + "length_ratio_by_latitude.csv"); c = pd.read_csv(D + "length_basis.csv"); c = c[c.inventory >= 2017]; lat = np.linspace(25.9, 36.5, 200); k = Proj(3081).get_factors(np.full(200, -99.), lat).meridional_scale
    f, ax = plt.subplots(1, 3, figsize=(7.1, 2.8), gridspec_kw=dict(width_ratios=[1, 1, 1.25]), layout="constrained")
    for a, y in zip(ax, (2018, 2024)):
        q = p[p.inventory == y]; a.plot(lat, 100 * (k - 1), color=R, lw=1.6, zorder=2); a.axhline(0, color=G, lw=1.6, ls="--", zorder=1); a.plot(q.lat_band_floor + .25 + np.random.default_rng(1).uniform(-.14, .14, len(q)), q.length_ratio_minus1_pct, "o", ms=2.4, mfc=B, mec="none", alpha=.75, zorder=3)
        a.set(xlabel="Latitude (°)", title=f"{y} inventory", ylim=(-.27, .24), xlim=(25.8, 36.7), xticks=range(26, 37, 2), yticks=[-.2, -.1, 0, .1, .2])
    ax[0].set_ylabel("Recorded mileage minus\nground length (%)"); ax[0].text(28.6, .03, "Ground length", color=dG, fontsize=8); ax[0].text(31.2, -.252, "Map projection scale", color=dR, fontsize=8, ha="center")
    for s, n, l, m, h, d in (("IH", "Interstate", "-", "o", B, dB), ("US", "US highway", "--", "s", R, dR), ("SH", "State highway", "-.", "^", G, dG), ("FM", "Farm to\nMarket", ":", "D", P, dP)): ax[2].plot(c.inventory, c[s], ls=l, marker=m, color=h, ms=3.6); ax[2].text(2025.35, c[s].iloc[-1], n, color=d, fontsize=8, va="center")
    ax[2].set(xlabel="Year-end inventory", ylabel="Mileage on ground-length basis (%)", ylim=(-4, 106), xlim=(2016.6, 2030), xticks=range(2017, 2026, 2)); letters(ax, -.2); return f

def fig3(D):
    q = pd.read_csv(D + "formula_profiles.csv"); t = pd.read_csv(D + "formula_test.csv"); t = t[t.inventory == 2018].set_index(["applied_to", "system"]).corrected_pct; s = ["All", "IH", "US", "SH", "FM"]; x = np.arange(5)
    f, ax = plt.subplots(1, 3, figsize=(7.1, 2.75), gridspec_kw=dict(width_ratios=[1, 1, 1.15]), layout="constrained")
    for a, h, n in zip(ax, ("IH0045", "IH0030"), ("I-45", "I-30")): z = q[q.highway == h].sort_values("dfo"); a.plot(z.dfo, z.observed_shift, ".", ms=2.2, color=B, mec="none"); a.plot(z.dfo, z.formula_shift, "--", lw=1.5, color=dR); a.set(xlabel="Distance from origin (mi)", title=n, ylim=(-.05, 1.05), xlim=(-8, z.dfo.max() + 8), yticks=[0, .25, .5, .75, 1])
    ax[0].set_ylabel("Shift, 2018 to 2024 (mi)"); ax[0].legend(handles=[Line2D([], [], marker="o", ls="none", color=B, ms=3.6, label="Observed"), Line2D([], [], ls="--", color=dR, lw=1.5, label="Formula")], loc="upper left")
    ax[2].bar(x - .2, [t["re-based routes only", k] for k in s], width=.38, color=B, label="Formula alone"); ax[2].bar(x + .2, [t["re-based + one tie point", k] for k in s], width=.38, color=Y, hatch="//", edgecolor="white", lw=0, label="Formula + tie point")
    ax[2].set_xticks(x, ["All", "Inter-\nstate", "US\nhwy", "State\nhwy", "Farm to\nMarket"]); ax[2].set(ylabel="Shifted mileage corrected\nto within 0.03 mile (%)", ylim=(0, 120), yticks=range(0, 101, 25)); ax[2].legend(loc="upper left", borderaxespad=.1); letters(ax, -.2); return f

def fig4(D):
    h = pd.read_csv(D + "houston_dating.csv"); d = pd.read_csv(D + "statewide_dating.csv"); v = 100 * h.gt03 / h.located; q = d.assign(p=100 * d.over_003 / d.crashes).pivot(index="crash_year", columns="inventory", values="p"); f, ax = plt.subplots(1, 2, figsize=(7.1, 2.8), layout="constrained"); ax[0].bar(h.inventory, v, color=B, width=.62)
    for a, b in zip(h.inventory, v): ax[0].text(a, b + 2, f"{b:.0f}", ha="center", fontsize=8)
    ax[0].set(xlabel="Inventory used to read the mileage", ylabel="Crashes off by > 0.03 mile (%)", ylim=(0, 90), title="West Houston export, crashes 2018 to 2022")
    for y, c, m, l, k in ((2018, P, "D", ":", dP), (2020, B, "o", "-", dB), (2021, R, "s", "--", dR), (2024, G, "^", "-.", dG)): ax[1].plot(q.index, q[y], ls=l, marker=m, color=c, ms=4.6, lw=1.4, clip_on=False); ax[1].text(2025.18, q[y].iloc[-1], f"{y} inventory", color=k, fontsize=8, va="center")
    ax[1].set(xlabel="Crash year", ylabel="Crashes off by > 0.03 mile (%)", ylim=(-2, 60), xlim=(2020.8, 2026.6), title="Statewide export, crashes 2021 to 2025", xticks=range(2021, 2026), yticks=range(0, 61, 10)); letters(ax, -.13); return f

def fig5(D):
    c = pd.read_csv(D + "statewide_screening_change.csv").set_index(["model", "records"]); z = pd.read_csv(D + "district_screening.csv").sort_values("EB_Filtered_2020_pct", ascending=False); y = np.arange(25); f, ax = plt.subplots(1, 2, figsize=(7.1, 4.7), gridspec_kw=dict(width_ratios=[1.05, 1]), layout="constrained")
    rows = [("Relocated 2021", "Relocated, 2021"), ("Relocated 2020", "Relocated, 2020"), ("Relocated 2018", "Relocated, 2018"), ("Random 2020", "Same number dropped\nat random, 2020"), ("Filtered 2021", "Filtered, 2021"), ("Filtered 2020", "Filtered, 2020"), ("Filtered 2018", "Filtered, 2018")]
    for i, (k, _) in enumerate(rows):
        for m, h, l, s, e in (("EB", B, B, "o", .17), ("XGB", Y, "#8A7D1F", "s", -.17)): w = c.loc[(m, k)]; ax[0].plot([w.hwy_lo, w.hwy_hi], [6 - i + e] * 2, color=l, lw=1.4); ax[0].plot(w.change_pct, 6 - i + e, s, color=h, ms=5.4, mec="black", mew=.5)
    ax[0].set_yticks(range(7), [l for _, l in rows][::-1], fontsize=8); ax[0].set(xlabel="Change in severe crashes captured,\nall 25 districts (%)", xlim=(-55, 8), ylim=(-.6, 6.6)); ax[0].legend(handles=[Line2D([], [], marker="o", color=B, mec="black", mew=.5, ms=5.4, label="Empirical Bayes"), Line2D([], [], marker="s", color="#8A7D1F", mfc=Y, mec="black", mew=.5, ms=5.4, label="XGBoost")], loc="upper left")
    ax[1].hlines(y, z.EB_Filtered_2020_pct, 0, color="#cccccc", lw=1); ax[1].plot(z.EB_Random_2020_pct, y, "|", color="#555555", ms=7, mew=1.3, label="Dropped at random"); ax[1].plot(z.EB_Relocated_2020_pct, y, "o", mfc="white", mec=B, mew=1.2, ms=4.4, label="Relocated"); ax[1].plot(z.EB_Filtered_2020_pct, y, "s", color=R, mec="black", mew=.4, ms=4.6, label="Filtered")
    ax[1].set_yticks(y, z["name"]); ax[1].set(xlabel="Change in severe crashes captured, 2020 inventory,\nempirical Bayes (%)", xlim=(-60, 10), ylim=(-.8, 24.8)); ax[1].legend(loc="lower left", borderaxespad=.6)
    for a in ax: a.axvline(0, color="k", lw=.7, zorder=0); a.grid(axis="x", lw=.4, color="#dddddd"); a.set_axisbelow(True)
    ax[0].text(-.3, 1.02, "a", transform=ax[0].transAxes, fontsize=10, fontweight="bold"); ax[1].text(-.22, 1.02, "b", transform=ax[1].transAxes, fontsize=10, fontweight="bold"); return f

def figS1(D):
    d = pd.read_csv(D + "districts.csv"); d = d.assign(a=100 * d.f_window_2018 / d.fatal_2018, b=100 * d.f_window_2021 / d.fatal_2021).sort_values("a"); y = np.arange(25); f, a = plt.subplots(figsize=(3.5, 4.6), layout="constrained"); a.hlines(y, d.b, d.a, color="#bbbbbb", lw=1); a.plot(d.a, y, "o", color=B, ms=4.2, label="2018 inventory"); a.plot(d.b, y, "s", color=R, ms=3.8, label="2021 inventory")
    a.set_yticks(y, d["name"]); a.set(xlabel="Fatal crashes landing in a different\n0.1-mile segment (%)", xlim=(0, 70), ylim=(-.8, 24.8)); a.grid(axis="x", lw=.4, color="#dddddd"); a.set_axisbelow(True); a.legend(loc="lower right"); return f

if __name__ == "__main__":
    D, out = os.path.join(sys.argv[1], ""), sys.argv[2]; os.makedirs(out, exist_ok=True)
    for n, f in (("fig1", fig1), ("fig2", fig2), ("fig3", fig3), ("fig4", fig4), ("fig5", fig5), ("figS1", figS1)): g = f(D); g.savefig(f"{out}/{n}.png"); plt.close(g); print(n)
