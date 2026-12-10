"""Draw docs/overview.png, the README cover figure, from the reference outputs.

Usage: python docs/make_overview.py   (needs numpy, pandas, openpyxl, matplotlib)
Reads reference/data_output_pixel.xlsx (pixel 82 of the example data).
"""
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "reference" / "data_output_pixel.xlsx"
OUT = ROOT / "docs" / "overview.png"

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "legend.frameon": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "savefig.bbox": "tight",
})

FOCAL, OBS, RAIN, GREY = "#1f5fa8", "#222222", "#8fb3d9", "#9a9a9a"

x = pd.read_excel(SRC, sheet_name=None)
ts, lf, pa = x["ts_gapfilled"], x["loss_func"], x["paras"].iloc[0]
p1, p2, phi = pa.min_dryd, pa.max_dryd, pa.phi1

t0 = pd.Timestamp("2016-10-07")
t1 = t0 + pd.Timedelta(days=90)
w = ts[(ts.utc_time >= t0) & (ts.utc_time < t1)]
ob = w[w.smap.notna()]

fig = plt.figure(figsize=(7.2, 5.0))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], width_ratios=[0.9, 1.1],
                      hspace=0.6, wspace=0.34)
ax = fig.add_subplot(gs[0, :])
axb = fig.add_subplot(gs[1, 0])
axc = fig.add_subplot(gs[1, 1])


def letter(a, s, dx=-0.18, dy=1.02):
    a.text(dx, dy, s, transform=a.transAxes, fontweight="bold", fontsize=10,
           ha="left", va="bottom")


# (a) SMAP observations and the 12-hourly gap-filled series, with rain
axr = ax.twinx()
axr.bar(w.utc_time, w.gpm_mmd, width=0.5, color=RAIN, align="edge", zorder=1)
axr.set_ylim(w.gpm_mmd.max() * 2.4, 0)
axr.set_ylabel("GPM rain (mm/day)", color="#4a76a8")
axr.tick_params(axis="y", colors="#4a76a8")
axr.spines["right"].set_visible(True)
axr.spines["right"].set_color("#4a76a8")
ax.set_zorder(axr.get_zorder() + 1)
ax.patch.set_visible(False)
ax.plot(w.utc_time, w.smap_sims, color=FOCAL, lw=1.4, label="WBM gap-filled, every 12 h")
ax.plot(ob.utc_time, ob.smap, "o", ms=3.6, mfc=OBS, mec="white", mew=0.5,
        label="SMAP observation")
ax.set_ylabel("Soil moisture (m$^3$/m$^3$)")
ax.set_ylim(0, 0.55)
ax.xaxis.set_major_locator(mdates.MonthLocator())
ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
ax.set_xlim(t0, t1)
ax.legend(loc="lower left", ncol=2, handlelength=1.6, borderaxespad=0.3)
ax.set_title("SMAP observes every 2 to 3 days; the water balance fills every 12 h")
letter(ax, "a", dx=-0.075)

# (b) schematic of one water balance step
axb.set_xlim(0, 10)
axb.set_ylim(0, 10)
axb.axis("off")
axb.add_patch(Rectangle((0.8, 2.6), 5.0, 3.6, fc="#e8dcc8", ec="#8a7350", lw=1.0))
axb.text(3.3, 4.4, "top soil layer\nSM(t), depth Z", ha="center", va="center", fontsize=8)
axb.add_patch(FancyArrowPatch((3.3, 9.0), (3.3, 6.35), arrowstyle="-|>",
                              mutation_scale=12, lw=1.6, color="#4a76a8"))
axb.text(3.6, 7.8, "rain P(t)\nfrom GPM", ha="left", va="center", fontsize=8, color="#4a76a8")
axb.add_patch(FancyArrowPatch((5.95, 4.4), (8.6, 4.4), arrowstyle="-|>",
                              mutation_scale=12, lw=1.6, color=FOCAL))
axb.text(7.3, 3.7, "loss\nL(SM)", ha="center", va="top", fontsize=8, color=FOCAL)
axb.text(4.6, 0.6, r"$SM(t+\Delta t) = SM(t) + [P(t)/Z - L(SM(t))]\,\Delta t$",
         ha="center", va="center", fontsize=8)
axb.set_title("Water balance step")
letter(axb, "b", dx=-0.1)

# (c) loss function fitted to SMAP dry-down losses
lf = lf.sort_values("sm_ini")
axc.axvspan(0.02, p1, color="#f2f2f2", lw=0)
axc.axvspan(p2, phi, color="#f2f2f2", lw=0)
axc.plot(lf.sm_ini, lf.loss, "o", ms=2.6, mfc=GREY, mec="none", alpha=0.6,
         label="SMAP dry-down losses")
Lp1 = np.interp(p1, lf.sm_ini, lf.quantile_loss)
Lp2 = np.interp(p2, lf.sm_ini, lf.quantile_loss)
axc.plot([0.02, p1, p2, phi], [0, Lp1, Lp2, Lp2 + pa.aq * (phi - p2)],
         color=FOCAL, lw=1.8, label="fitted loss function")
for xa, ya, lab in [((0.02 + p1) / 2, 0.02, "A"), (0.37, 0.19, "B"),
                    ((p2 + phi) / 2 - 0.012, 0.02, "C")]:
    axc.text(xa, ya, lab, ha="center", va="bottom", fontsize=7, color="#555555")
axc.annotate("", xy=(0.30, 0.012), xytext=(0.37, 0.185),
             arrowprops=dict(arrowstyle="-", lw=0.6, color="#888888"))
axc.set_xlim(0.02, 0.5)
axc.set_ylim(-0.012, 0.25)
axc.set_xlabel("Soil moisture (m$^3$/m$^3$)")
axc.set_ylabel("Loss (m$^3$/m$^3$ per day)")
axc.legend(loc="upper left", handlelength=1.4)
axc.set_title("Loss learned from SMAP dry-downs")
letter(axc, "c")

fig.savefig(OUT, dpi=200)
print(f"saved {OUT}")
