"""Figures for the project page (8 December 2026).

Run from code/:   python3 make_moving_figures.py
It reads the result files in results/ecn593_2026-12-06/ and writes into docs/figures/:
  more_series.gif       the estimated number of factors when series are added one at a time (number_of_series.csv)
  correlated_noise.gif  artificial panels with two factors: the estimates of three methods when the noise of
                        neighboring rates is uncorrelated, mildly correlated and strongly correlated
                        (simulation_panels.csv; the bars grow as the 200 panels of a design are counted in file order)
  search.png            where the 200 starting points of the search end, for one to four factors (cd_search.txt)
No result is computed here. Every frame shows numbers that are in the result files.
Needs numpy, pandas, scipy, matplotlib and pillow.
"""
import os
import re

import numpy as np
import pandas as pd
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
E = os.path.join(ROOT, "results", "ecn593_2026-12-06")
FIG = os.path.join(ROOT, "docs", "figures")

BLUE, ORANGE, GREY, LIGHT = "#1f4e9c", "#c8641b", "#8a8a8a", "#d9d9d9"
RC = {"font.family": "DejaVu Sans", "font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11, "xtick.labelsize": 10,
      "ytick.labelsize": 10, "legend.fontsize": 10, "axes.spines.top": False, "axes.spines.right": False,
      "axes.titlelocation": "left", "figure.dpi": 110, "savefig.dpi": 110, "figure.facecolor": "white"}
NAMES = {"UST2Y": "2 year Treasury yield", "UST10Y": "10 year Treasury yield", "UST5Y": "5 year Treasury yield",
         "UST30Y": "30 year Treasury yield", "UST3M": "3 month Treasury yield", "FF4": "federal funds futures FF4"}


def name(code):
    return NAMES.get(code, "Eurodollar futures " + code if str(code).startswith("ED") else str(code))


def to_image(fig):
    from PIL import Image
    fig.canvas.draw()
    return Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB")


def save_gif(frames, durations, path):
    """One palette for all frames, so that colors do not flicker."""
    from PIL import Image
    strip = Image.new("RGB", (frames[0].width, frames[0].height * 2))
    strip.paste(frames[0], (0, 0))
    strip.paste(frames[-1], (0, frames[0].height))
    palette = strip.quantize(colors=64, method=Image.Quantize.MEDIANCUT)
    quant = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    white = Image.new("RGB", (1, 1), "white").quantize(palette=palette, dither=Image.Dither.NONE).getpixel((0, 0))
    pal = quant[0].getpalette()
    pal[3 * white:3 * white + 3] = [255, 255, 255]          # the background stays pure white
    for q in quant:
        q.putpalette(pal)
    quant[0].save(path, save_all=True, append_images=quant[1:], duration=durations, loop=0, optimize=False)


# ---------------------------------------------------------------------------------------------------------------------
# 1. more series, more factors
def series_frame(n_a, n_b, d=None):
    """Figure 1 of the paper, drawn up to n_a series in panel a and up to n_b futures in panel b."""
    import matplotlib.pyplot as plt
    d = pd.read_csv(os.path.join(E, "number_of_series.csv")) if d is None else d
    one, two = d[d["design"] == "one panel"], d[d["design"] == "two markets"]
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.3), sharey=True, gridspec_kw={"width_ratios": [12, 7], "wspace": 0.12})
    fig.subplots_adjust(left=0.07, right=0.985, top=0.84, bottom=0.37)
    ax = axes[0]
    a = one[one["N"] <= n_a]
    ax.step(one["N"], one["AP_bound"], where="mid", color=GREY, lw=1.0, ls="--", label="largest value the criteria of Ahn and Perez can find")
    cd_all = one[one["CD_5pct"].notna() & (one["CD_5pct"].astype(str) != "")]
    cd = cd_all[cd_all["N"] <= n_a]
    val = np.array([float(str(v).replace(">", "")) + (1 if str(v).startswith(">") else 0) for v in cd["CD_5pct"]])
    over = np.array([str(v).startswith(">") for v in cd["CD_5pct"]], dtype=bool)
    ax.plot(cd["N"], val, color=ORANGE, lw=1.6, zorder=3)
    ax.plot(cd["N"][~over], val[~over], "D", color=ORANGE, ms=6, zorder=4)
    ax.plot(cd["N"][over], val[over], "D", mfc="white", mec=ORANGE, ms=6, zorder=4)
    ax.plot(a["N"], a["AP_seq"], "-o", color=BLUE, lw=1.6, ms=5.5, zorder=5)
    ax.plot(a["N"], a["AP_bic2"], "s", mfc="white", mec=BLUE, ms=6.5, zorder=2)
    # handles for a legend that does not change from frame to frame
    ax.plot([], [], "-D", color=ORANGE, lw=1.6, ms=6, label="Cragg and Donald test, 5 percent")
    ax.plot([], [], "D", mfc="white", mec=ORANGE, ms=6, label="the same: every testable value rejected")
    ax.plot([], [], "-o", color=BLUE, lw=1.6, ms=5.5, label="Ahn and Perez, sequential test")
    ax.plot([], [], "s", mfc="white", mec=BLUE, ms=6.5, label="Ahn and Perez, BIC2")
    ax.set_xlabel("Number of series in the panel")
    ax.set_ylabel("Estimated number of factors")
    ax.set_title("One panel: more series, more factors")
    ax.set_xticks(range(5, 17))
    ax.set_xlim(4.4, 16.6)
    last = a.iloc[-1]
    if int(last["N"]) == 5:
        note = "5 series: the five futures of Gurkaynak, Sack and Swanson (2005)"
    else:
        note = f"{int(last['N'])} series: {name(last['added'])} added"
        if int(last["N"]) == 8:
            note += " (the panel of Swanson 2021)"
    fig.text(0.07, 0.945, note, fontsize=11, color="#333333", ha="left", va="center")
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False)
    ax = axes[1]
    b = two[two["N"] - 5 <= n_b]
    if len(b):
        ax.plot(b["N"] - 5, b["CD_rank_5pct"], "-D", color=ORANGE, lw=1.6, ms=6, zorder=3)
        ax.plot(b["N"] - 5, b["AP_seq"], "-o", color=BLUE, lw=1.6, ms=5.5, zorder=5)
        ax.plot(b["N"] - 5, b["AP_bic2"], "s", mfc="white", mec=BLUE, ms=6.5, zorder=2)
    ax.set_xlabel("Number of futures\n(against five Treasury yields)")
    ax.set_title("Two markets: two or three factors")
    ax.set_xticks(range(5, 12))
    ax.set_xlim(4.6, 11.4)
    top = 7
    for x in axes:
        x.set_ylim(-0.45, top + 0.45)
        x.set_yticks(range(0, top + 1))
    return fig


def make_more_series():
    import matplotlib.pyplot as plt
    d = pd.read_csv(os.path.join(E, "number_of_series.csv"))
    frames, durations = [], []
    with plt.rc_context(RC):
        for n_a in range(5, 17):
            fig = series_frame(n_a, 0, d)
            frames.append(to_image(fig)); plt.close(fig)
            durations.append(1800 if n_a == 8 else 800)
        for n_b in range(5, 12):
            fig = series_frame(16, n_b, d)
            frames.append(to_image(fig)); plt.close(fig)
            durations.append(800)
    durations[-1] = 4000
    save_gif(frames, durations, os.path.join(FIG, "more_series.gif"))
    return len(frames)


# ---------------------------------------------------------------------------------------------------------------------
# 2. correlated noise of neighboring rates
METHODS = [("cd", "Cragg and Donald test\n(one panel of eight series)"),
           ("ap1_seq", "Ahn and Perez, random splits\n(one panel of eight series)"),
           ("ap53_seq", "Ahn and Perez, split by market\n(five futures, three yields)")]


def noise_frame(cell, rho, n, final=False):
    """Shares of the first n artificial panels of one design, by estimated number of factors. The true number is two."""
    import matplotlib.pyplot as plt
    g = cell.iloc[:n]
    fig, axes = plt.subplots(1, 3, figsize=(9.0, 4.0), sharey=True)
    fig.subplots_adjust(left=0.08, right=0.985, top=0.66, bottom=0.14, wspace=0.10)
    cats = [1, 2, 3, 4]
    labels = ["1", "2", "3", "4 or more"]
    for ax, (col, title) in zip(axes, METHODS):
        v = g[col].astype(float).clip(upper=4)
        counts = [int((v == c).sum()) for c in cats]
        sh = [k / len(g) for k in counts]
        colors = [BLUE if c == 2 else (ORANGE if c > 2 else GREY) for c in cats]
        ax.bar(cats, sh, color=colors, width=0.72)
        ax.set_xticks(cats)
        ax.set_xticklabels(labels)
        ax.set_ylim(0, 1.08)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_title(title, fontsize=11)
        if final:
            for c, k, s in zip(cats, counts, sh):
                if k:
                    # two decimals, halves rounded up, as in the tables of the paper
                    ax.text(c, s + 0.02, f"{(200 * k + len(g)) // (2 * len(g)) / 100:.2f}", ha="center", va="bottom", fontsize=10, color="#222222")
    axes[0].set_ylabel("Share of the panels")
    axes[1].set_xlabel("Estimated number of factors (the true number is two)")
    word = {0.0: "not correlated", 0.3: "mildly correlated", 0.6: "strongly correlated"}[rho]
    fig.text(0.08, 0.945, f"Noise of neighboring rates: {word} (correlation {rho:g})", fontsize=13, fontweight="bold", ha="left", va="center")
    fig.text(0.08, 0.875, f"{n} of {len(cell)} artificial panels counted", fontsize=11, color="#333333", ha="left", va="center")
    return fig


def noise_cells():
    p = pd.read_csv(os.path.join(E, "simulation_panels.csv"))
    p = p[(p["sizes"] == "data") & (p["c3"] == 0)]
    return {rho: p[np.isclose(p["rho"], rho)].sort_values("panel").reset_index(drop=True) for rho in (0.0, 0.3, 0.6)}


def make_correlated_noise():
    import matplotlib.pyplot as plt
    cells = noise_cells()
    frames, durations = [], []
    with plt.rc_context(RC):
        for rho, cell in cells.items():
            steps = list(range(10, len(cell) + 1, 10))
            for n in steps:
                last = n == steps[-1]
                fig = noise_frame(cell, rho, n, final=last)
                frames.append(to_image(fig)); plt.close(fig)
                durations.append(3500 if last else 110)
    save_gif(frames, durations, os.path.join(FIG, "correlated_noise.gif"))
    return len(frames)


# ---------------------------------------------------------------------------------------------------------------------
# 3. the search for the minimum (a still picture)
def read_search():
    rows = []
    for line in open(os.path.join(E, "cd_search.txt")):
        m = re.match(r"\s*m0 (\d): W ([\d.]+); first starting point ([\d.]+); share at W ([\d.]+); values (.*)", line)
        if m:
            vals = [(float(a), float(b)) for a, b in re.findall(r"([\d.]+) \(([\d.]+)\)", m.group(5))]
            rows.append({"m0": int(m.group(1)), "W": float(m.group(2)), "first": float(m.group(3)), "values": vals})
    return rows


def search_figure():
    import matplotlib.pyplot as plt
    rows = read_search()
    n_series = 8
    fig, axes = plt.subplots(1, 4, figsize=(9.0, 3.9), sharey=True)
    fig.subplots_adjust(left=0.08, right=0.985, top=0.90, bottom=0.36, wspace=0.12)
    for ax, r in zip(axes, rows):
        m0 = r["m0"]
        df = (n_series - m0) * (n_series - m0 + 1) // 2 - n_series
        crit = chi2.ppf(0.95, df)
        xs = [v for v, _ in r["values"]] + [crit]
        span = max(xs) - min(xs)
        for v, s in r["values"]:
            ax.vlines(v, 0, s, color=BLUE if abs(v - r["W"]) < 0.05 else GREY, lw=7, zorder=3)
        share_first = max(s for v, s in r["values"] if abs(v - r["first"]) < 0.05)
        ax.plot([r["first"]], [share_first + 0.07], marker="v", color=ORANGE, ms=9, zorder=5)
        ax.axvline(crit, color="#333333", lw=1.2, ls="--", zorder=1)
        ax.set_xlim(min(xs) - 0.12 * span, max(xs) + 0.12 * span)
        ax.set_ylim(0, 1.05)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_title(f"Test of {['zero', 'one', 'two', 'three', 'four'][m0]} factor{'s' if m0 != 1 else ''}", fontsize=11)
    axes[0].set_ylabel("Share of 200 starting points")
    fig.text(0.53, 0.235, "Value of the test statistic at the end of the search", ha="center", va="center", fontsize=11)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=BLUE, lw=7, label="smallest value found"),
               Line2D([], [], color=GREY, lw=7, label="other end points of the search"),
               Line2D([], [], color=ORANGE, marker="v", ms=9, ls="", label="end point of the usual starting point"),
               Line2D([], [], color="#333333", lw=1.2, ls="--", label="5 percent critical value")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.53, 0.0), ncol=2, frameon=False)
    return fig


def make_search():
    import matplotlib.pyplot as plt
    with plt.rc_context(RC):
        fig = search_figure()
        fig.savefig(os.path.join(FIG, "search.png"), dpi=220)
        plt.close(fig)


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    os.makedirs(FIG, exist_ok=True)
    print("more_series.gif: frames", make_more_series())
    print("correlated_noise.gif: frames", make_correlated_noise())
    make_search()
    print("search.png written")
