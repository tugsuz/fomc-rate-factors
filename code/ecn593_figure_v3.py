"""Figure 1 of the paper (8 December 2026).

The drawing code is the code of step_figure in ecn593_checks.py with a shorter title for panel b. The figure reads
results/ecn593_2026-12-06/number_of_series.csv.

Run from code/:   python3 ecn593_figure_v3.py
It writes results/ecn593_2026-12-08/fig_number_of_series_plain.png.
The figure of the paper (paper/figures/fig1_number_of_series.png) comes from the same function, drawn with the
font sizes of the paper (9, 8 and 7 points) and with the panel letters a and b.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ecn593_checks as e5

OUT3 = os.environ.get("ECN593_OUT3", os.path.join(e5.ROOT, "results", "ecn593_2026-12-08"))


def step_figure_v3(save=True, name="fig_number_of_series_plain.png"):
    """Figure 1: the estimated number of factors against the number of series. Reads number_of_series.csv.
    Methods:
    1. Sample: Swanson's 213 dates in USMPD (Feb 1994 to June 2019), series as they are.
    2. One panel: the five futures of GSS (2005), then one series added at a time up to 16 series.
    3. Test of the literature (Cragg and Donald): first number of factors not rejected at 5 percent, up to 12 series.
    4. Ahn and Perez (2010): most frequent estimate over 300 random splits, sequential test and BIC2.
    5. Two markets: P futures against five Treasury yields, 300 random orders; rank test of Cragg and Donald at 5 percent.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = pd.read_csv(os.path.join(e5.OUT, "number_of_series.csv"))
    one, two = d[d["design"] == "one panel"], d[d["design"] == "two markets"]
    blue, orange, grey = "#1f4e9c", "#c8641b", "#8a8a8a"
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True, gridspec_kw={"width_ratios": [12, 7], "wspace": 0.12})
    ax = axes[0]
    ax.step(one["N"], one["AP_bound"], where="mid", color=grey, lw=1.0, ls="--", label="largest value the criteria of Ahn and Perez can find")
    cd = one[one["CD_5pct"].notna() & (one["CD_5pct"].astype(str) != "")]
    val = np.array([float(str(v).replace(">", "")) + (1 if str(v).startswith(">") else 0) for v in cd["CD_5pct"]])
    over = np.array([str(v).startswith(">") for v in cd["CD_5pct"]])
    ax.plot(cd["N"], val, color=orange, lw=1.4, zorder=3)
    ax.plot(cd["N"][~over], val[~over], "D", color=orange, ms=5, zorder=4, label="Cragg and Donald test, 5 percent")
    if over.any():
        ax.plot(cd["N"][over], val[over], "D", mfc="white", mec=orange, ms=5, zorder=4, label="the same: every testable value rejected")
    ax.plot(one["N"], one["AP_seq"], "-o", color=blue, lw=1.4, ms=4.5, zorder=5, label="Ahn and Perez, sequential test")
    ax.plot(one["N"], one["AP_bic2"], "s", mfc="white", mec=blue, ms=5.5, zorder=2, label="Ahn and Perez, BIC2")
    ax.set_xlabel("Number of series in the panel")
    ax.set_ylabel("Estimated number of factors")
    ax.set_title("One panel: more series, more factors")
    ax.set_xticks(range(5, 17))
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False)
    ax = axes[1]
    ax.plot(two["N"] - 5, two["CD_rank_5pct"], "-D", color=orange, lw=1.4, ms=5, zorder=3)
    ax.plot(two["N"] - 5, two["AP_seq"], "-o", color=blue, lw=1.4, ms=4.5, zorder=5)
    ax.plot(two["N"] - 5, two["AP_bic2"], "s", mfc="white", mec=blue, ms=5.5, zorder=2)
    ax.set_xlabel("Number of futures (against five Treasury yields)")
    ax.set_title("Two markets: two or three factors")
    ax.set_xticks(range(5, 12))
    top = np.nanmax([val.max(), one["AP_bound"].max(), one["AP_seq"].max()])
    for a in axes:
        a.set_ylim(-0.45, top + 0.45)
        a.set_yticks(range(0, int(top) + 1))
        a.margins(x=0.05)
    if save:
        os.makedirs(OUT3, exist_ok=True)
        fig.savefig(os.path.join(OUT3, name), dpi=300, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    step_figure_v3()
    print("written:", os.path.join(OUT3, "fig_number_of_series_plain.png"))
