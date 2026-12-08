"""The paper: fill the tables, check the numbers in the text, write sources.md (8 December 2026).

Run from code/:   python3 ecn593_paper_tables_v3.py
It reads the result files in results/ecn593_2026-12-06/ (written by ecn593_checks.py) and the paper
paper/ECN_593_Applied_Project_Mehmet_Tugsuz.tex. It does three things:
  1. It writes the tables of the paper between the lines "%%BEGIN:name" and "%%END:name" of the .tex file.
  2. It builds every number of the text again from the result files and checks that the text has it (a list of sentences
     parts, each with its source file). It prints the parts that it does not find. The last line gives the count.
  3. It writes paper/sources.md: every checked part of the text with its source file.
No result file is changed. Notation as in ecn593_checks.py: m (all factors), r (rank of the cross-covariance of two groups), m0 and r0 under test.
"""
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("ECN593_ROOT", os.path.dirname(HERE))
E = os.environ.get("ECN593_OUT", os.path.join(ROOT, "results", "ecn593_2026-12-06"))
PAPER = os.environ.get("ECN593_PAPER", os.path.join(ROOT, "paper"))
TEX = os.path.join(PAPER, "ECN_593_Applied_Project_Mehmet_Tugsuz.tex")

SWANSON_T2 = {"T": 241, "W2": 28.5, "p2": 0.008, "W3": 11.7, "p3": 0.111}       # Swanson (2021), Table 2, as printed in the paper
HEAD = r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}"


def half_up(x):
    """A share rounded to two decimals, halves up (0.415 is 0.42). Shares are counts over 200 or 300, so halves occur."""
    from decimal import Decimal, ROUND_HALF_UP
    return x if pd.isna(x) else float(Decimal(repr(round(float(x), 6))).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def csv(name, raw=False):
    d = pd.read_csv(os.path.join(E, name))
    if not raw:
        for c in d.columns:
            if d[c].dtype == float and (c.endswith(("_share", "_correct", "_over")) or c.startswith(("share", "rej", "CD_rej", "CD1_rej", "zero_m0"))):
                d[c] = d[c].map(half_up)
    return d


def txt(name):
    with open(os.path.join(E, name)) as f:
        return f.read()


def p3(x):
    return "$<$0.001" if x < 0.0005 else f"{x:.3f}"


def est(s):
    s = str(s).strip()
    return "$>" + s[1:].strip() + "$" if s.startswith(">") else s


# ---------------------------------------------------------------------------------------------- tables
def table_cd():
    c = csv("cd_test.csv")
    c = c[(c["N"] == 8) & (c["scaling"] == "not scaled")]
    labels = [("A", "Main sample: his dates in USMPD"), ("A_no_18mar2009", "Main sample without 18 March 2009"),
              ("A_scheduled", "Main sample, scheduled meetings only"), ("pre2009", "February 1994 to December 2008"),
              ("from2009", "January 2009 to June 2019"), ("all", "All statements to September 2026"),
              ("all_scheduled", "All scheduled statements to September 2026")]
    out = [HEAD + "lrcccccc@{}}", r"\toprule",
           r" & & \multicolumn{2}{c}{$m_0 = 2$} & \multicolumn{2}{c}{$m_0 = 3$} & \multicolumn{2}{c}{Estimate} \\",
           r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(l){7-8}",
           r"Sample & $T$ & $W$ & $p$ & $W$ & $p$ & 5 percent & First start \\", r"\midrule",
           f"Swanson (2021), his data & {SWANSON_T2['T']} & {SWANSON_T2['W2']:.1f} & {SWANSON_T2['p2']:.3f} & {SWANSON_T2['W3']:.1f} & "
           f"{SWANSON_T2['p3']:.3f} & 3 & \\\\", r"\addlinespace[3pt]"]
    for key, lab in labels:
        g = c[c["sample"] == key].set_index("m0")
        out.append(f"{lab} & {int(g['T'].iloc[0])} & {g.loc[2, 'W']:.1f} & {p3(g.loc[2, 'P'])} & {g.loc[3, 'W']:.1f} & {p3(g.loc[3, 'P'])} & "
                   f"{est(g['estimate_5pct'].iloc[0])} & {est(g['estimate_first_start'].iloc[0])} \\\\")
    return out + [r"\bottomrule", r"\end{tabular*}"]


def table_search():
    s = csv("cd_search.csv").set_index("m0")
    c = csv("cd_test.csv")
    c = c[(c["N"] == 8) & (c["scaling"] == "not scaled") & (c["sample"] == "A")].set_index("m0")
    out = [HEAD + "cccccc@{}}", r"\toprule",
           r"$m_0$ & $W$ & First start & Share & Zero variances & Without bound \\", r"\midrule"]
    for m0 in [1, 2, 3, 4]:
        out.append(f"{m0} & {s.loc[m0, 'W']:.1f} & {s.loc[m0, 'first_start']:.1f} & {s.loc[m0, 'share_at_W']:.2f} & "
                   f"{int(c.loc[m0, 'zero_variances'])} & {c.loc[m0, 'W_without_bound']:.1f} \\\\")
    return out + [r"\bottomrule", r"\end{tabular*}"]


AP_DESIGNS = [("one panel 4 and 4", "One panel, 4 and 4", 4, 4), ("two markets 5 and 3", "Two markets, 5 and 3", 5, 3),
              ("two markets 5 and 5", "Two markets, 5 and 5", 5, 5)]


def table_ap():
    a = csv("ahn_perez.csv")
    a = a[a["sample"] == "A"]
    out = [HEAD + "lccccc@{}}", r"\toprule", r"\multicolumn{6}{@{}l}{\emph{A. $J$ statistics}} \\",
           r" & $r_0 = 0$ & $r_0 = 1$ & $r_0 = 2$ & $r_0 = 3$ & $r_0 = 4$ \\", r"\midrule"]
    for key, lab, P, Q in AP_DESIGNS:
        g = a[(a["design"] == key) & (a["scaling"] == "not scaled")].iloc[0]
        cells = []
        for L in range(5):
            v = g.get(f"medJ{L}", np.nan)
            cells.append("" if pd.isna(v) else f"{v:.1f} [{p3(chi2.sf(v, (P - L) * (Q - L)))}]")
        out.append(lab + " & " + " & ".join(cells) + r" \\")
    out += [r"\addlinespace[4pt]", r"\multicolumn{6}{@{}l}{\emph{B. Estimates: most frequent value [share]}} \\",
            r" & Sequential test & BIC1 & BIC2 & BIC3 & \\", r"\midrule"]
    for key, lab, P, Q in AP_DESIGNS:
        g = a[(a["design"] == key) & (a["scaling"] == "not scaled")].iloc[0]
        out.append(lab + " & " + " & ".join(f"{int(g[c])} [{g[c + '_share']:.2f}]" for c in ["seq", "bic1", "bic2", "bic3"]) + r" & \\")
    return out + [r"\bottomrule", r"\end{tabular*}"]


SPLIT_DESIGNS = ["Two factors, uncorrelated noise", "Three factors, the third in both markets",
                 "Two factors, correlated noise of the yields only", "Two factors, correlated noise inside both markets"]


def table_splits():
    s = csv("ahn_perez_splits.csv")
    s = s[s["L"] == 2]
    labels = [("A", "Main sample"), ("A_scheduled", "Main sample, scheduled meetings only"), ("pre2009", "February 1994 to December 2008"),
              ("from2009", "January 2009 to June 2019"), ("all", "All statements to September 2026")]
    out = [HEAD + "lcccc@{}}", r"\toprule", r" & & \multicolumn{2}{c}{Treasury yields in} & \\", r"\cmidrule(lr){3-4}",
           r" & $T$ & One group & Both groups & Like the data \\", r"\midrule", r"\multicolumn{5}{@{}l}{\emph{A. Data}} \\"]
    for key, lab in labels:
        g = s[s["sample"] == key].set_index("splits")
        out.append(f"{lab} & {int(g['T'].iloc[0])} & {g.loc['yields in one group', 'share_rejected_5pct']:.2f} & "
                   f"{g.loc['yields not in one group', 'share_rejected_5pct']:.2f} & \\\\")
    out += [r"\addlinespace[4pt]", r"\multicolumn{5}{@{}l}{\emph{B. Artificial panels}} \\"]
    d = csv("splits_simulation.csv")
    for lab, (_, row) in zip(SPLIT_DESIGNS, d.iterrows()):
        out.append(f"{lab} & 213 & {row['rej2_yields_one_group']:.2f} & {row['rej2_yields_both_groups']:.2f} & {row['share_panels_like_data']:.2f} \\\\")
    return out + [r"\bottomrule", r"\end{tabular*}"]


def table_sim():
    s = csv("simulation.csv")
    out = [HEAD + "lccccccccc@{}}", r"\toprule",
           r" & & & & \multicolumn{2}{c}{CD} & \multicolumn{2}{c}{AP 4+4} & \multicolumn{2}{c}{Split by market} \\",
           r"\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(l){9-10}",
           r"Event sizes & $\rho$ & $c_3$ & True & Correct & Rejects two & Seq. & BIC2 & AP 5+3 & AP 5+5 \\", r"\midrule"]
    last = None
    for _, r in s.iterrows():
        if last is not None and (r["sizes"], r["rho"]) != last:
            out.append(r"\addlinespace[2pt]")
        last = (r["sizes"], r["rho"])
        out.append(f"{r['sizes']} & {r['rho']:g} & {r['c3']:g} & {int(r['true'])} & {r['cd_correct']:.2f} & {r['CD_rej_m0_2']:.2f} & "
                   f"{r['ap1_seq_correct']:.2f} & {r['ap1_bic2_correct']:.2f} & {r['ap53_seq_correct']:.2f} & "
                   f"{r['ap55_seq_correct']:.2f} \\\\")
    return out + [r"\bottomrule", r"\end{tabular*}"]


NAMES = {"UST2Y": "2 year yield", "UST10Y": "10 year yield", "UST5Y": "5 year yield", "UST30Y": "30 year yield", "UST3M": "3 month yield"}


def table_series():
    d = csv("number_of_series.csv")
    one, two = d[d["design"] == "one panel"], d[d["design"] == "two markets"]
    out = [HEAD + "clcccc@{}}", r"\toprule", r"\multicolumn{6}{@{}l}{\emph{A. One panel}} \\",
           r"Series & Added & CD & Sequential test & BIC2 & Bound \\", r"\midrule"]
    for _, r in one.iterrows():
        added = "MP1, MP2, ED2, ED3, ED4" if pd.isna(r["added"]) or r["added"] == "" else NAMES.get(r["added"], r["added"])
        cd = "" if pd.isna(r["CD_5pct"]) or str(r["CD_5pct"]) == "" else est(r["CD_5pct"])
        out.append(f"{int(r['N'])} & {added} & {cd} & {int(r['AP_seq'])} [{r['AP_seq_share']:.2f}] & {int(r['AP_bic2'])} [{r['AP_bic2_share']:.2f}] & "
                   f"{int(r['AP_bound'])} \\\\")
    out += [r"\addlinespace[4pt]", r"\multicolumn{6}{@{}l}{\emph{B. Two markets: futures against five Treasury yields}} \\",
            r"Futures & Added & CD rank & Sequential test & BIC2 & $p$ of rank two \\", r"\midrule"]
    for _, r in two.iterrows():
        added = "MP1, MP2, ED2, ED3, ED4" if pd.isna(r["added"]) or r["added"] == "" else NAMES.get(r["added"], r["added"])
        p2 = float(str(r["CD_rank_P"]).split()[2])
        out.append(f"{int(r['N']) - 5} & {added} & {int(r['CD_rank_5pct'])} & {int(r['AP_seq'])} [{r['AP_seq_share']:.2f}] & "
                   f"{int(r['AP_bic2'])} [{r['AP_bic2_share']:.2f}] & {p2:.3f} \\\\")
    return out + [r"\bottomrule", r"\end{tabular*}"]


TABLES = {"cd": table_cd, "search": table_search, "ap": table_ap, "splits": table_splits, "sim": table_sim, "series": table_series}


def fill_tables(tex):
    for name, fn in TABLES.items():
        block = "%%BEGIN:" + name + "\n" + "\n".join(fn()) + "\n%%END:" + name
        pat = re.compile(r"%%BEGIN:" + name + r"\n.*?%%END:" + name, re.S)
        if not pat.search(tex):
            raise SystemExit(f"markers for table {name} not found in the .tex file")
        tex = pat.sub(lambda m_: block, tex)
    return tex


# ---------------------------------------------------------------------------------------------- checks of the text
def checks():
    """A list of (part of the text, source). Every part is built here from the result files."""
    out = []
    add = lambda part, src: out.append((part, src))
    c = csv("cd_test.csv")
    c8 = c[(c["N"] == 8) & (c["scaling"] == "not scaled")]
    cd = lambda smp, m0: c8[(c8["sample"] == smp) & (c8["m0"] == m0)].iloc[0]
    s = csv("cd_search.csv").set_index("m0")
    a = csv("ahn_perez.csv")
    ap = lambda smp, design, scaling="not scaled": a[(a["sample"] == smp) & (a["design"] == design) & (a["scaling"] == scaling)].iloc[0]
    sim = csv("simulation.csv")
    row = lambda sizes, rho, c3: sim[(sim["sizes"] == sizes) & (np.isclose(sim["rho"], rho)) & (np.isclose(sim["c3"], c3))].iloc[0]
    ser = csv("number_of_series.csv")
    one, two = ser[ser["design"] == "one panel"].set_index("N"), ser[ser["design"] == "two markets"].set_index("N")
    pc = csv("panel_checks.csv")
    ptxt, stxt, atxt, ntxt, simtxt = txt("panel.txt"), txt("cd_search.txt"), txt("ahn_perez.txt"), txt("number_of_series.txt"), txt("simulation.txt")
    pct = lambda x: f"{100 * x:.0f}"

    # --- data
    n_all = int(re.search(r"Dates in Swanson's file: (\d+)", ptxt).group(1))
    n_before = int(re.search(r"Before February 1994 \(not in USMPD\): (\d+)", ptxt).group(1))
    m_pan = re.search(r"Of these in USMPD: (\d+) \(unscheduled: (\d+)\)", ptxt)
    n_pan, n_unsched = int(m_pan.group(1)), int(m_pan.group(2))
    add(f"Of Swanson's {n_all} dates, {n_pan} are in USMPD, {n_unsched} of them unscheduled. The {n_before} dates of 1991 to 1993 are missing.",
        "panel.txt")
    add(f"main sample has $T = {n_pan}$", "panel.txt")
    r2 = pc[pc["check"] == "Swanson factor on eight USMPD series"]["value"].values
    add(f"the $R^2$ is {r2[0]:.3f} for the federal funds rate factor, {r2[1]:.3f} for the forward guidance factor and {r2[2]:.3f} for the LSAP factor", "panel_checks.csv")
    T = {k: int(cd(k, 2)["T"]) for k in ["A_scheduled", "pre2009", "from2009", "all", "all_scheduled"]}
    add(f"scheduled meetings only ($T = {T['A_scheduled']}$); its dates before 2009 ($T = {T['pre2009']}$) and from 2009 on ($T = {T['from2009']}$)", "cd_test.csv")
    add(f"the date that Swanson leaves out ($T = {T['all']}$); and the scheduled ones among them ($T = {T['all_scheduled']}$)", "cd_test.csv")
    add(f"which is {0.05 * np.sqrt(500 / n_pan):.3f} for $T = {n_pan}$", "formula 0.05 sqrt(500/T)")
    df = [8 * 9 // 2 - (8 * m + 8) + m * (m - 1) // 2 for m in range(5)]
    add(f"these are {df[0]}, {df[1]}, {df[2]}, {df[3]} and {df[4]} for $m_0 = 0, \\dots, 4$", "formula (4)")
    add(f"{8 * 9 // 2} at $N = 8$ and {12 * 13 // 2} at $N = 12$", "N(N+1)/2")

    # --- the test of the literature
    add(f"rejects two factors ($W = {cd('A', 2)['W']:.1f}$, $p = {cd('A', 2)['P']:.3f}$) and does not reject three ($W = {cd('A', 3)['W']:.1f}$, $p = {cd('A', 3)['P']:.3f}$)", "cd_test.csv, main sample")
    add(f"Swanson reports {SWANSON_T2['W2']:.1f} ($p = {SWANSON_T2['p2']:.3f}$) and {SWANSON_T2['W3']:.1f} ($p = {SWANSON_T2['p3']:.3f}$)", "Swanson (2021), Table 2")
    add(f"two factors are rejected as well ($W = {cd('pre2009', 2)['W']:.1f}$, $p = {cd('pre2009', 2)['P']:.3f}$)", "cd_test.csv, Feb 1994 to Dec 2008")
    add(f"left out ($p = {cd('A_scheduled', 3)['P']:.3f}$ for three factors), when all statements to 2026 are used ($p = {cd('all', 3)['P']:.3f}$), and for the scheduled statements to 2026 ($p = {cd('all_scheduled', 3)['P']:.3f}$)", "cd_test.csv")
    e5 = {k: str(cd(k, 2)["estimate_5pct"]) for k in c8["sample"].unique()}
    e1 = {k: str(cd(k, 2)["estimate_first_start"]) for k in c8["sample"].unique()}
    words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven"}
    n_four = sum(v != "3" for v in e5.values())
    add(f"in {words[n_four]} of {words[len(e5)]} samples", "cd_test.csv: estimate at 5 percent by sample")
    assert all(e5[k] == "3" for k in ["A", "A_no_18mar2009", "pre2009", "from2009"]) and e5["A_scheduled"] == "4" and e5["all"] == "4" and e5["all_scheduled"] == "4"
    n_diff = sum(e5[k] != e1[k] for k in e5)
    add(f"On {words[n_diff]} other samples it is not", "cd_test.csv: estimate with the first starting point only")
    T_half = c8[c8["m0"] == 2].set_index("sample")["T"].astype(int)
    add(f"have only {T_half['pre2009']} and {T_half['from2009']} events for the {8 * 9 // 2} variances and covariances of eight series", "cd_test.csv: T of the two halves")
    share36 = float(re.search(r"m0 2:.*?36\.0 \((0\.\d+)\)", stxt).group(1))
    add(f"the first starting point ends at {s.loc[2, 'first_start']:.1f}. The smallest value that I find is {s.loc[2, 'W']:.1f}. Of 200 starting points, "
        f"{pct(s.loc[2, 'share_at_W'])} percent reach it and {pct(share36)} percent end at {s.loc[2, 'first_start']:.1f}", "cd_search.csv; cd_search.txt")
    add(f"the usual starting point stops at {s.loc[2, 'first_start']:.1f}, while the smallest value is {s.loc[2, 'W']:.1f}, and only {pct(s.loc[2, 'share_at_W'])} percent", "cd_search.csv")
    z = {m: int(cd("A", m)["zero_variances"]) for m in [1, 2, 3, 4]}
    assert min(z[1], z[2], z[4]) == 1 and max(z[1], z[2], z[4]) == 3 and z[3] == 0
    add("between one and three fitted noise variances are zero. At the minimum for three factors none is zero", "cd_test.csv, main sample: zero_variances")

    # --- Ahn and Perez, one panel
    blk = atxt.split("Swanson's dates in USMPD, Feb 1994 to June 2019; not scaled")[1].split("(b) two markets")[0]
    sh = lambda crit: {int(k): float(v) for k, v in re.findall(r"(\d): (0\.\d+|1\.00)", re.search(crit + r" \{(.*?)\}", blk).group(1))}
    seq, b2 = sh("seq"), sh("bic2")
    rej = [float(x) for x in re.search(r"share of splits that reject at 5%:\s+([\d. ]+)", blk).group(1).split()]
    add(f"three factors in {pct(seq[3])} percent of the splits, two in {pct(seq[2])} percent and more than three in {pct(seq[4])} percent. BIC2 gives three in {pct(b2[3])} percent and two in {pct(b2[2])} percent. "
        f"Two factors are rejected at 5 percent in {pct(rej[2])} percent of the splits, three factors in {pct(rej[3])} percent", "ahn_perez.txt, main sample, not scaled, part (a)")
    g1 = a[(a["design"] == "one panel 4 and 4") & (a["scaling"] == "not scaled")]
    assert (g1["seq"] == 3).all() and (g1["bic2"] == 3).all() and len(g1) == 7
    add(f"shares between {g1['seq_share'].min():.2f} and {g1['seq_share'].max():.2f} for the sequential test and between {g1['bic2_share'].min():.2f} and {g1['bic2_share'].max():.2f} for BIC2", "ahn_perez.csv, one panel, seven samples")
    add(f"The shares here, {pct(b2[3])} and {pct(b2[2])} percent", "ahn_perez.txt")
    m = ap("A", "one panel 4 and 4")
    assert int(m["bic1"]) == 0 and int(m["bic3"]) == 1
    add(f"They give zero and one factor ({pct(m['bic1_share'])} and {pct(m['bic3_share'])} percent of the splits)", "ahn_perez.csv, main sample, one panel")

    # --- Ahn and Perez, two markets
    t3, t5 = ap("A", "two markets 5 and 3"), ap("A", "two markets 5 and 5")
    add(f"are {t3['cc1']:.3f}, {t3['cc2']:.3f} and {t3['cc3']:.3f}", "ahn_perez.csv, main sample, five futures and three yields")
    add(f"rejects $r = 1$ ($p = {chi2.sf(t3['medJ1'], 8):.3f}$) and does not reject $r = 2$ ($J = {t3['medJ2']:.1f}$ with 3 degrees of freedom, $p = {chi2.sf(t3['medJ2'], 3):.3f}$)", "ahn_perez.csv: median J")
    assert int(t3["seq"]) == 2 and int(t3["bic2"]) == 2 and t3["seq_share"] == 1.0 and t3["bic2_share"] == 1.0 and int(t3["CD_seq5"]) == 2
    add("give $r = 2$ in all 300 orders of the futures", "ahn_perez.csv")
    add(f"agrees ($p = {t3['P_CD2']:.3f}$ for rank two)", "ahn_perez.csv: P_CD2")
    assert int(t5["seq"]) == 2 and int(t5["bic2"]) == 2 and t5["bic2_share"] == 1.0
    add(f"the answer is again two ({pct(t5['seq_share'])} percent of the orders for the sequential test, all orders for BIC2)", "ahn_perez.csv, five futures and five yields")
    o = a[(a["design"] == "two markets 5 and 3") & (a["scaling"] == "not scaled") & (a["sample"] != "A")]["seq"].astype(int).tolist()
    add(f"In the {words[len(o)]} other samples the sequential test gives $r = 2$ in {words[o.count(2)]} and $r = 3$ in {words[o.count(3)]}", "ahn_perez.csv, five futures and three yields")

    # --- the 70 splits
    sp = csv("ahn_perez_splits.csv")
    g = sp[(sp["sample"] == "A") & (sp["L"] == 2)].set_index("splits")["share_rejected_5pct"]
    assert g["yields in one group"] == 0.0
    add(f"When the yields are in both groups, they are rejected in {pct(g['yields not in one group'])} percent of the tests", "ahn_perez_splits.csv, main sample")
    d = csv("splits_simulation.csv")
    add(f"give the same pattern, {d.loc[1, 'rej2_yields_one_group']:.2f} against {d.loc[1, 'rej2_yields_both_groups']:.2f} on average", "splits_simulation.csv, three factors")
    add(f"correlated noise inside both markets give {d.loc[3, 'rej2_yields_one_group']:.2f} against {d.loc[3, 'rej2_yields_both_groups']:.2f}", "splits_simulation.csv")

    # --- the number of series
    cdv = {n: str(one.loc[n, "CD_5pct"]) for n in range(5, 13)}
    assert [cdv[n] for n in (8, 9, 10, 11, 12)] == ["3", "4", "4", "5", "4"]
    add("The test of the literature gives four with 9, 10 and 12 series and five with 11", "number_of_series.csv")
    assert [int(one.loc[n, "AP_seq"]) for n in range(8, 17)] == [3, 4, 4, 4, 4, 5, 5, 5, 4]
    add("gives four with 9 to 12 series and five with 13 to 15", "number_of_series.csv")
    add(f"Its shares fall to between {one.loc[9:16, 'AP_seq_share'].min():.2f} and {one.loc[9:16, 'AP_seq_share'].max():.2f}", "number_of_series.csv, 9 to 16 series")
    assert [int(one.loc[n, "AP_bic2"]) for n in range(8, 17)] == [3, 3, 4, 4, 1, 0, 0, 0, 0]
    add("BIC2 rises to four with 10 and 11 series and then drops to one and zero", "number_of_series.csv")
    add(f"Its weighting matrix then has {13 * 14 // 2} rows or more, and there are {int(one.loc[13, 'T'])} events", "N(N+1)/2 at 13 series; number_of_series.csv")
    assert int(two.loc[10, "AP_seq"]) == 2 and all(int(two.loc[n, "AP_seq"]) == 3 for n in range(11, 17)) and (two["CD_rank_5pct"] == 2).all()
    sh3 = two.loc[11:16, "AP_seq_share"]
    add(f"the sequential test gives three, in {pct(sh3.min())} to {pct(sh3.max())} percent of the orders", "number_of_series.csv, two markets")
    cc = {int(p): float(v) for p, v in re.findall(r"P\s+(\d+) futures and 5 yields.*?cc \d\.\d+ \d\.\d+ (\d\.\d+)", ntxt)}
    add(f"rises from {cc[5]:.3f} to {cc[7]:.3f} with these two futures", "number_of_series.txt: third canonical correlation")
    p2 = [float(str(v).split()[2]) for v in two["CD_rank_P"]]
    add(f"with $p$-values between {min(p2):.2f} and {max(p2):.2f} for rank two", "number_of_series.csv: CD_rank_P")

    # --- artificial panels
    shr = [float(x) for x in re.search(r"Shares of the first four principal components in the data: ([\d. ]+)", simtxt).group(1).split()[:3]]
    add(f"which hold {100 * shr[0]:.1f}, {100 * shr[1]:.1f} and {100 * shr[2]:.1f} percent of the variance", "simulation.txt, header")
    add(f"standard error of at most {np.sqrt(0.25 / 200):.3f}", "sqrt(0.25/200)")
    r00, r01, r05, r025 = row("data", 0, 0), row("data", 0, 1), row("data", 0, 0.5), row("data", 0, 0.25)
    e00 = row("equal", 0, 0)
    add(f"both methods find two factors when there are two ({r00['cd_correct']:.2f} and {r00['ap1_seq_correct']:.2f})", "simulation.csv, row (data, 0, 0)")
    pan_sim = csv("simulation_panels.csv", raw=True)
    cell = lambda sizes: pan_sim[(pan_sim["sizes"] == sizes) & (pan_sim["rho"] == 0) & (pan_sim["c3"] == 0)]
    gd, ge = cell("data"), cell("equal")
    add(f"rejects the true two factors in {int((gd['cd_p2'] < 0.05).sum())} of the {len(gd)} panels, where the level of 5 percent calls for 10", "simulation_panels.csv, row (data, 0, 0)")
    add(f"With equal events it rejects them in {int((ge['cd_p2'] < 0.05).sum())} of {len(ge)}", "simulation_panels.csv, row (equal, 0, 0)")
    mx = max(int((g_[c_] > 2).sum()) for g_ in (gd, ge) for c_ in ("ap1_seq", "ap1_bic2"))
    add(f"Ahn and Perez count too many factors in at most {mx} of {len(gd)} panels", "simulation_panels.csv, rows (data, 0, 0) and (equal, 0, 0)")
    b1d, b3d = int((gd["ap1_bic1"] == 2).sum()), int((gd["ap1_bic3"] == 2).sum())
    assert b1d == 0 and int((ge["ap1_bic1"] == 2).sum()) == len(ge) and int((ge["ap1_bic3"] == 2).sum()) == len(ge)
    add(f"BIC1 finds two in none of the {len(gd)} panels and BIC3 in {b3d}. When all events are alike, both find two in all {len(ge)} panels", "simulation_panels.csv, rows (data, 0, 0) and (equal, 0, 0)")
    add(f"is found in {r01['cd_correct']:.2f} of the panels by the test of the literature and in {r01['ap1_seq_correct']:.2f} by Ahn and Perez. "
        f"At half that size the order turns: {r05['cd_correct']:.2f} against {r05['ap1_seq_correct']:.2f}", "simulation.csv, rows (data, 0, 1) and (data, 0, 0.5)")
    q = max(r025["cd_correct"], r025["ap1_seq_correct"], r025["ap1_bic2_correct"], r025["ap53_seq_correct"], r025["ap55_seq_correct"])
    add(f"At a quarter no method finds it in more than {pct(q)} percent of the panels", "simulation.csv, row (data, 0, 0.25)")
    r30, r60 = row("data", 0.3, 0), row("data", 0.6, 0)
    add(f"is right in {r30['cd_correct']:.2f} of the panels and finds more than two factors in {r30['cd_over']:.2f}. Ahn and Perez with random splits find more than two in {r30['ap1_seq_over']:.2f} (sequential test) and {r30['ap1_bic2_over']:.2f} (BIC2)", "simulation.csv, row (data, 0.3, 0)")
    add(f"finds too many factors in {pct(r30['cd_over'])} percent of the panels, and the estimator of Ahn and Perez in {pct(r30['ap1_seq_over'])} to {pct(r30['ap1_bic2_over'])} percent", "simulation.csv, row (data, 0.3, 0)")
    add(f"it finds too many factors in {pct(r30['cd_over'])} percent of the panels, against {pct(r30['ap1_seq_over'])} to {pct(r30['ap1_bic2_over'])} percent for Ahn and Perez", "simulation.csv, row (data, 0.3, 0)")
    assert max(r60["cd_correct"], r60["ap1_seq_correct"], r60["ap1_bic2_correct"]) < 0.25
    two_f, three_f = sim[sim["c3"] == 0], sim[sim["c3"] > 0]
    lo, hi = two_f[["ap53_seq_correct", "ap55_seq_correct"]].values.min(), two_f[["ap53_seq_correct", "ap55_seq_correct"]].values.max()
    add(f"The split by market is right in {lo:.2f} to {hi:.2f} of the panels at every $\\rho$", "simulation.csv, rows with two factors")
    add(f"The split by market stays right in {pct(lo)} to {pct(hi)} percent of the panels", "simulation.csv, rows with two factors")
    lo3, hi3 = three_f[["ap53_seq_correct", "ap55_seq_correct"]].values.min(), three_f[["ap53_seq_correct", "ap55_seq_correct"]].values.max()
    add(f"gives three in only {lo3:.2f} to {hi3:.2f} of the panels", "simulation.csv, rows with three factors")
    add(f"in only {pct(lo3)} to {pct(hi3)} percent of the artificial panels", "simulation.csv, rows with three factors")
    add(f"a noise variance is zero in {pct(r00['zero_m0_2'])} percent of the panels at the true two factors and in {pct(r01['zero_m0_3'])} percent at the true three", "simulation.csv: zero_m0_2, zero_m0_3")
    add(f"rejects two factors in {r01['CD1_rej_m0_2']:.2f} of the panels with the first starting point alone and in {r01['CD_rej_m0_2']:.2f} with the wider search", "simulation.csv, row (data, 0, 1)")
    add(f"my sample has {n_pan} of his {n_all} dates", "panel.txt")
    return out


def main():
    with open(TEX) as f:
        tex = f.read()
    tex = fill_tables(tex)
    with open(TEX, "w") as f:
        f.write(tex)
    flat = re.sub(r"\s+", " ", re.sub(r"(?m)^%.*$", "", tex))
    lst = checks()
    missing = [(p, s) for p, s in lst if re.sub(r"\s+", " ", p) not in flat]
    for p, s in missing:
        print("NOT FOUND in the text:", p, "| source:", s)
    lines = ["# Sources of the numbers in the ECN 593 paper", "",
             "Written by `code/ecn593_paper_tables_v3.py`. All files are in `results/ecn593_2026-12-06/`.",
             "The tables of the paper are written by the same script from these csv files:",
             "Table 2 `cd_test.csv`; Table 3 `cd_search.csv` and `cd_test.csv`; Table 4 `ahn_perez.csv`; Table 5 `ahn_perez_splits.csv` and",
             "`splits_simulation.csv`; Table 6 `simulation.csv`; Table 7 (appendix) `number_of_series.csv`. Figure 1: `fig_number_of_series.png` in",
             "`results/ecn593_2026-12-08/` (`code/ecn593_figure_v3.py`). Table 1 has no numbers from the data.", "",
             "Each line below is a part of the text that the script built again from the files and found in the paper.", "",
             "| Part of the text | Source | Found |", "|---|---|---|"]
    for p, s in lst:
        lines.append(f"| {p.replace('|', '/')} | `{s}` | {'no' if (p, s) in missing else 'yes'} |")
    lines += ["", "Statements about methods are marked in the .tex file with comment lines (`% AP10`, `% CD97`, `% GSS05`, `% SW21`, `% ADP18`),",
              "and readings that are mine with `% MINE`."]
    with open(os.path.join(PAPER, "sources.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"tables written: {len(TABLES)}; parts of the text checked: {len(lst)}; not found: {len(missing)}")
    return len(missing)


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
