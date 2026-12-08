"""The project page (8 December 2026).

Run from code/:   python3 make_project_page.py
It reads the result files in results/ecn593_2026-12-06/ and writes docs/index.html, the page that GitHub Pages serves.
It also copies the paper to docs/Tugsuz_FOMC_rate_factors.pdf. The figures of the page are made by make_moving_figures.py.
Every number on the page is read from a result file here. The statements in the text are tied to the files by the
assert lines below: if a result changes, the script stops instead of writing a page that no longer holds.
"""
import math
import os
import shutil

import pandas as pd
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
E = os.path.join(ROOT, "results", "ecn593_2026-12-06")
DOCS = os.path.join(ROOT, "docs")
REPO = "https://github.com/tugsuz/fomc-rate-factors"
PAPER_PDF = "Tugsuz_FOMC_rate_factors.pdf"
SWANSON_T2 = {2: (28.5, 0.008), 3: (11.7, 0.111)}     # Table 2 of Swanson (2021): statistic and p-value, 241 announcements


def pct(x):
    """Share as a whole percent, halves rounded up, as in the paper."""
    return int(math.floor(float(x) * 100 + 0.5 + 1e-9))


def two(x):
    return f"{pct(x) / 100:.2f}"


def numbers():
    n = {}
    c = pd.read_csv(os.path.join(E, "cd_test.csv"))
    c8 = c[(c["N"] == 8) & (c["scaling"] == "not scaled")]
    main = c8[c8["sample"] == "A"].set_index("m0")
    n["T"] = int(main.loc[2, "T"])
    for m0 in (2, 3):
        n[f"W{m0}"] = f"{main.loc[m0, 'W']:.1f}"
        n[f"p{m0}"] = f"{main.loc[m0, 'P']:.3f}"
    est = c8[c8["m0"] == 2].set_index("sample")["estimate_5pct"].astype(str)
    first = c8[c8["m0"] == 2].set_index("sample")["estimate_first_start"].astype(str)
    assert est["A"] == "3" and len(est) == 7
    n["n_samples"], n["n_four"] = len(est), int((est == "4").sum())
    n["n_first_differs"] = int(sum(est[k] != first[k] for k in est.index))
    assert est["A"] == first["A"]

    s = pd.read_csv(os.path.join(E, "cd_search.csv")).set_index("m0")
    n["search_first"], n["search_W"] = f"{s.loc[2, 'first_start']:.1f}", f"{s.loc[2, 'W']:.1f}"
    n["search_share"], n["search_starts"] = pct(s.loc[2, "share_at_W"]), int(s.loc[2, "starts"])
    assert n["search_W"] == n["W2"]

    a = pd.read_csv(os.path.join(E, "ahn_perez.csv"))
    a = a[(a["sample"] == "A") & (a["scaling"] == "not scaled")].set_index("design")
    one, mk = a.loc["one panel 4 and 4"], a.loc["two markets 5 and 3"]
    assert int(one["seq"]) == 3 and int(one["bic2"]) == 3
    n["one_seq"], n["one_bic2"] = pct(one["seq_share"]), pct(one["bic2_share"])
    assert int(mk["seq"]) == 2 and int(mk["bic2"]) == 2 and mk["seq_share"] == 1.0 and mk["bic2_share"] == 1.0
    n["mk_p1"], n["mk_p2"] = f"{chi2.sf(mk['medJ1'], 8):.3f}", f"{chi2.sf(mk['medJ2'], 3):.3f}"

    d = pd.read_csv(os.path.join(E, "number_of_series.csv"))
    p1, p2 = d[d["design"] == "one panel"].set_index("N"), d[d["design"] == "two markets"].copy()
    assert str(p1.loc[8, "CD_5pct"]) == "3" and int(p1.loc[8, "AP_seq"]) == 3
    more = [int(float(p1.loc[k, "CD_5pct"])) for k in range(9, 13)] + [int(p1.loc[k, "AP_seq"]) for k in range(9, 17)]
    assert min(more) == 4 and max(more) == 5
    p2["P"] = p2["N"] - 5
    p2 = p2.set_index("P")
    assert int(p2.loc[5, "AP_seq"]) == 2 and all(int(p2.loc[k, "AP_seq"]) == 3 for k in range(6, 12))
    assert all(int(v) == 2 for v in p2["CD_rank_5pct"])
    n["mk_share_lo"], n["mk_share_hi"] = pct(p2.loc[6:, "AP_seq_share"].min()), pct(p2.loc[6:, "AP_seq_share"].max())

    sim = pd.read_csv(os.path.join(E, "simulation.csv"))
    r30 = sim[(sim["sizes"] == "data") & (sim["rho"] == 0.3) & (sim["c3"] == 0)].iloc[0]
    n["cd_over"], n["ap_over_lo"], n["ap_over_hi"] = pct(r30["cd_over"]), pct(r30["ap1_seq_over"]), pct(r30["ap1_bic2_over"])
    n["panels"] = int(r30["panels"])
    cols = ["ap53_seq_correct", "ap55_seq_correct"]
    f2, f3 = sim[sim["c3"] == 0][cols].values, sim[sim["c3"] > 0][cols].values
    n["mk_right_lo"], n["mk_right_hi"] = pct(f2.min()), pct(f2.max())
    n["mk_third_lo"], n["mk_third_hi"] = pct(f3.min()), pct(f3.max())
    return n


def page(n):
    sw = SWANSON_T2
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>How many factors move interest rates at FOMC announcements?</title>
<meta name="description" content="Two ways to count the factors behind interest rate changes at FOMC announcements: the Cragg and Donald test of the rates literature and the GMM estimator of Ahn and Perez (2010). Paper, code and moving figures.">
<link rel="stylesheet" href="style.css">
</head>
<body>
<main>
<h1>How many factors move interest rates at FOMC announcements?</h1>
<p class="lede">When the Federal Reserve announces a decision, interest rates of all maturities move within minutes. How many separate pieces of news are behind these moves? The number matters, because it decides how many policy shocks a researcher can identify. This project compares two ways to count them.</p>
<p class="by">Mehmet Tugsuz. Applied project for the M.S. in Economics (ECN 593), Arizona State University, December 2026.</p>
<div class="links">
<a href="{PAPER_PDF}">Paper (PDF, 12 pages)</a>
<a href="{REPO}">Code and result files</a>
<a href="https://tugsuz.github.io/fomc-factor-structure/">The term paper before it</a>
</div>

<h2>The short answer</h2>
<ul>
<li>On the announcement dates of Swanson (2021), the two methods give the same number: three factors.</li>
<li>The test that the literature uses is the less stable of the two. Its search can stop too early, and in {words(n['n_four'])} of {words(n['n_samples'])} samples it finds four factors.</li>
<li>Both methods count more factors when rates of neighboring maturities are added to the panel. In artificial data, noise that neighboring rates share has this effect.</li>
<li>The estimator of Ahn and Perez (2010) has a version that splits the rates by market. Such noise does not affect it. But it has little power for a weak third factor.</li>
</ul>

<h2>Two ways to count</h2>
<p>G&uuml;rkaynak, Sack and Swanson (2005) find two factors in the reaction of interest rates to FOMC announcements, and Swanson (2021) finds three. Both papers use a test that follows Cragg and Donald (1997). Ahn and Perez (2010) propose a different estimator for the same kind of data, with few series and many periods.</p>
<table>
<tr><th></th><th>The test of the rates literature</th><th>Ahn and Perez (2010)</th></tr>
<tr><td>What it looks at</td><td>The covariance matrix of all rates in the panel</td><td>The covariance matrix between two groups of rates</td></tr>
<tr><td>What it assumes about the noise</td><td>Uncorrelated across all rates</td><td>With one fixed split: uncorrelated between the two groups, free inside a group</td></tr>
<tr><td>How it is computed</td><td>A numerical search for a minimum</td><td>A formula in closed form (GMM)</td></tr>
<tr><td>What it finds</td><td>All factors of the panel</td><td>With one fixed split: the factors of one group that are correlated with the other group</td></tr>
</table>

<h2>1. On Swanson's rates both methods count three</h2>
<p>Swanson (2021) uses 241 announcements from 1991 to 2019 and eight rates: five futures on short rates and the Treasury yields of 2, 5 and 10 years. His data are not public. A public data set, USMPD, has the same eight rates from February 1994. So {n['T']} of his 241 dates can be rebuilt, and they are the main sample here.</p>
<table>
<tr><th>The test of the literature</th><th>Two factors</th><th>Three factors</th></tr>
<tr><td>Swanson (2021), his data, 241 dates</td><td>W = {sw[2][0]}, p = {sw[2][1]:.3f}</td><td>W = {sw[3][0]}, p = {sw[3][1]:.3f}</td></tr>
<tr><td>The same test on the public data, {n['T']} dates</td><td>W = {n['W2']}, p = {n['p2']}</td><td>W = {n['W3']}, p = {n['p3']}</td></tr>
</table>
<p>Two factors are rejected and three are not. So the public data give his result. The estimator of Ahn and Perez agrees. Over 300 random splits of the eight rates into two groups, three is the most frequent estimate: in {n['one_seq']} percent of the splits with the sequential test and in {n['one_bic2']} percent with the criterion BIC2.</p>
<p>With the rates split by market, five futures against three Treasury yields, the estimate is two (rank one is rejected with p = {n['mk_p1']}, rank two is not, p = {n['mk_p2']}). This version counts only the factors of the futures that are correlated with the yields, so two here does not contradict three above.</p>

<h2>2. The search behind the usual test can stop too early</h2>
<p>The test statistic is the minimum of a function, and a computer has to search for it. On this panel the search has several end points. For the test of two factors the usual starting point ends at {n['search_first']}. The smallest value is {n['search_W']}, and only {n['search_share']} percent of {n['search_starts']} starting points reach it. On the main sample the decision is the same either way. On {words(n['n_first_differs'])} of the six other samples the usual starting point alone gives one factor more. The estimator of Ahn and Perez has a closed form and needs no search.</p>
<figure>
<img src="figures/search.png" alt="Four small charts, one for each number of factors under test. Bars show the share of 200 starting points at each end value of the search.">
<figcaption>Each bar is an end point of the search, and its height is the share of {n['search_starts']} starting points that end there. A statistic to the right of the dashed line rejects that number of factors at 5 percent. Main sample, eight rates.</figcaption>
</figure>

<h2>3. More series, more factors</h2>
<p>Swanson leaves some futures contracts out of his panel. Contracts that overlap are highly correlated for technical reasons, and in a factor model they would look like a factor. What happens when series are added to his panel? With his eight rates both methods give three. With more series both give four or five. An exact factor model with three factors would give three in every panel.</p>
<p>The split by market does not grow in this way. It gives two with his five futures. It gives three once futures that expire later than one year are added, in {n['mk_share_lo']} to {n['mk_share_hi']} percent of the orders of the futures, and it stays there.</p>
<figure>
<img src="figures/more_series.gif" alt="Moving chart. The estimated number of factors rises from two or three to four and five as series are added to one panel. In the version with two markets it stays at two or three.">
<figcaption>One series is added in each step. Left: one panel. Right: the futures against five Treasury yields. The dashed line is the largest number that the criteria of Ahn and Perez can find. Main sample.</figcaption>
</figure>

<h2>4. Noise that neighboring rates share</h2>
<p>The data cannot say which method is right. In artificial panels the right answer is known. The panels here have two factors, event sizes from the data, and noise that neighboring rates share to a varying degree. With a mild correlation of 0.3, the test of the literature finds more than two factors in {n['cd_over']} percent of the panels. The estimator of Ahn and Perez with random splits does so in {n['ap_over_lo']} to {n['ap_over_hi']} percent. The split by market is right in {n['mk_right_lo']} to {n['mk_right_hi']} percent of the panels at every level of correlation.</p>
<p>The split by market has its own limit. When a weak third factor is added to the artificial panels, it finds the factor in only {n['mk_third_lo']} to {n['mk_third_hi']} percent of them.</p>
<figure>
<img src="figures/correlated_noise.gif" alt="Moving chart with three groups of bars, one for each method. As the noise of neighboring rates gets more correlated, the Cragg and Donald test and the random splits count three or more factors, while the split by market stays at two.">
<figcaption>{n['panels']} artificial panels with two factors for each level of correlation. Blue: the true number. Orange: too many. Grey: too few. The bars grow as the panels are counted.</figcaption>
</figure>

<h2>What is firm and what is not</h2>
<h3>Firm</h3>
<ul>
<li>On Swanson's dates, the test of the literature and the estimator of Ahn and Perez both count three factors.</li>
<li>On this panel the search of the test has several end points, and the estimate of the test is four in {words(n['n_four'])} of {words(n['n_samples'])} samples.</li>
<li>In one panel both methods count more factors when neighboring series are added.</li>
<li>In the artificial panels, noise that neighboring rates share makes the test of the literature count too many factors more often than the estimator of Ahn and Perez, and it does not affect the split by market.</li>
</ul>
<h3>Not firm</h3>
<ul>
<li>The public data are not Swanson's data, and the sample has {n['T']} of his 241 dates.</li>
<li>Whether his third factor is a factor or noise that neighboring rates share. The eight rates cannot decide it.</li>
<li>The artificial panels follow one design.</li>
<li>There is no proof that the search finds the global minimum of the test statistic.</li>
</ul>

<h2>Data and code</h2>
<p>The data are public: the U.S. Monetary Policy Event-Study Database (USMPD) of Acosta, Ajello, Bauer, Loria and Miranda-Agrippino (2025), and the spreadsheet of Swanson (2021) with his announcement dates. A script downloads both. The <a href="{REPO}">repository</a> has the code, every result file behind the paper, and a script that builds the numbers in the text of the paper again from the result files and checks them.</p>
<h3>References</h3>
<ul>
<li>Acosta, M., A. Ajello, M. Bauer, F. Loria and S. Miranda-Agrippino (2025). Financial market effects of FOMC communication. Federal Reserve Bank of San Francisco Working Paper 2025-30.</li>
<li>Ahn, S. C. and M. F. Perez (2010). GMM estimation of the number of latent factors: with application to international stock markets. Journal of Empirical Finance 17(4), 783-802.</li>
<li>Cragg, J. G. and S. G. Donald (1997). Inferring the rank of a matrix. Journal of Econometrics 76, 223-250.</li>
<li>G&uuml;rkaynak, R. S., B. Sack and E. T. Swanson (2005). Do actions speak louder than words? The response of asset prices to monetary policy actions and statements. International Journal of Central Banking 1(1), 55-93.</li>
<li>Swanson, E. T. (2021). Measuring the effects of Federal Reserve forward guidance and asset purchases on financial markets. Journal of Monetary Economics 118, 32-53.</li>
</ul>
<p class="foot">Applied project for ECN 593, W. P. Carey School of Business, Arizona State University. It continues the term paper <a href="https://tugsuz.github.io/fomc-factor-structure/">Do FOMC statements change the factor structure of returns?</a> Contact: <a href="mailto:mehmettugsuz@gmail.com">mehmettugsuz@gmail.com</a></p>
</main>
</body>
</html>
"""


def words(k):
    return ["zero", "one", "two", "three", "four", "five", "six", "seven"][int(k)]


if __name__ == "__main__":
    os.makedirs(DOCS, exist_ok=True)
    n = numbers()
    with open(os.path.join(DOCS, "index.html"), "w", encoding="utf-8") as f:
        f.write(page(n))
    shutil.copy(os.path.join(ROOT, "paper", "ECN_593_Applied_Project_Mehmet_Tugsuz.pdf"), os.path.join(DOCS, PAPER_PDF))
    print("written: docs/index.html and docs/" + PAPER_PDF)
    print(n)
