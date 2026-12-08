# How many factors move interest rates at FOMC announcements?

When the Federal Reserve announces a decision, interest rates of all maturities move within minutes. How many separate pieces of news are behind these moves? The number matters, because it decides how many policy shocks a researcher can identify. Gürkaynak, Sack and Swanson (2005) find two factors and Swanson (2021) finds three. Both papers use a test that follows Cragg and Donald (1997). This project applies the GMM estimator of Ahn and Perez (2010) to the same rates and compares the two methods.

**Project page with moving figures: <https://tugsuz.github.io/fomc-rate-factors/>**

**Paper:** [`paper/ECN_593_Applied_Project_Mehmet_Tugsuz.pdf`](paper/ECN_593_Applied_Project_Mehmet_Tugsuz.pdf) (12 pages). Applied project for the M.S. in Economics (ECN 593), Arizona State University, December 2026. It continues the term paper in [fomc-factor-structure](https://github.com/tugsuz/fomc-factor-structure).

![The estimated number of factors rises when series are added to one panel, and stays at two or three when the rates are split by market](docs/figures/more_series.gif)

## Results

1. **Same number on Swanson's dates.** On his eight rates and announcement dates, rebuilt from public data, the test of the literature and the estimator of Ahn and Perez both count three factors.
2. **The test of the literature is the less stable one.** Its statistic is the minimum of a function, and the search for it has several end points. For the test of two factors the usual starting point ends at 36.0, the smallest value is 30.4, and only 14 percent of 200 starting points reach it. The estimate of the test is four, not three, in three of seven samples.
3. **More series, more factors.** Both methods count four or five factors when rates of neighboring maturities are added to the panel. In artificial panels, noise that neighboring rates share has this effect. With a mild correlation of the noise, the test of the literature finds too many factors in 42 percent of the panels, against 10 to 15 percent for Ahn and Perez.
4. **A split by market helps with such noise, not with weak factors.** A version of the estimator of Ahn and Perez puts the futures in one group and the Treasury yields in the other. It is right in 89 to 95 percent of the artificial panels at every level of correlation. On the data it finds two factors in the futures that are correlated with the yields, and three when futures with a longer horizon are added. But it finds a weak third factor in only 4 to 17 percent of the artificial panels.

## The two methods

| | The test of the rates literature | Ahn and Perez (2010) |
|---|---|---|
| What it looks at | The covariance matrix of all rates in the panel | The covariance matrix between two groups of rates |
| What it assumes about the noise | Uncorrelated across all rates | With one fixed split: uncorrelated between the two groups, free inside a group |
| How it is computed | A numerical search for a minimum | A formula in closed form (GMM) |
| What it finds | All factors of the panel | With one fixed split: the factors of one group that are correlated with the other group |

## Data

The data are public and are not part of this repository. A script downloads them.

| Source | What it holds |
|---|---|
| U.S. Monetary Policy Event-Study Database (USMPD) of Acosta, Ajello, Bauer, Loria and Miranda-Agrippino (2025), Federal Reserve Bank of San Francisco | Changes of futures rates and Treasury yields in 30-minute windows around every FOMC statement since February 1994 |
| Spreadsheet of Swanson (2021), from his website | His 241 announcement dates, July 1991 to June 2019, and his three estimated factors |

Swanson's own rate data are not public. Of his 241 dates, 213 are in USMPD. They are the main sample. Six other samples are parts of it or go on to September 2026. USMPD is updated by its authors. The results here use the file that ends with the statement of 16 September 2026.

## What is firm and what is not

Firm:

- On Swanson's dates both methods count three factors.
- On this panel the search of the test has several end points, and the estimate of the test is four in three of seven samples.
- In one panel both methods count more factors when neighboring series are added.
- In the artificial panels, noise that neighboring rates share makes the test of the literature count too many factors more often than the estimator of Ahn and Perez, and it does not affect the split by market.

Not firm:

- The public data are not Swanson's data, and the sample has 213 of his 241 dates.
- Whether his third factor is a factor or noise that neighboring rates share. The eight rates cannot decide it.
- The artificial panels follow one design.
- There is no proof that the search finds the global minimum of the test statistic.

## How to run

```
pip install -r requirements.txt
bash code/download_public_data.sh         # USMPD and the spreadsheet of Swanson (2021)
cd code
python3 ecn593_checks.py panel            # Swanson's panel from the public data
python3 ecn593_checks.py cd               # the test of the literature, seven samples
python3 ecn593_checks.py search           # 200 starting points of the search
python3 ecn593_checks.py ap               # Ahn and Perez on the same data
python3 ecn593_checks.py series           # both methods when series are added
python3 ecn593_checks.py sim              # artificial panels, about 20 minutes on two cores
python3 ecn593_checks.py splits           # all 70 splits on artificial panels
python3 ecn593_paper_tables_v3.py         # the tables of the paper and the check of its numbers
python3 make_moving_figures.py            # the figures of the project page
python3 make_project_page.py              # docs/index.html
```

Each step of `ecn593_checks.py` writes one text file and one csv file into `results/ecn593_2026-12-06/`. The result files behind the paper are in the repository, so the last three commands run without the data.

## Files

| Path | What it is |
|---|---|
| `code/ecn593_checks.py` | Both methods, the seven samples, the panels with more series and the artificial panels |
| `code/ecn593_paper_tables_v3.py` | Writes the tables of the paper from the result files. It also builds 58 parts of the text again from the files and checks that the paper has them. Its last line should read `tables written: 6; parts of the text checked: 58; not found: 0` |
| `code/ecn593_figure_v3.py` | Figure 1 of the paper |
| `code/make_moving_figures.py`, `code/make_project_page.py` | The figures and the page in `docs/` |
| `code/download_public_data.sh` | Downloads the two data files into `data_public/` |
| `results/ecn593_2026-12-06/` | The result files behind the paper |
| `paper/` | The paper, its source, and `sources.md`, the list of checked parts of the text with their result files |
| `docs/` | The project page |

Two notes on the result files. The code also computes a version in which each event is scaled. The paper does not use it, but the files hold it. And the step `panel` writes `panel_swanson_dates.csv`, which is not in the repository because it holds rows of the two data sets.

## References

- Acosta, M., A. Ajello, M. Bauer, F. Loria and S. Miranda-Agrippino (2025). Financial market effects of FOMC communication. Federal Reserve Bank of San Francisco Working Paper 2025-30.
- Ahn, S. C. and M. F. Perez (2010). GMM estimation of the number of latent factors: with application to international stock markets. Journal of Empirical Finance 17(4), 783-802.
- Cragg, J. G. and S. G. Donald (1997). Inferring the rank of a matrix. Journal of Econometrics 76, 223-250.
- Gürkaynak, R. S., B. Sack and E. T. Swanson (2005). Do actions speak louder than words? The response of asset prices to monetary policy actions and statements. International Journal of Central Banking 1(1), 55-93.
- Swanson, E. T. (2021). Measuring the effects of Federal Reserve forward guidance and asset purchases on financial markets. Journal of Monetary Economics 118, 32-53.

## License

MIT. See [LICENSE](LICENSE).
