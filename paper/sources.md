# Sources of the numbers in the ECN 593 paper

Written by `code/ecn593_paper_tables_v3.py`. All files are in `results/ecn593_2026-12-06/`.
The tables of the paper are written by the same script from these csv files:
Table 2 `cd_test.csv`; Table 3 `cd_search.csv` and `cd_test.csv`; Table 4 `ahn_perez.csv`; Table 5 `ahn_perez_splits.csv` and
`splits_simulation.csv`; Table 6 `simulation.csv`; Table 7 (appendix) `number_of_series.csv`. Figure 1: `fig_number_of_series.png` in
`results/ecn593_2026-12-08/` (`code/ecn593_figure_v3.py`). Table 1 has no numbers from the data.

Each line below is a part of the text that the script built again from the files and found in the paper.

| Part of the text | Source | Found |
|---|---|---|
| Of Swanson's 241 dates, 213 are in USMPD, 9 of them unscheduled. The 28 dates of 1991 to 1993 are missing. | `panel.txt` | yes |
| main sample has $T = 213$ | `panel.txt` | yes |
| the $R^2$ is 0.947 for the federal funds rate factor, 0.941 for the forward guidance factor and 0.834 for the LSAP factor | `panel_checks.csv` | yes |
| scheduled meetings only ($T = 204$); its dates before 2009 ($T = 129$) and from 2009 on ($T = 84$) | `cd_test.csv` | yes |
| the date that Swanson leaves out ($T = 278$); and the scheduled ones among them ($T = 261$) | `cd_test.csv` | yes |
| which is 0.077 for $T = 213$ | `formula 0.05 sqrt(500/T)` | yes |
| these are 28, 20, 13, 7 and 2 for $m_0 = 0, \dots, 4$ | `formula (4)` | yes |
| 36 at $N = 8$ and 78 at $N = 12$ | `N(N+1)/2` | yes |
| rejects two factors ($W = 30.4$, $p = 0.004$) and does not reject three ($W = 12.5$, $p = 0.084$) | `cd_test.csv, main sample` | yes |
| Swanson reports 28.5 ($p = 0.008$) and 11.7 ($p = 0.111$) | `Swanson (2021), Table 2` | yes |
| two factors are rejected as well ($W = 29.0$, $p = 0.006$) | `cd_test.csv, Feb 1994 to Dec 2008` | yes |
| left out ($p = 0.040$ for three factors), when all statements to 2026 are used ($p = 0.032$), and for the scheduled statements to 2026 ($p = 0.008$) | `cd_test.csv` | yes |
| in three of seven samples | `cd_test.csv: estimate at 5 percent by sample` | yes |
| On three other samples it is not | `cd_test.csv: estimate with the first starting point only` | yes |
| have only 129 and 84 events for the 36 variances and covariances of eight series | `cd_test.csv: T of the two halves` | yes |
| the first starting point ends at 36.0. The smallest value that I find is 30.4. Of 200 starting points, 14 percent reach it and 60 percent end at 36.0 | `cd_search.csv; cd_search.txt` | yes |
| the usual starting point stops at 36.0, while the smallest value is 30.4, and only 14 percent | `cd_search.csv` | yes |
| between one and three fitted noise variances are zero. At the minimum for three factors none is zero | `cd_test.csv, main sample: zero_variances` | yes |
| three factors in 58 percent of the splits, two in 21 percent and more than three in 18 percent. BIC2 gives three in 68 percent and two in 21 percent. Two factors are rejected at 5 percent in 71 percent of the splits, three factors in 9 percent | `ahn_perez.txt, main sample, not scaled, part (a)` | yes |
| shares between 0.32 and 0.61 for the sequential test and between 0.38 and 0.81 for BIC2 | `ahn_perez.csv, one panel, seven samples` | yes |
| The shares here, 68 and 21 percent | `ahn_perez.txt` | yes |
| They give zero and one factor (72 and 71 percent of the splits) | `ahn_perez.csv, main sample, one panel` | yes |
| are 0.925, 0.309 and 0.159 | `ahn_perez.csv, main sample, five futures and three yields` | yes |
| rejects $r = 1$ ($p = 0.006$) and does not reject $r = 2$ ($J = 2.9$ with 3 degrees of freedom, $p = 0.409$) | `ahn_perez.csv: median J` | yes |
| give $r = 2$ in all 300 orders of the futures | `ahn_perez.csv` | yes |
| agrees ($p = 0.350$ for rank two) | `ahn_perez.csv: P_CD2` | yes |
| the answer is again two (91 percent of the orders for the sequential test, all orders for BIC2) | `ahn_perez.csv, five futures and five yields` | yes |
| In the six other samples the sequential test gives $r = 2$ in five and $r = 3$ in one | `ahn_perez.csv, five futures and three yields` | yes |
| When the yields are in both groups, they are rejected in 86 percent of the tests | `ahn_perez_splits.csv, main sample` | yes |
| give the same pattern, 0.12 against 0.74 on average | `splits_simulation.csv, three factors` | yes |
| correlated noise inside both markets give 0.20 against 0.70 | `splits_simulation.csv` | yes |
| The test of the literature gives four with 9, 10 and 12 series and five with 11 | `number_of_series.csv` | yes |
| gives four with 9 to 12 series and five with 13 to 15 | `number_of_series.csv` | yes |
| Its shares fall to between 0.29 and 0.48 | `number_of_series.csv, 9 to 16 series` | yes |
| BIC2 rises to four with 10 and 11 series and then drops to one and zero | `number_of_series.csv` | yes |
| Its weighting matrix then has 91 rows or more, and there are 212 events | `N(N+1)/2 at 13 series; number_of_series.csv` | yes |
| the sequential test gives three, in 51 to 86 percent of the orders | `number_of_series.csv, two markets` | yes |
| rises from 0.195 to 0.434 with these two futures | `number_of_series.txt: third canonical correlation` | yes |
| with $p$-values between 0.08 and 0.21 for rank two | `number_of_series.csv: CD_rank_P` | yes |
| which hold 65.9, 18.4 and 6.4 percent of the variance | `simulation.txt, header` | yes |
| standard error of at most 0.035 | `sqrt(0.25/200)` | yes |
| both methods find two factors when there are two (0.94 and 0.99) | `simulation.csv, row (data, 0, 0)` | yes |
| rejects the true two factors in 1 of the 200 panels, where the level of 5 percent calls for 10 | `simulation_panels.csv, row (data, 0, 0)` | yes |
| With equal events it rejects them in 24 of 200 | `simulation_panels.csv, row (equal, 0, 0)` | yes |
| Ahn and Perez count too many factors in at most 5 of 200 panels | `simulation_panels.csv, rows (data, 0, 0) and (equal, 0, 0)` | yes |
| BIC1 finds two in none of the 200 panels and BIC3 in 11. When all events are alike, both find two in all 200 panels | `simulation_panels.csv, rows (data, 0, 0) and (equal, 0, 0)` | yes |
| is found in 0.58 of the panels by the test of the literature and in 0.82 by Ahn and Perez. At half that size the order turns: 0.22 against 0.08 | `simulation.csv, rows (data, 0, 1) and (data, 0, 0.5)` | yes |
| At a quarter no method finds it in more than 11 percent of the panels | `simulation.csv, row (data, 0, 0.25)` | yes |
| is right in 0.56 of the panels and finds more than two factors in 0.42. Ahn and Perez with random splits find more than two in 0.10 (sequential test) and 0.15 (BIC2) | `simulation.csv, row (data, 0.3, 0)` | yes |
| finds too many factors in 42 percent of the panels, and the estimator of Ahn and Perez in 10 to 15 percent | `simulation.csv, row (data, 0.3, 0)` | yes |
| it finds too many factors in 42 percent of the panels, against 10 to 15 percent for Ahn and Perez | `simulation.csv, row (data, 0.3, 0)` | yes |
| The split by market is right in 0.89 to 0.95 of the panels at every $\rho$ | `simulation.csv, rows with two factors` | yes |
| The split by market stays right in 89 to 95 percent of the panels | `simulation.csv, rows with two factors` | yes |
| gives three in only 0.04 to 0.17 of the panels | `simulation.csv, rows with three factors` | yes |
| in only 4 to 17 percent of the artificial panels | `simulation.csv, rows with three factors` | yes |
| a noise variance is zero in 10 percent of the panels at the true two factors and in 59 percent at the true three | `simulation.csv: zero_m0_2, zero_m0_3` | yes |
| rejects two factors in 0.73 of the panels with the first starting point alone and in 0.59 with the wider search | `simulation.csv, row (data, 0, 1)` | yes |
| my sample has 213 of his 241 dates | `panel.txt` | yes |

Statements about methods are marked in the .tex file with comment lines (`% AP10`, `% CD97`, `% GSS05`, `% SW21`, `% ADP18`),
and readings that are mine with `% MINE`.
