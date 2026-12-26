# Yeast fitness trade-offs across five datasets

[中文](README.md) · [Methods](METHODS.md) · [Results](expected/thresholds.csv)

This independent Python implementation reproduces the main cluster-count comparisons in Figure 1A–E of [Kim et al. (2024), BMC Biology](https://doi.org/10.1186/s12915-024-01856-7). It also tests how SVD rank changes condition assignments and correlations on fixed pairs, and compares strain lineages with equal-size subsampling.

In dataset C, 189 of 196 conditions retained their assignments when rank increased from 2 to 16. Yet the median correlation across the original clusters changed from −0.779 to −0.075.

![Cumulative variance explained](figures/fig3_variance.png)

## Run

Download Additional file 3 from the paper and save the unmodified bytes as `additional file 3.Rdata` next to run_all.py. The runner checks its SHA-256. Use Python 3.12 in a clean virtual environment.

~~~sh
python -m pip install -r requirements.txt
python run_all.py
~~~

Tested on Windows with Python 3.12.14. The runner uses four workers and overwrites generated files in all_inputs/ and all_results/. It checks six output tables against expected/ and verifies that all four PNG files can be read. Look for `All reference checks passed.` Differences in numerical libraries may affect ties. Report the failing comparison and session.txt if results differ.

The MIT license covers original project code. The source data and authors' R scripts remain subject to their own terms and are not bundled. The original R workflow was consulted but not executed.
