# 分析细节 / Methods

A–E correspond to Figure 1A–E of [Kim et al.](https://doi.org/10.1186/s12915-024-01856-7). A and B share strain identifiers. C uses Efficiency, removes the second Methanol 2% entry and drops a constant histidine column after imputation.

1. Retain strains with less than 10% missing values. Impute by nearest conditions, remove constant columns and standardize each condition. The five processed matrices contain 108588 entries, including 1447 imputed values.
2. Reconstruct using the first 2, 3, 5 or 10 singular components, or use the full standardized matrix. Cluster conditions by average linkage on one minus Spearman correlation. For consensus use Pearson distance, 1000 valid draws of 80% of strains and conditions without replacement, seed 1234. PAC counts the fraction of condition pairs with consensus in (0.1, 0.9]. Resampling occurs after preprocessing and SVD.
3. In thresholds.csv, target 2 is the baseline and 100 is the full matrix. For 80, 90 and 95 choose the smallest rank attaining each percentage of summed squared singular values. These are sensitivity checks. No additional PAC runs are made for the thresholds. In curves.csv the first column is rank and remaining columns are fractions from 0 to 1.
4. match counts identical memberships after aligning the two cluster labels. median and negative_pct use the original rank-two pairs throughout. In summary.csv negative_fraction is a fraction, negative_pct in thresholds.csv is a percentage. The own_ columns use the partition refitted at each rank.
5. In A and B compare domesticated and unassigned strains to wild strains by repeatedly drawing the wild sample size from each larger group (200 draws). The 5th and 95th percentiles describe subsampling variability.

复现范围为主要分组判断与统计趋势。核对程序比较的是本项目存档，不能据此断言每个PAC值与原文完全一致。图3使用英文坐标以减少中文字体依赖。
