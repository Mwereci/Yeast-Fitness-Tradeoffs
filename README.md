# 酿酒酵母的生长权衡与降维

[English](README_EN.md) · [原论文](https://doi.org/10.1186/s12915-024-01856-7) · [成分数实验结果](expected/thresholds.csv)

多保留一些成分，原来分在一起的培养条件还会分在一起吗？两组之间的负相关还会一样强吗？

本项目用 Python 复现 Kim 等（2024）图1A–E的主要聚类结果。随后改变SVD保留的成分数，比较环境分组和同一批环境对之间的Spearman相关性。另对A和B做菌株谱系分层及等样本量抽样。

在C中，从2个成分增加到16个成分后，196个条件中有189个仍在原组。按原分组计算的组间相关系数中位数从−0.779变为−0.075。若只看分组，很容易忽略这一变化。

![五个数据集的累计解释变异比例](figures/fig3_variance.png)

|数据集|达到80%|达到90%|达到95%|90%时与原分组一致的条件数|
|---|---:|---:|---:|---:|
|A|8|16|23|43/43|
|B|12|18|23|27/35|
|C|11|16|21|189/196|
|D|6|9|10|13/13|
|E|22|30|36|39/46|

## 复现方法

1. 从[论文补充材料](https://link.springer.com/article/10.1186/s12915-024-01856-7#SecSupplementaryMaterial)下载 Additional file 3，将原始文件重命名为 `additional file 3.Rdata`，放到 run_all.py 同级目录。不要解压。脚本用 SHA-256 核对输入。
2. 在项目目录使用 Python 3.12 新建虚拟环境，激活后执行以下命令。Windows PowerShell 可用 `.venv\Scripts\python.exe` 替代激活后的 python。

~~~shell
python -m venv .venv
# Windows PowerShell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run_all.py
~~~

macOS/Linux 将以上解释器路径换成 `.venv/bin/python`。已测试 Windows 和 Python 3.12.14。完整流程使用4个工作进程，重跑会覆盖本地 all_inputs 和 all_results 中的同名输出。

3. 看到 `All reference checks passed.` 即表示六张结果表与存档相符且四张图片可读取。比较程序不会修改 expected。不同数值库在并列秩或距离相同时可能产生不同分组，出现差异时请保留报错和 all_results/session.txt。

## 代码与论文对应关系

|步骤|代码|输出|
|---|---|---|
|提取及预处理|extract_all.py、extract_pheno.py、analyze_yeast.py、analyze_all.py|all_inputs、audit.csv|
|表3至表5、图1和图2|analyze_all.py、draw_all.py|summary.csv、pac.csv、assignments.csv|
|表6和图3|threshold.py、plot.py|thresholds.csv、curves.csv|
|表7和图4|analyze_all.py、balanced_lineage.py、draw_all.py|balanced_summary.csv、balanced_draws.csv|

[分析细节与字段解释](METHODS.md) · [图1](figures/fig1_heatmaps.png) · [图2](figures/fig2_sensitivity.png) · [图4](figures/fig4_lineage.png)

## 来源与许可

Kim et al. (2024). *The fitness trade-off between growth and stress resistance determines the phenotypic landscape*. BMC Biology. [DOI](https://doi.org/10.1186/s12915-024-01856-7)。数据来自该文补充材料3，分析流程参考作者公开的R代码。本项目独立使用Python计算，未执行原R脚本。MIT许可适用于本项目原创代码。第三方数据和原作者代码由各自的许可条款约束，未随仓库分发。
