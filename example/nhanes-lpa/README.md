# NHANES LPA：可复现分析示例

这是由独立子 agent 读取 `advanced-stats/latent-profile-analysis/` 后完成的可复现 NHANES 2017–2018 LPA 示例。BMI、腰围和平均收缩压用于定义剖面；HbA1c、总胆固醇和 HDL-C 保留为未参与建模的外部验证指标。

## 运行

从仓库根目录执行：

```bash
Rscript example/nhanes-lpa/analysis/agent_lpa_analysis.R
```

所需 R 包：`haven`、`mclust` 和 `ggplot2`。

## 目录结构

- `data/raw/`：CDC/NCHS NHANES 2017–2018 公开 XPT 文件。
- `data/derived/analysis_data.csv`：按 `SEQN` 合并、限制 MEC 成人并完成病例筛选后的分析数据。
- `analysis/agent_lpa_analysis.R`：子 agent 实际运行的独立 R 脚本。
- `analysis/nhanes_lpa_report.Rmd`：本次交付的 R Markdown 过程报告源文件。
- `results/analysis_report.md`：从读取 skill、样本筛选到模型解释的过程与结果记录。
- `results/nhanes_lpa_report.html`：已渲染的 HTML 报告。
- `results/model_selection.csv`：`G=1–6`、`EEI/VVI/EEE/VVV` 候选模型的 BIC、SABIC、ICL 和分类质量。
- `results/class_sizes.csv`、`profile_means_original_scale.csv`、`average_posterior.csv`、`posterior_classification.csv`：类别规模、剖面均值、平均后验概率和个体分类结果。
- `results/external_validation.csv`、`weighted_profile_sizes.csv`：外部实验室指标验证和 NHANES 权重敏感性描述。
- `results/bootstrap_stability.csv`、`bootstrap_summary.csv`：Bootstrap 类别规模和剖面稳定性结果。
- `figures/nhanes_lpa_profile.png`：标准化剖面图。
- `figures/nhanes_lpa_model_selection.png`：候选模型 BIC 比较图。
- `figures/nhanes_lpa_class_sizes.png`：最终类别规模图。
- `figures/nhanes_lpa_posterior_heatmap.png`：平均后验概率矩阵。
- `figures/nhanes_lpa_external_validation.png`：未参与建模的实验室指标外部验证图。
- `figures/nhanes_lpa_weight_sensitivity.png`：未加权与权重敏感性类别比例比较。
- `figures/nhanes_lpa_bootstrap_stability.png`：Bootstrap 类别规模稳定性图。

## 子 agent 结果摘要

- MEC 成人：5,265 人；三个指标完整病例：4,754 人。
- 缺失率：BMI 1.71%、腰围 6.23%、平均收缩压 5.05%。
- 候选模型最终选择 `G=2, VVV`；两类规模分别为 1,252 人（26.3%）和 3,502 人（73.7%），平均最大后验概率为 0.878。
- 12.5% 的完整病例最大后验概率低于 0.70，均被保留；具体模型比较见 `results/model_selection.csv`。
- 外部验证指标不参与剖面定义；权重结果仅作为硬分类后的敏感性描述，Bootstrap 结果用于检查类别比例和剖面形状稳定性。

该分析使用普通 `mclust`，没有使用 NHANES 的权重、PSU 和分层变量进行复杂抽样推断；因此只能作为样本内探索性 LPA，不能直接解释为美国总体估计、临床亚型或因果结论。

## 主要图表

![候选模型 BIC 比较](figures/nhanes_lpa_model_selection.png)

![标准化潜在剖面](figures/nhanes_lpa_profile.png)

![类别规模](figures/nhanes_lpa_class_sizes.png)

![平均后验概率](figures/nhanes_lpa_posterior_heatmap.png)

![外部实验室指标验证](figures/nhanes_lpa_external_validation.png)

![Bootstrap 稳定性](figures/nhanes_lpa_bootstrap_stability.png)

数据来源：[NHANES 2017–2018 官方数据入口](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2017)。

## 渲染报告

从仓库根目录执行：

```r
rmarkdown::render(
  "example/nhanes-lpa/analysis/nhanes_lpa_report.Rmd",
  output_dir = "example/nhanes-lpa/results",
  knit_root_dir = getwd()
)
```
