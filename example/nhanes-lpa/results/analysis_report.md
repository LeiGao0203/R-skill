# NHANES 2017–2018 minimal exploratory LPA

Run time: 2026-07-24 21:46:47
Analysis N: 4754; random seed: 20260716.

## Skill and analysis specification

This run followed `advanced-stats/latent-profile-analysis/SKILL.md`, `references/model-selection.md`, and `references/datasets.md`. The three pre-specified continuous indicators were BMI (BMXBMI), waist circumference (BMXWAIST), and the mean of available BPXSY1–BPXSY4 systolic readings (SBP_MEAN).

The local raw directory contained: BMX_J.XPT, BPX_J.XPT, DEMO_J.XPT, GHB_J.XPT, HDL_J.XPT, TCHOL_J.XPT. Only DEMO_J.XPT, BMX_J.XPT, and BPX_J.XPT were needed for these three indicators; the other local files were not used.

## Sample selection and missingness

Files were merged by SEQN. Participants were restricted to MEC-examined adults (RIDSTATR == 2 and RIDAGEYR >= 20). Ordinary `mclust` requires observed indicators, so complete cases on all three indicators were analyzed; no imputation was performed.

| stage | n | rule |
| --- | --- | --- |
| DEMO rows | 9254 | DEMO_J.XPT |
| Inner merge of DEMO/BMX/BPX | 8704 | Merge by SEQN |
| MEC examined | 8704 | RIDSTATR == 2 |
| Adults age >=20 | 5265 | RIDAGEYR >= 20 |
| Complete cases | 4754 | BMI, waist, and mean SBP all observed |

| indicator | label | unit | adult_n | missing_n | missing_pct |
| --- | --- | --- | --- | --- | --- |
| BMXBMI | Body mass index | kg/m^2 | 5265.00 | 90.00 | 1.71 |
| BMXWAIST | Waist circumference | cm | 5265.00 | 328.00 | 6.23 |
| SBP_MEAN | Mean systolic blood pressure | mmHg | 5265.00 | 266.00 | 5.05 |

## Standardization and model selection

The three LPA indicators were standardized using the complete-case mean and SD. The derived file also keeps HbA1c, total cholesterol, HDL cholesterol, MEC weight (WTMEC2YR), PSU (SDMVPSU), and strata (SDMVSTRA). Candidate models were G=1–6 with `EEI`, `VVI`, `EEE`, and `VVV` covariance structures. `mclust` BIC/AIC/SABIC/ICL were calculated with the larger BIC/ICL values indicating better relative fit.

For a non-singleton candidate to be considered eligible, the minimum class proportion had to be at least 5%, mean maximum posterior probability at least 0.80, and the proportion with maximum posterior below 0.70 no more than 20%. The selected model was the eligible candidate with the largest BIC; ICL and classification diagnostics are retained for joint interpretation.

Selected model: G=2 VVV.

| G | model | status | BIC | SABIC | ICL | min_class_n | min_class_prop | avg_max_posterior | uncertain_lt_0_70 | relative_entropy | quality_ok | selected |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 5.000 | VVV | ok | -30216.416 | -30060.712 | -37882.465 | 343.000 | 0.072 | 0.662 | 0.588 | 0.499 | FALSE | FALSE |
| 6.000 | VVV | ok | -30221.796 | -30034.315 | -38481.604 | 233.000 | 0.049 | 0.649 | 0.611 | 0.515 | FALSE | FALSE |
| 4.000 | VVV | ok | -30238.477 | -30114.549 | -37251.032 | 368.000 | 0.077 | 0.696 | 0.499 | 0.468 | FALSE | FALSE |
| 3.000 | VVV | ok | -30339.629 | -30247.478 | -35481.337 | 707.000 | 0.149 | 0.778 | 0.342 | 0.508 | FALSE | FALSE |
| 6.000 | EEE | ok | -30629.515 | -30537.364 | -38968.247 | 122.000 | 0.026 | 0.563 | 0.784 | 0.511 | FALSE | FALSE |
| 2.000 | VVV | ok | -30664.684 | -30604.309 | -33510.651 | 1252.000 | 0.263 | 0.878 | 0.125 | 0.568 | TRUE | TRUE |
| 4.000 | EEE | ok | -30696.923 | -30630.193 | -34119.352 | 262.000 | 0.055 | 0.856 | 0.180 | 0.740 | TRUE | FALSE |
| 5.000 | EEE | ok | -30729.919 | -30650.478 | -38718.146 | 276.000 | 0.058 | 0.574 | 0.849 | 0.478 | FALSE | FALSE |
| 3.000 | EEE | ok | -30752.848 | -30698.828 | -32082.673 | 265.000 | 0.056 | 0.945 | 0.065 | 0.873 | TRUE | FALSE |
| 2.000 | EEE | ok | -31649.269 | -31607.960 | -32674.973 | 482.000 | 0.101 | 0.956 | 0.050 | 0.844 | TRUE | FALSE |
| 6.000 | VVI | ok | -31762.751 | -31632.468 | -35402.224 | 423.000 | 0.089 | 0.846 | 0.198 | 0.786 | TRUE | FALSE |
| 5.000 | VVI | ok | -31990.298 | -31882.258 | -34736.517 | 536.000 | 0.113 | 0.881 | 0.143 | 0.821 | TRUE | FALSE |
| 1.000 | EEE | ok | -32264.236 | -32235.637 | -32264.236 | 4754.000 | 1.000 | 1.000 | 0.000 | 1.000 | FALSE | FALSE |
| 1.000 | VVV | ok | -32264.236 | -32235.637 | -32264.236 | 4754.000 | 1.000 | 1.000 | 0.000 | 1.000 | FALSE | FALSE |
| 6.000 | EEI | ok | -32458.498 | -32375.880 | -35183.771 | 116.000 | 0.024 | 0.883 | 0.148 | 0.840 | FALSE | FALSE |
| 4.000 | VVI | ok | -32626.068 | -32540.271 | -34846.442 | 689.000 | 0.145 | 0.904 | 0.114 | 0.832 | TRUE | FALSE |
| 5.000 | EEI | ok | -33370.622 | -33300.714 | -36019.100 | 213.000 | 0.045 | 0.886 | 0.141 | 0.827 | FALSE | FALSE |
| 3.000 | VVI | ok | -34186.726 | -34123.173 | -36209.159 | 1111.000 | 0.234 | 0.912 | 0.104 | 0.806 | TRUE | FALSE |
| 4.000 | EEI | ok | -34603.227 | -34546.030 | -37010.825 | 286.000 | 0.060 | 0.897 | 0.134 | 0.817 | TRUE | FALSE |
| 3.000 | EEI | ok | -34966.308 | -34921.821 | -36841.122 | 501.000 | 0.105 | 0.916 | 0.099 | 0.821 | TRUE | FALSE |
| 2.000 | VVI | ok | -36619.894 | -36578.585 | -38232.930 | 1865.000 | 0.392 | 0.929 | 0.085 | 0.755 | TRUE | FALSE |
| 2.000 | EEI | ok | -37104.818 | -37073.042 | -38377.699 | 1261.000 | 0.265 | 0.943 | 0.070 | 0.807 | TRUE | FALSE |
| 1.000 | EEI | ok | -40521.603 | -40502.537 | -40521.603 | 4754.000 | 1.000 | 1.000 | 0.000 | 1.000 | FALSE | FALSE |
| 1.000 | VVI | ok | -40521.603 | -40502.537 | -40521.603 | 4754.000 | 1.000 | 1.000 | 0.000 | 1.000 | FALSE | FALSE |

## Classification quality and key results

| profile | label | n | proportion | average_assigned_posterior | n_below_0_70 |
| --- | --- | --- | --- | --- | --- |
| 1.000 | Higher cardiometabolic burden | 1252.000 | 0.263 | 0.863 | 240.000 |
| 2.000 | Lower cardiometabolic burden | 3502.000 | 0.737 | 0.884 | 356.000 |

| assigned_class | n_assigned | posterior_class | mean_probability |
| --- | --- | --- | --- |
| 1.000 | 1252.000 | 1.000 | 0.863 |
| 1.000 | 1252.000 | 2.000 | 0.137 |
| 2.000 | 3502.000 | 1.000 | 0.116 |
| 2.000 | 3502.000 | 2.000 | 0.884 |

Overall mean maximum posterior probability was 0.878; 596 of 4754 participants (12.5%) had maximum posterior probability below 0.70 and were retained.

Original-scale hard-class profile means:

| profile | label | indicator_label | unit | mean | n_hard_class |
| --- | --- | --- | --- | --- | --- |
| 1.000 | Higher cardiometabolic burden | Body mass index | kg/m^2 | 35.364 | 1252.000 |
| 1.000 | Higher cardiometabolic burden | Waist circumference | cm | 111.140 | 1252.000 |
| 1.000 | Higher cardiometabolic burden | Mean systolic blood pressure | mmHg | 145.634 | 1252.000 |
| 2.000 | Lower cardiometabolic burden | Body mass index | kg/m^2 | 27.693 | 3502.000 |
| 2.000 | Lower cardiometabolic burden | Waist circumference | cm | 97.036 | 3502.000 |
| 2.000 | Lower cardiometabolic burden | Mean systolic blood pressure | mmHg | 119.989 | 3502.000 |

The accompanying figure plots standardized profile means. For orientation, Profile 1 has: Body mass index=35.36; Waist circumference=111.14; Mean systolic blood pressure=145.63.

## External validation and survey-weight sensitivity

HbA1c, total cholesterol, and HDL cholesterol were not used to define the LPA profiles. Their hard-class summaries provide exploratory external validation; weighted means and weighted class proportions are descriptive sensitivity summaries only, because ordinary `mclust` did not incorporate the NHANES complex survey design.

| profile | label | indicator_label | unit | n_observed | mean | lower_95 | upper_95 | weighted_mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1.000 | Higher cardiometabolic burden | HbA1c | % | 1202.000 | 6.087 | 6.019 | 6.156 | 5.975 |
| 1.000 | Higher cardiometabolic burden | Total cholesterol | mg/dL | 1182.000 | 192.019 | 189.582 | 194.457 | 193.563 |
| 1.000 | Higher cardiometabolic burden | HDL cholesterol | mg/dL | 1182.000 | 53.008 | 52.122 | 53.895 | 52.000 |
| 2.000 | Lower cardiometabolic burden | HbA1c | % | 3380.000 | 5.783 | 5.748 | 5.819 | 5.597 |
| 2.000 | Lower cardiometabolic burden | Total cholesterol | mg/dL | 3328.000 | 187.288 | 185.895 | 188.682 | 188.243 |
| 2.000 | Lower cardiometabolic burden | HDL cholesterol | mg/dL | 3328.000 | 53.256 | 52.725 | 53.787 | 53.981 |

| profile | label | n_hard_class | unweighted_proportion | weighted_proportion |
| --- | --- | --- | --- | --- |
| 1.000 | Higher cardiometabolic burden | 1252.000 | 0.263 | 0.215 |
| 2.000 | Lower cardiometabolic burden | 3502.000 | 0.737 | 0.785 |

## Bootstrap stability

The final model was refit on 50 bootstrap samples. 50 replicates produced a complete matched solution. Profile labels were aligned to the original solution by minimizing squared distances between standardized profile means.

| profile | label | successful_replicates | mean_proportion | lower_95_proportion | upper_95_proportion | median_profile_distance | upper_95_profile_distance |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1.000 | Higher cardiometabolic burden | 50.000 | 0.263 | 0.222 | 0.315 | 0.116 | 0.980 |
| 2.000 | Lower cardiometabolic burden | 50.000 | 0.737 | 0.685 | 0.778 | 0.043 | 0.296 |

## Limitations

- Complete-case analysis can change the target population and may be biased if missingness is informative.
- Ordinary `mclust::Mclust()` does not use NHANES WTMEC2YR, SDMVPSU, or SDMVSTRA. Weighted summaries are sensitivity descriptions after hard classification, not a complex-survey LPA or nationally representative latent-class estimate.
- Gaussian mixtures are sensitive to skewness, outliers, covariance restrictions, initialization, and local solutions. The candidate comparison is not a substitute for replication or substantive validation.
- The three indicators define the profiles and should not be reused as independent external validation variables. Downstream analyses should account for classification uncertainty.
- The data are cross-sectional; profiles are descriptive and do not establish causality or clinical subtypes.

## Output files

The script is `analysis/agent_lpa_analysis.R`. Outputs include `data/derived/analysis_data.csv`, `results/model_selection.csv`, `results/class_sizes.csv`, `results/average_posterior.csv`, `results/external_validation.csv`, `results/weighted_profile_sizes.csv`, `results/bootstrap_stability.csv`, `results/bootstrap_summary.csv`, `results/analysis_report.md`, `results/session_info.txt`, and the professional analysis figures in `figures/`.
