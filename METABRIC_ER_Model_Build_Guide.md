# METABRIC 乳腺癌 ER 状态转录组预测模型

> **保存路径**：`/Users/xuran/XJTLU/BIO215/215_project/project/`（本目录按 5 大建模阶段镜像拆分 `scripts/` 与 `outputs/`，仅含纯建模代码、表格、图表与软件环境清单，适合直接上传 GitHub；未覆盖原 `pre/`、`scripts/` 与 `outputs/`）  
> **数据集**：`METABRIC_RNA_Mutation.csv`（1,904 名乳腺癌患者 × 693 列；Pereira et al., *Nature Communications*, 2016；Curtis et al., *Nature*, 2012）  
> **最终冠军模型**：正则化逻辑回归 **Elastic Net（Top-15 基因 + 7 项生物学工程特征，`alpha = 0.1`，`lambda.min = 0.002676`，训练集开发期 OOF 阈值 `0.545`）**  
> **独立测试集表现（主要最终评估依据，`n = 381`）**：**AUROC = 0.9942（95% CI: 0.9868–0.9989）**｜**AUPRC(ER+) = 0.9984**｜**AUPRC(ER−) = 0.9677**｜**Accuracy = 96.85%（369/381）**｜**Balanced Accuracy = 97.16%**｜**Brier = 0.0224**

---

## 0. 全局概览与方法学边界说明

本版本将全部建模脚本与产出按 **5 大阶段镜像分层**（`scripts/<stage>/` ↔ `outputs/<stage>/{tables,figures,rds}/`，原始数据集存于 `data/`，建模软件环境版本表 `table4_package_versions.csv` 置于项目根目录），并严格界定每一项评估指标的统计学边界：

1. **标签相关步骤零泄漏（明确区分上游预标准化局限）**：
   * 全部**有监督/标签相关步骤**——差异表达分析、共识特征选择、特征工程方向确定、超参数调优与 OOF 阈值选择——均**严格限定在 80% 训练集（`n = 1,523`）或其内层训练折中执行**，20% 独立测试集（`n = 381`）全程锁存，仅在最终评估时打开一次。
   * **数据局限性前置披露**：Kaggle/cBioPortal 提供的 `METABRIC_RNA_Mutation.csv` 中，489 个 mRNA 列已在上游被预标准化为全队列 z-score（所有列 `mean = 0.0000, SD = 1.0003`）。无监督边际均值/方差缩放先于切分发生，因此防泄漏保证严格限定于**有监督/标签相关流程**；若未来获取未标准化原始表达矩阵，应在各训练折内部重新执行标准化。
2. **训练期 CV 基准与 OOF 阈值指标的准确解释边界**：
   * **基因数嵌套 CV（`07`）**：在每个外层 4/5 训练折内重新对全部 489 个基因排序，用于无泄漏地确定基因数 `K = 15`。
   * **固定全训练集 Top-15 后的嵌套 5 折 CV（`10` Part A）**：`10` 在外层折循环之前直接读取 `06` 在全训练集上选出的 Top-15 基因，仅在外层折内重新拟合 FE 方向并用内层 3 折 CV 重新调优模型超参数（从而避免复用 `09` 的 `Rep1` 调参折）；**但外层验证样本在 `06` 中已参与选基因**。因此该结果应严格解释为**“固定全训练集 Top-15 panel 后的超参数调优评估”**，**不能作为包含选基因在内的完整建模流程的无偏性能估计**。
   * **开发集 5×3 重复 CV（`10` Part B）与 OOF 阈值选择（`11`）**：`09` 用 `Rep1` 选超参，`10` Part B 的 5×3 CV 包含 `Rep1`，`11` 又基于这批开发期 OOF 预测概率扫描得到阈值 `0.545`。因此，阈值 `0.545` 属于**训练集内的开发选择**，其在训练集 OOF 上对应的 Macro-F1（`0.957`）、Specificity（`0.941`）等数值**不代表独立的阈值性能估计**。
   * **主要最终评估依据**：锁存的 **20% 独立测试集（`n = 381`）**从未参与选基因、调参或阈值选择，仍是模型判别力与锁定阈值 `0.545` 泛化性能的主要最终评估依据。
3. **METABRIC 内部留一队列稳健性分析（不宣称外部医院验证）**：
   * 主 80/20 划分跨全部 5 个 cohort 抽样，因此“固定 panel”的 cohort 留出属于乐观参考。`15` 的**主模式**在 4 个非留出队列内完整重跑**四方法共识选基因 + FE 方向 + `alpha` 网格调参 + OOF 阈值优化**，定位为 **METABRIC 内部 cohort-held-out 稳健性分析**（非独立外部多医院验证）。
4. **探索性事后消融 + 多重比较校正**：
   * `14` 在同一测试集上开展 10 组消融（9 次对冠军的配对 DeLong 检验），**不影响冠军模型选择**；同时汇报**名义（未校正）p 值**与 **Benjamini-Hochberg FDR / Holm-Bonferroni 校正 p 值**，所有消融差异按**探索性事后发现**解读。

---

## 1. 5 阶段镜像目录结构与 20 脚本解析


| 阶段目录 | 脚本文件 | 产出 Tables (`outputs/<stage>/tables/`) | 产出 Figures (`outputs/<stage>/figures/`) | 产出 RDS (`outputs/<stage>/rds/`) |
| :--- | :--- | :--- | :--- | :--- |
| **`0_utils/`** | `00_config_and_utils.R` | —（全局配置、5 阶段路径、指标、FE、共享 4 方法排序器、绘图主题） | — | 被 `01`–`20` `source()` |
| **`0_utils/`** | `run_all.R` | —（一键顺序执行 `01`–`20`） | — | 全流程可复现产物 |
| **`1_data_process/`** | `01_load_and_audit_columns.R` | `table_s1_column_audit.csv`<br>`table_s2_ihc_concordance_raw.csv`<br>*（同时在项目根目录写入 `table4_package_versions.csv`）* | — | `rds/01_clean_data.rds` |
| **`1_data_process/`** | `02_clinical_baseline_table1.R` | `table1_clinical_baseline.csv` | — | — |
| **`1_data_process/`** | `03_stratified_split_and_cv.R` | — | — | `rds/03_split_and_folds.rds` |
| **`1_data_process/`** | `04_train_differential_expression.R` | `table_train_de_genes.csv` | — | `rds/04_de_train.rds` |
| **`1_data_process/`** | `05_plot_fig1_workflow.R` | — | `fig1_workflow_diagram.{png,pdf}` | — |
| **`2_feature_selection/`** | `06_consensus_feature_selection.R` | `table_feature_selection_consensus.csv` | — | `rds/06_consensus_fs.rds` |
| **`2_feature_selection/`** | `07_nested_cv_panel_size.R` | `table_nested_cv_panel_size.csv`<br>`table_nested_cv_panel_size_raw.csv` | — | `rds/07_nested_cv.rds` |
| **`2_feature_selection/`** | `08_plot_fig2_data_and_fs.R` | — | `fig2_data_and_feature_selection.{png,pdf}` | — |
| **`3_model_training_and_cv/`** | `09_hyperparameter_tuning.R` | `tune_glmnet.csv`, `tune_ranger.csv`, `tune_xgboost.csv`, `tune_svm.csv`, `tune_mlp.csv` | — | `rds/09_tuned_params.rds` |
| **`3_model_training_and_cv/`** | `10_nested_and_dev_cv_benchmark.R` | `table_nested_cv_model_benchmark.csv`<br>`table_nested_cv_model_benchmark_raw.csv`<br>`table_cv_benchmark_summary.csv`<br>`table_cv_benchmark_raw15_folds.csv` | — | `rds/10_cv_benchmark.rds` |
| **`3_model_training_and_cv/`** | `11_imbalance_and_threshold_opt.R` | `table_cv_imbalance_comparison.csv`<br>`table_oof_threshold_optimization.csv` | — | `rds/11_threshold_opt.rds` |
| **`4_test_eval_and_robustness/`** | `12_final_train_and_test_eval.R` | `table3_test_evaluation_all_models.csv`<br>`table_champion_enet_coefficients.csv` | — | `rds/12_final_models_eval.rds` |
| **`4_test_eval_and_robustness/`** | `13_plot_fig3_benchmark_and_test.R` | — | `fig3_model_benchmark_evaluation.{png,pdf}` | — |
| **`4_test_eval_and_robustness/`** | `14_ablation_studies.R` | `table_ablation_study.csv` | — | `rds/14_ablation.rds` |
| **`4_test_eval_and_robustness/`** | `15_internal_cohort_heldout.R` | `table_loco_cohort_validation.csv` | — | `rds/15_cohort_heldout.rds` |
| **`4_test_eval_and_robustness/`** | `16_ihc_concordance_and_subgroups.R` | `test_set_predictions_detailed.csv`<br>`table_s3_misclassified_test_cases.csv`<br>`table_subgroup_test_performance.csv` | — | `rds/16_ihc_subgroups.rds` |
| **`4_test_eval_and_robustness/`** | `17_plot_fig4_ablations_cohort_ihc.R` | — | `fig4_ablations_loco_subgroups.{png,pdf}` | — |
| **`5_model_interpretation/`** | `18_permutation_and_shap.R` | `table2_top15_gene_annotations.csv`<br>`table_permutation_importance_raw15.csv`<br>`table_shap_champion_22features.csv`<br>`table_shap_xgboost_raw15.csv`<br>`table_shap_case_studies.csv` | — | `rds/18_shap.rds` |
| **`5_model_interpretation/`** | `19_plot_fig5_shap_global.R` | — | `fig5_shap_global_and_concordance.{png,pdf}` | — |
| **`5_model_interpretation/`** | `20_plot_fig6_shap_dependence_cases.R` | — | `fig6_shap_dependence_and_cases.{png,pdf}` | — |


---

## 2. 构建模型具体步骤（脚本以及结果）解析

### Stage 1：`1_data_process/` — 数据审计、基线特征、严格切分与流程图（脚本 `01`–`05`）

#### `01_load_and_audit_columns.R`
* **维度核验**：`1,904` 例患者 × `693` 列 = `31` 临床 + `489` 数值 mRNA + `173` 字符串突变（`*_mut`）。无重复 `patient_id`，`er_status`（ER+ `1,459` [76.63%]，ER− `445` [23.37%]）与 489 列 mRNA 均 **0 缺失**。
* **上游预标准化检查（重要数据局限）**：全部 489 列 mRNA 的全队列均值均为 `0.0000`、标准差均为 `1.0003`（即 $\sqrt{1904/1903}$），证实上游数据导出时已使用全队列分布进行了标准化。本模型不再对其做额外全局缩放，而是明确记录为数据局限，并保证所有**有监督/标签相关步骤**严格隔离测试集。
* **标签泄漏列严格剔除**（输出 `outputs/1_data_process/tables/table_s1_column_audit.csv`）：剔除直接代理 `er_status_measured_by_ihc`（修正原表 `"Positve"` 拼写错误后仅用于 `16` 事后一致性检验，原始列联表存至 `table_s2_ihc_concordance_raw.csv`）、分型代理 `3-gene_classifier_subtype` / `pam50_+_claudin-low_subtype` / `integrative_cluster`、下游治疗 `hormone_therapy` / `chemotherapy` / `radio_therapy` / `type_of_breast_surgery`、未来结局 `overall_survival*` / `death_from_cancer`，以及并行病理指标（仅用于 Table 1 与事后亚组分析）。`173` 列 `*_mut` 字符串转为 `0/1` 二值，仅用于 `14` 探索性多组学消融。
* **环境版本记录**：同步将建模使用的 R 及 17 个 CRAN 包版本号写入项目根目录 `table4_package_versions.csv`。

#### `02_clinical_baseline_table1.R` & `03_stratified_split_and_cv.R`
* `02` 生成 46 行科研基线表 `outputs/1_data_process/tables/table1_clinical_baseline.csv`（Wilcoxon / Chi-square / Fisher）。
* `03` 在**任何有监督计算之前**，固定 `set.seed(2026)` 执行跨 5 队列分层 80/20 切分：训练集 `n = 1,523`（ER+ `1,167` [76.63%]，ER− `356` [23.37%]）、独立测试集 `n = 381`（ER+ `292` [76.64%]，ER− `89` [23.36%]，全程锁定）。在训练集内部生成 5 折 × 3 次重复分层 CV（`Rep1 / Rep2 / Rep3`，共 15 折）。

#### `04_train_differential_expression.R` & `05_plot_fig1_workflow.R`
* `04` 仅在 80% 训练集上做 489 基因 Wilcoxon 检验与 BH-FDR 校正，检出 **283 / 489** 显著基因（`BH-FDR < 0.001`：124 ER+ 上调，159 ER− 上调），写入 `outputs/1_data_process/tables/table_train_de_genes.csv`。Kaggle 489 基因 panel **不含 `esr1`、`foxa1`、`pgr`**，单变量首位为 `gata3`（Cohen's d = `3.14`, AUC = `0.974`, FDR = `6.31e-159`），其次为 `mapt`、`igf1r`、`bcl2`、`ccne1`、`egfr`。
* `05` 独立绘制 **Figure 1**（`outputs/1_data_process/figures/fig1_workflow_diagram.{png,pdf}`）：展示完整 3 阶段 10 步建模方法学流程图，右侧 `"Locked Test Set (n = 381)"` 留白充足无裁切，副标题明确限定有监督步骤并披露预标准化 z-score。

---

### Stage 2：`2_feature_selection/` — 四方法共识选基因与嵌套基因数肘部曲线（脚本 `06`–`08`，仅训练集）

#### `06_consensus_feature_selection.R`
* 在训练集的 15 个 CV 折中，每折运行 4 种互补排序器（Wilcoxon 对称 AUC、LASSO `glmnet(alpha=1)`、Random Forest 排列重要性 `ranger`、XGBoost Gain），并用 **Reciprocal Rank Fusion（平滑常数 $c = 5$）** 聚合：
  $$\text{RRF}(g) = \frac{1}{15} \sum_{k=1}^{15} \frac{1}{4} \sum_{m=1}^{4} \frac{1}{r_{g,k}^{(m)} + 5}$$
* 同步在训练集上运行 `Boruta(maxRuns = 80)`（85 Confirmed / 47 Tentative / 357 Rejected），**最终 Top-15 基因 15/15 全部获 Boruta Confirmed**（写入 `outputs/2_feature_selection/tables/table_feature_selection_consensus.csv`）：  
  `gata3, mapt, igf1r, bcl2, cdk6, ccne1, egfr, srd5a1, ttyh1, hsd17b4, ar, erbb2, hsd17b8, aph1b, bmpr1b`
* **关键发现**：`erbb2`（HER2）单变量 Wilcoxon 仅排 **#393/489**（AUC = `0.518`），但在 LASSO（#6.3）、XGBoost（#13.3）与 RF（#16.7）中跃升至前 15，体现了典型的多变量上下文交互效应。

#### `07_nested_cv_panel_size.R` & `08_plot_fig2_data_and_fs.R`
* `07` 利用外层 5 折中**严格仅由该外层 4/5 训练数据产生的无泄漏排名**，依次评估 `K ∈ {1, 2, 3, 5, 8, 10, 12, 15, 20, 25, 30, 50, 100, 489}`（写入 `table_nested_cv_panel_size.csv` 与 `table_nested_cv_panel_size_raw.csv`）。
* `K = 1`（仅 `gata3`）外层 ElasticNet AUROC = `0.9728 ± 0.0065`（Brier `0.0478`）；到 **`K = 15`** 达到平台期峰值（**AUROC = `0.9908 ± 0.0033`**，Brier `0.0285`），在减少 **96.9%** 输入维度的同时优于全 489 基因（AUROC `0.9907`，Brier `0.0340`），锁定 `K = 15`。
* `08` 独立输出 **Figure 2**（`outputs/2_feature_selection/figures/fig2_data_and_feature_selection.{png,pdf}`），包含 4 个子图：
  * `(A)` METABRIC 5 个队列（Cohort 1–5）ER 状态分布堆叠柱状图；
  * `(B)` 训练集 489 基因差异表达火山图（标注 Top-15 与多变量选出的 `ERBB2`）；
  * `(C)` 15 个 CV 折四方法（Wilcoxon / LASSO / RF Perm / XGB Gain）平均排名热图；
  * `(D)` 外层折内重新排序的嵌套 5 折 CV 基因数 `K` 肘部曲线（ElasticNet / RF / XGBoost，mean AUROC ± SE）。

---

### Stage 3：`3_model_training_and_cv/` — 超参调优、训练期 CV 基准与阈值选择（脚本 `09`–`11`，仅训练集）

#### `09_hyperparameter_tuning.R` & `10_nested_and_dev_cv_benchmark.R`
1. **7 项生物学导向工程特征**（方向基因集合严格在训练折内以 `|mean_diff| >= 0.5` 自动拟合，避免 `erbb2` 混入方向模块，且避免 z-score 跨零相除）：
   * `fe_luminal_score`（9 个 ER+ 基因均值）、`fe_basal_score`（5 个 ER− 基因均值）、`fe_luminal_basal_diff`（前者减后者）、`fe_steroid_balance`（`mean(hsd17b4, hsd17b8) - srd5a1`）、`fe_cellcycle_rtk`（`mean(cdk6, ccne1, egfr)`）、**`fe_apocrine_interact = ar × erbb2`**、`fe_panel_sd`（样本内 15 基因标准差）。
2. **`09` 开发期网格调参**（`outputs/3_model_training_and_cv/tables/tune_*.csv`）：在训练 `Rep1` 5 折上比较 5 类算法的 Raw 15 与 +FE 网格。
3. **`10` 两套训练期 CV 对比结果（明确界定统计解释范围）**：
   * **Part A — 固定全训练集 Top-15 后的嵌套 5 折 CV**（`table_nested_cv_model_benchmark.csv`）：在外层折内重新拟合 FE 并用内层 3 折 CV 重新调优超参数（避免复用 `Rep1` 调参折），用于评估“固定 Top-15 panel 后的模型参数调优与比较”；由于 Top-15 基因预先由全训练集选出，**本表不代表含特征选择在内的完整流程无偏估计**：

   | 排名 | 模型配置 | 固定 Panel 嵌套 5 折 AUROC (±SD) | 嵌套 Brier | 嵌套 LogLoss | 嵌套 Acc | 嵌套 Macro-F1 |
   | :-: | :--- | :---: | :---: | :---: | :---: | :---: |
   | **1** | **Elastic Net (Top-15 + FE)** | **`0.9917 ± 0.0029`** | `0.0264` | `0.1002` | `96.5%` | `0.952` |
   | 2 | Elastic Net (Raw 15) | `0.9916 ± 0.0030` | `0.0270` | `0.1042` | `96.6%` | `0.952` |
   | 3 | MLP Neural Net (Top-15 + FE) | `0.9914 ± 0.0039` | `0.0262` | `0.0999` | `96.7%` | `0.954` |
   | 4 | XGBoost (Raw 15) | `0.9909 ± 0.0027` | `0.0275` | `0.1010` | `96.3%` | `0.949` |
   | 5 | RBF SVM (Raw 15) | `0.9908 ± 0.0035` | `0.0262` | `0.0972` | `96.7%` | `0.953` |
   | 6 | Random Forest (Raw 15) | `0.9900 ± 0.0036` | `0.0306` | `0.1136` | `96.1%` | `0.946` |
   | 7 | GATA3-only GLM | `0.9728 ± 0.0065` | `0.0478` | `0.1701` | `93.6%` | `0.908` |

   * **Part B — 开发集 5×3 重复 CV 基准**（`table_cv_benchmark_summary.csv`，固定 `09` 在 `Rep1` 选出的超参，因此与调参折重叠，仅作开发阶段横向比较）：`Elastic Net (Top-15 + FE)` 同样居首（AUROC `0.9914 ± 0.0039`，AUPRC `0.9974`，Brier `0.0258`，LogLoss `0.0967`），与 Part A 的结果接近。两者均受固定全训练集 panel 的条件限制，数值接近不足以证明不存在过拟合；泛化表现以锁定测试集评估为主要依据。

#### `11_imbalance_and_threshold_opt.R`
* 类别加权与折内过采样均未提升 AUROC（均 `0.991`）但恶化校准（Brier `0.0258 → 0.0301 / 0.0300`，见 `table_cv_imbalance_comparison.csv`）。因此保留无加权概率输出，在 `10` Part B 的训练集 OOF 概率上扫描阈值，选定 **Max Macro-F1 阈值 `0.545`**（`table_oof_threshold_optimization.csv`：训练集 OOF 上 Spec `0.941`、Macro-F1 `0.957`）。
* **统计限定**：由于该批 OOF 预测包含 `Rep1` 调参折且阈值 `0.545` 直接在其上最大化 Macro-F1 得到，上述训练期 OOF 阈值指标**仅属于开发选择记录，不作为独立的阈值性能估计**；阈值 `0.545` 的独立泛化表现以 Stage 4 锁定测试集评估为准。

---

### Stage 4：`4_test_eval_and_robustness/` — 独立测试集、探索性消融、内部留一队列与临床 IHC（脚本 `12`–`17`）

#### `12_final_train_and_test_eval.R` & `13_plot_fig3_benchmark_and_test.R`
* 用全部 80% 训练集重训冠军模型（`lambda.min = 0.002676`，21/22 非零系数，存至 `table_champion_enet_coefficients.csv`），纯 base R 公式与 `glmnet::predict()` 最大差值 `4.44e-16`。
* **测试集最终结果（主要最终评估依据，`n = 381`，2,000 次分层 Bootstrap 95% CI，见 `table3_test_evaluation_all_models.csv`）**：
  * **AUROC = `0.9942`（95% CI: `0.9868–0.9989`）**
  * **AUPRC (ER+) = `0.9984`**（基线 `0.766`）；**AUPRC (ER− 少数类) = `0.9677`**（严格基线 `0.234`）
  * **Brier = `0.0224`**（校准截距 `0.272`，斜率 `1.353`）
  * **混淆矩阵（`thr = 0.545`）**：`TP = 282, FN = 10, TN = 87, FP = 2` → **Accuracy = `96.85%`（369/381）**、**Balanced Acc = `97.16%`**、**Sensitivity = `96.6%`**、**Specificity = `97.8%`**、**Macro-F1 = `0.9573`**。
  * **DeLong 检验**：训练集 OOF（`n = 1,523`）上冠军显著优于单基因 `GATA3-only`（`z = 5.217, p = 1.82e-7`）；测试集上冠军与 RF（`0.9958`）、XGBoost（`0.9954`）、RBF SVM（`0.9951`）、MLP（`0.9938`）无统计差异（`p = 0.24–0.70`），严格不看测试集改模型。
* `13` 绘制 **Figure 3**（`outputs/4_test_eval_and_robustness/figures/fig3_model_benchmark_evaluation.{png,pdf}`），包含 6 个子图：`(A)` 开发集 5×3 CV 箱线图 + 固定 Panel 嵌套 5 折 CV 红菱形均值、`(B)` 测试集 ROC 曲线、`(C)` 测试集 ER+ PRC 曲线、`(D)` 测试集 ER− 少数类 PRC 曲线、`(E)` 冠军混淆矩阵（`thr = 0.545`）、`(F)` 冠军概率校准曲线。

#### `14_ablation_studies.R` 采取消融实验（含多重比较校正）
以下 9 组对冠军的配对 DeLong 检验均为**测试集上的事后探索性对比**（不改变模型选择，写入 `outputs/4_test_eval_and_robustness/tables/table_ablation_study.csv`）：

| 消融配置 | 特征数 | Test AUROC | Test Brier | 名义 DeLong `p_raw` | BH-FDR `p_bh` | Holm `p_holm` | 解读 |
| :--- | :-: | :---: | :---: | :---: | :---: | :---: | :--- |
| 1. `GATA3` only | 1 | `0.9872` | `0.0338` | `0.153` | `0.251` | `0.766` | 校准明显弱于多基因（OOF DeLong `p = 1.82e-7`） |
| 2. Top-5 raw | 5 | `0.9947` | `0.0246` | `0.788` | `0.887` | `1.000` | 区分度持平，但 Brier 略弱且缺 `AR/ERBB2` |
| 3. No-Top2 (`-GATA3/-MAPT`) | 13 | `0.9885` | `0.0324` | `0.0194` | `0.0604` | `0.155` | 探索性下降趋势，但仍保持 ~0.989 体现通路冗余 |
| 4. No-GATA3 (raw) | 14 | `0.9891` | `0.0318` | `0.0083` | `0.0604` | `0.0748` | 名义显著、校正后边缘（`BH = 0.060`） |
| 5. No-GATA3 (+FE) | 21 | `0.9910` | `0.0292` | `0.0201` | `0.0604` | `0.155` | 缺 `GATA3` 时 FE 提升 AUROC +0.0018、Brier 降 8.2% |
| 6. Top-15 raw | 15 | `0.9934` | `0.0236` | `0.167` | `0.251` | `0.766` | 温和但全指标一致正向增益 |
| **7. Champion: Top-15 + FE** | **22** | **`0.9942`** | **`0.0224`** | **ref** | **ref** | **ref** | **锁定的冠军模型** |
| 8. Multi-omics (+15 突变 + 负荷) | 38 | `0.9923` | `0.0264` | `0.0332` | `0.0747` | `0.199` | 名义略降、校正后边缘；叠加稀疏突变无增益 |
| 9. All 489 mRNA | 489 | `0.9945` | `0.0221` | `0.730` | `0.887` | `1.000` | 与 15 基因模型无差异（降维 96.9%） |
| 10. All 489 mRNA + 173 突变 | 662 | `0.9941` | `0.0222` | `0.928` | `0.928` | `1.000` | 同上 |

> **严谨表述**：多重比较校正后（BH-FDR / Holm），9 组事后对比均未达到校正后 `< 0.05`（`No-GATA3` 与加突变落在边缘区间 `BH = 0.060–0.075`），报告中客观定位为**探索性方向证据**。

#### `15_internal_cohort_heldout.R` — METABRIC 内部留一队列稳健性分析
* **主模式（Full-Pipeline Strict Cohort-Held-Out）**：每次留出 1 个内部 cohort，仅在其余 4 个 cohort 内完整重跑**四方法共识选 Top-15 + FE 方向拟合 + 内层 5 折 `alpha` 网格调参 + 内层 OOF 阈值选择**（写入 `table_loco_cohort_validation.csv`）：

| 留出内部队列 | `n_test` | 与主 Top-15 重合数 | 折内选定 `alpha` | 折内 OOF 阈值 | Strict AUROC | Strict Acc | Strict Brier | 乐观固定 panel AUROC（仅参考） |
| :--- | :-: | :-: | :-: | :-: | :---: | :---: | :---: | :---: |
| Cohort 1 | 481 | 13 / 15 | `1.00` | `0.555` | **`0.992`** | `96.5%` | `0.0250` | `0.993` |
| Cohort 2 | 286 | 13 / 15 | `0.75` | `0.605` | **`0.992`** | `97.9%` | `0.0213` | `0.994` |
| Cohort 3 | 734 | 12 / 15 | `0.75` | `0.550` | **`0.988`** | `95.9%` | `0.0302` | `0.990` |
| Cohort 4 | 236 | **15 / 15** | `0.50` | `0.585` | **`0.996`** | `96.6%` | `0.0221` | `0.996` |
| Cohort 5 | 167 | 13 / 15 | `0.25` | `0.615` | **`0.993`** | `97.6%` | `0.0244` | `0.994` |

* 完整重跑主流程后，5 个内部留出队列 AUROC 稳健保持在 **`0.9884–0.9964`**、准确率 **`95.9%–97.9%`**，且每次独立重选的 Top-15 与主 panel 重合率达 **80%–100%（12–15/15）**。本分析严格定位为 **METABRIC 内部 cohort-held-out 稳健性分析**，不宣称为独立外部医院验证。

#### `16_ihc_concordance_and_subgroups.R` & `17_plot_fig4_ablations_cohort_ihc.R`
* `16` 输出逐样本预测明细（`test_set_predictions_detailed.csv`）、12 例误判表（`table_s3_misclassified_test_cases.csv`）及 6 维度亚组表（`table_subgroup_test_performance.csv`）。
* 相对未作为输入或目标参与拟合的临床病理 IHC（`n = 377`），模型 **AUROC = `0.9613`**、**Acc = `94.16%`**。同一批患者中 curated `er_status` 与 IHC 的一致率为 **`94.69%`**，这是描述性参照，不能当作模型的理论性能上限；IHC 也不是独立患者队列的外部验证。**LumA（129/129）、LumB（101/101）、Grade 1（32/32）在本测试样本中均达到 100% 准确率**；全部 12 例误判位于非管腔亚型，其中 **5/12（41.7%，含 2/2 假阳性 `#4354`, `#5577`）与 IHC 标签一致**。
* `17` 输出 **Figure 4**（`outputs/4_test_eval_and_robustness/figures/fig4_ablations_loco_subgroups.{png,pdf}`），包含 4 个子图：`(A)` 探索性事后消融、`(B)` METABRIC 内部留一队列稳健性、`(C)` 6 维度临床亚组准确率、`(D)` 独立临床 IHC 概率分布一致性。

---

### Stage 5：`5_model_interpretation/` — 排列重要性与模型归因（脚本 `18`–`20`）

* **`18_permutation_and_shap.R`** 输出 5 张解释性表格（`outputs/5_model_interpretation/tables/`）：`table2_top15_gene_annotations.csv`、`table_permutation_importance_raw15.csv`、`table_shap_champion_22features.csv`、`table_shap_xgboost_raw15.csv`、`table_shap_case_studies.csv`。
  * 端到端测试集排列重要性（`B = 100`）按 **平均 ΔLogLoss** 排序的前 6 位：`GATA3 (+0.0937)`、`IGF1R (+0.0520)`、`MAPT (+0.0392)`、`BCL2 (+0.0224)`、**`AR (+0.0078)`**、**`ERBB2 (+0.0065)`**。这些数值不是 AUROC 降幅；例如 `GATA3` 的平均 ΔAUROC 为 `0.01576`。
  * 冠军模型在 **22 个输入特征空间、log-odds 尺度**上的加性贡献为 $\phi_j(x) = \beta_j(x_j - \mu_j)$（原运行记录加和误差 `5.33e-15`）。将其称为 SHAP 时，需明确使用训练集边际背景的 interventional 解释约定，不能凭加和恒等式声称得到相关基因的 conditional SHAP。当前将线性工程项重新分配到 15 个基因，而 `ar × erbb2` 与 panel SD 两项仍单独保留；15 基因部分与 XGBoost TreeSHAP 的全局排序相关为 **Spearman ρ = `0.950（p < 1e-7）`**，不等于两种完整原始基因 SHAP 的严格一致性。
  * **`fe_apocrine_interact = ar × erbb2`**（`beta = -0.338`）对当前模型的 ER+ log-odds 有负向贡献，提供与 ER−/AR/HER2 相关生物学解释相容的线索。输入为中心化 z-score，乘积较大也可能来自两个负值；该系数本身不能确定 ER−/AR+/HER2+ 亚型或证实机制。`exp(beta) = 0.713` 是工程乘积项单位变化的系数变换，不宜解释为单独改变某一基因的因果效应。
* **`19_plot_fig5_shap_global.R`** 输出 **Figure 5**（`outputs/5_model_interpretation/figures/fig5_shap_global_and_concordance.{png,pdf}`），包含 4 个子图：`(A)` 端到端测试集排列重要性、`(B)` 冠军精确线性 SHAP 蜂群图（Top 16/22）、`(C)` XGBoost 原生 TreeSHAP 蜂群图（Raw 15）、`(D)` 线性折叠 SHAP vs TreeSHAP 跨模型一致性散点图。
* **`20_plot_fig6_shap_dependence_cases.R`** 输出 **Figure 6**（`outputs/5_model_interpretation/figures/fig6_shap_dependence_and_cases.{png,pdf}`），包含 8 个子图：`(A)–(D)` 4 张非线性 XGBoost TreeSHAP 依赖曲线（`GATA3×IGF1R`、`AR×ERBB2`、`ERBB2×AR`、`MAPT×CDK6`）+ `(E)–(H)` 4 例冠军线性 SHAP 局部瀑布图（TP `#5287` [LumA]、TN `#5529` [Basal]、FP `#4354` [Her2, IHC+]、FN `#4694` [Basal]）。

---

## 3. 复现方式

```bash
# 一键复现全部 5 阶段 20 个模块化脚本（输出自动归档到 project/outputs/，并在根目录写入 table4_package_versions.csv）
Rscript /Users/xuran/XJTLU/BIO215/215_project/project/scripts/0_utils/run_all.R
```

