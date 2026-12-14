# 从现有建模成果接续 Shiny 与 R 包

模型交接与一致性验证已于 2026-12-14 通过实际 R 运行完成，详见 [验证记录](ASSET_VERIFICATION_20261214.md)。R 包 0.1.0 的接口、文档、维护者资料与示例已完成，Linux 本地安装和 R CMD check 已通过，用户也已在 Windows R 4.6 安装并运行示例。Shiny 本地版已完成六个页面及浏览器验收，见 [网站验证记录](SHINY_LOCAL_VALIDATION_20261214.md)。[线上网站](https://mumu123.shinyapps.io/metabric-explorer/)已发布。[下载与使用指南](QUICKSTART.zh-CN.md)提供当前入口。下文保留交接步骤供复现使用。

## 1. 已找回的模型与数据

当前 main 已上传原始模型、完整 CSV 与各阶段 RDS，并取消了 RDS 的忽略规则：

| 文件 | 用途 | 当前 GitHub 状态 |
| --- | --- | --- |
| `outputs/4_test_eval_and_robustness/rds/12_final_models_eval.rds` | 冻结的模型、截距、22 个系数、15 基因顺序、FE 参数、训练集填补中位数、阈值和对照预测 | 已上传并验证 |
| `data/METABRIC_RNA_Mutation.csv` | 网站浏览、图表与下载所需的整个原始数据集 | 已上传并验证 |
| `scripts/0_utils/00_config_and_utils.R` | 原始 `apply_fe()` 定义 | 已有 |
| Stage 4 的系数表和逐样本预测表 | 核对收到的模型是否对应当前已报告结果 | 已有 |

原模型和原始数据已经确认对应，无需为网站或 R 包重新训练。

## 2. 导出模型的复现方法

在包含现有 `scripts/` 和 `outputs/` 的仓库根目录打开 RStudio。将收到的原始模型放到上表对应位置，运行：

```r
if (!requireNamespace("glmnet", quietly = TRUE)) {
  install.packages("glmnet")
}
source("scripts/6_deployment/21_export_model_bundle.R")
export_model_bundle(project_dir = ".")
```

如果模型单独放在其他文件夹，可以选择文件：

```r
source("scripts/6_deployment/21_export_model_bundle.R")
export_model_bundle(project_dir = ".", model_path = file.choose())
```

也可以由保管原始项目的建模同学运行该脚本。它仅从配置中提取 `apply_fe()`，不会执行配置内的个人电脑路径，不依赖原数据清洗缓存，也不会运行脚本 01–20。

脚本将核对：

1. 收到的模型是否包含完整的原模型字段、15 个基因、22 个模型输入和锁定阈值 `0.545`。
2. 现有 `apply_fe()` 是否重现模型 RDS 保存的测试集特征矩阵。
3. 保存系数的概率是否与原始 `glmnet`、RDS 中的预测以及 GitHub 逐样本预测表一致，最大误差不超过 `1e-12`。
4. 全部 381 条预测类别是否完全一致。
5. 每个基因出现 NA 时是否使用保存的训练集中位数。

检查通过后才写出 `deployment/metabric-er-enet-1.0.0/`，其中包括：

| 文件 | 后续用途 |
| --- | --- |
| `er_model_bundle.rds` | 同一模型的轻量预测表示，含截距、系数、FE 函数和固定参数 |
| `input_schema.csv` | 15 基因列名、数据类型、单位、填补值与训练范围 |
| `example_input.csv` | 来自训练集的 10 行演示输入 |
| `parity_input.csv` / `parity_expected.csv` | 381 行测试一致性样例，后续仅用于软件回归检查 |
| `export_validation.csv` | 本次实际运行的校验结果 |
| `model_coefficients.csv` | 包含截距的完整系数表 |
| `model_manifest.dcf` / `export_session.txt` / `MD5SUMS.csv` | 版本、运行环境与文件身份记录 |

本次实际运行已出现两条 `[PASS]`：381 条类别全部一致，最大概率差异 `9.99e-16`。若已存在同名导出目录，脚本会停止，可通过 `export_dir` 指定新目录，保留之前的成果。

`glmnet` 只在交接时用于对照原模型。后续预测可以使用已经核验的固定系数与原 FE，不必重新训练，也不必在网站启动时加载全部竞争模型。

## 3. 如果原模型确实丢失

先确认数据版本，再在单独的恢复目录复现原流程；为脚本统一设置项目路径，并使用版本表记录的原依赖。所有新结果必须与当前系数表、381 条概率和划分记录逐一核对。

模型恢复不能通过重新划分测试集或从已公开测试结果中选择更优模型来完成。若恢复后的模型与旧模型不同，应保留两套结果并重新确定哪一个版本正式发布，网站、R 包和报告随后全部指向该版本。

公开来源可用于恢复完整 CSV，但不能代替原建模同学对数据版本的确认：

- [Kaggle 数据页](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric)
- [作者存放于 Zenodo 的 v1](https://zenodo.org/records/4768794)，MD5 `c619471beb87af0f9fd4e4a40058654d` 与本次上传文件完全相同。v2 是不同版本，不用于替换当前模型的数据。

## 4. 两个软件模块的共享接口

包名为 `metabricER`，位于仓库的 `metabricER/` 子目录。开发分支安装指令为：

```r
# 当前开发版位于此分支；私有仓库需要当前 R 会话具有访问权限。
remotes::install_github("mumuzishuo/bio215",
  ref = "codex/deployment-handoff-v1", subdir = "metabricER", upgrade = "never")
```

R 包优先实现一个明确接口，Shiny 调用这个接口：

| 接口约定 | 已实现行为 |
| --- | --- |
| `predict_er(newdata)` | 接受 data.frame，默认返回 `Negative` / `Positive` 类别，满足课程明确要求 |
| 概率输出 | 可以额外提供；不能替代默认类别输出 |
| 输入特征 | 15 个原始基因列；用户不必手算 7 个工程特征 |
| 输入尺度 | 现有数据提供的 mRNA z-score，不直接接受原始 counts、TPM 或蛋白表达值 |
| 列顺序 | 按模型保存的顺序重排 |
| 缺失值 | 使用训练集保存的中位数；缺少整列、非数值、无穷值和完全缺失的样本需给出清晰处理规则 |
| 新数据标准化 | 不能按每次上传的数据重新计算 z-score，否则单行与批量预测会改变含义 |
| 模型版本 | 网站、包与报告共用同一个模型版本、阈值和预处理 |

上述四个函数已在 `metabricER/R/predict_er.R` 中实现并通过核心测试。已由 Shengjie Sun 维护，本地安装和 `R CMD check --no-manual` 均通过（0 ERROR / WARNING / NOTE）；Windows R 4.6 的本地源码安装及示例已由用户确认；从用户会话直接 GitHub 安装待完成。

网站已在 `shiny/` 实现 Overview、Database、Visualise、Predict、Model、Guide。Database 提供完整 693 列的字段指南、筛选及全量/筛选 CSV 下载；Predict 同时提供 CSV 上传、手动输入、示例及结果下载。临床变量与其余源数据用于探索，预测统一调用 R 包。完整操作见 [Shiny README](../shiny/README.md)。

## 5. 接下来的验收顺序

1. 收到原模型与完整 CSV，运行交接验证并检查实际日志。
2. 建立 R 包的唯一预测入口、文档、示例数据和输入检查，验证 R CMD check 及干净环境安装。
3. 建立 Shiny 数据库与可视化页面，再接入 R 包预测入口。
4. 使用交接样例核对脚本、R 包和网站的概率与类别一致性。
5. 部署至 shinyapps.io，检查上传、手填、筛选、下载及异常输入。
6. 确认公开访问并完成截图，再撰写与实际界面一致的 Website Usage。

前四项已完成，网站与 R 包的 381 条预测类别和概率一致。本阶段下一项是在用户的 RStudio 运行本地网站并验收：

1. 下载网站 ZIP 并解压，保留整个目录。
2. 在 RStudio 运行 `source(file.choose())`，选择解压目录的 `setup.R`。
3. Database 初始显示 1,904 人；下载 Predict 示例 CSV 后重新上传，应得到五个 Positive、五个 Negative。
4. 本地验收后配置 shinyapps.io，验证 GitHub 包来源和公开访问，完成线上测试与报告截图。

首次运行 `setup.R` 会安装缺少的依赖。Console 持续占用代表网站正在运行，点击 Stop 才会停止服务。无需重跑建模脚本。
