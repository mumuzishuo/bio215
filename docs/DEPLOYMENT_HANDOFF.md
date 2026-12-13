# 从现有建模成果接续 Shiny 与 R 包

当前阶段先完成模型交接与一致性验证。网站和 R 包尚未实现；本目录中的导出脚本也尚未对原始模型运行，不能把代码存在当作部署完成。

## 1. 当前缺少什么

仓库将 `outputs/*/rds/` 设为忽略目录，因此原始模型没有随 GitHub 一起交付。训练同学的本地项目应有：

| 文件 | 用途 | 当前 GitHub 状态 |
| --- | --- | --- |
| `outputs/4_test_eval_and_robustness/rds/12_final_models_eval.rds` | 冻结的模型、截距、22 个系数、15 基因顺序、FE 参数、训练集填补中位数、阈值和对照预测 | 缺少 |
| `METABRIC_RNA_Mutation.csv` | 网站浏览、图表与下载所需的整个原始数据集 | 缺少 |
| `scripts/0_utils/00_config_and_utils.R` | 原始 `apply_fe()` 定义 | 已有 |
| Stage 4 的系数表和逐样本预测表 | 核对收到的模型是否对应当前已报告结果 | 已有 |

请先联系原建模同学，索取前两项。可直接转发以下文字：

> 网站和 R 包要复用原来评估过的模型，请提供原项目中的 `outputs/4_test_eval_and_robustness/rds/12_final_models_eval.rds`，以及当时使用的完整 `METABRIC_RNA_Mutation.csv`。目前 GitHub 的系数 CSV 缺少截距和训练集填补参数，无法单独用于部署。请保留原文件；不需要重新训练模型。也可以在本地用交接导出脚本生成经过预测一致性核对的小型模型包。

这些文件不会由本脚本自动公开或上传。公开数据分发时应保留来源、版本与许可信息。

## 2. 找回文件后执行这一步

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

预期终端出现两条 `[PASS]`。这是预期输出，尚不是本次已获得的原模型运行结果。若已存在同名导出目录，脚本会停止，可通过 `export_dir` 指定新目录，保留之前的成果。

`glmnet` 只在交接时用于对照原模型。后续预测可以使用已经核验的固定系数与原 FE，不必重新训练，也不必在网站启动时加载全部竞争模型。

## 3. 如果原模型确实丢失

先确认数据版本，再在单独的恢复目录复现原流程；为脚本统一设置项目路径，并使用版本表记录的原依赖。所有新结果必须与当前系数表、381 条概率和划分记录逐一核对。

模型恢复不能通过重新划分测试集或从已公开测试结果中选择更优模型来完成。若恢复后的模型与旧模型不同，应保留两套结果并重新确定哪一个版本正式发布，网站、R 包和报告随后全部指向该版本。

公开来源可用于恢复完整 CSV，但不能代替原建模同学对数据版本的确认：

- [Kaggle 数据页](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric)
- [作者存放于 Zenodo 的 v2](https://zenodo.org/records/4768795)，页面列出 MD5 `403f3c05f2ee8bd4d403ac59e7396f16`。这是该公开副本的标识，尚未与原项目数据做字节核对。

## 4. 两个软件模块的共享接口

建议包名使用 `metabricER`，以实际可用名称为准；可放在仓库的 `metabricER/` 子目录中。此时安装指令为：

```r
# 待软件包实现、验证且仓库可访问后才可使用；当前不是已完成的安装入口。
remotes::install_github("mumuzishuo/bio215", subdir = "metabricER")
```

R 包优先实现一个明确接口，Shiny 调用这个接口：

| 接口约定 | 计划行为 |
| --- | --- |
| `predict_er(newdata)` | 接受 data.frame，默认返回 `Negative` / `Positive` 类别，满足课程明确要求 |
| 概率输出 | 可以额外提供；不能替代默认类别输出 |
| 输入特征 | 15 个原始基因列；用户不必手算 7 个工程特征 |
| 输入尺度 | 现有数据提供的 mRNA z-score，不直接接受原始 counts、TPM 或蛋白表达值 |
| 列顺序 | 按模型保存的顺序重排 |
| 缺失值 | 使用训练集保存的中位数；缺少整列、非数值、无穷值和完全缺失的样本需给出清晰处理规则 |
| 新数据标准化 | 不能按每次上传的数据重新计算 z-score，否则单行与批量预测会改变含义 |
| 模型版本 | 网站、包与报告共用同一个模型版本、阈值和预处理 |

这套接口描述的是开发目标。当前提交仅准备交接工具，没有宣称这些函数已经实现。

网站应包含 Home、Database、Visualisation、Prediction、Model Performance、Help。Database 提供完整原始 CSV 的浏览、筛选和下载；Prediction 同时提供 CSV 上传、手动输入、示例和结果下载。两个模块可分别展示探索所用字段和模型所需字段，原始数据中被排除的临床变量仍可用于数据库浏览。

## 5. 接下来的验收顺序

1. 收到原模型与完整 CSV，运行交接验证并检查实际日志。
2. 建立 R 包的唯一预测入口、文档、示例数据和输入检查，验证 R CMD check 及干净环境安装。
3. 建立 Shiny 数据库与可视化页面，再接入 R 包预测入口。
4. 使用交接样例核对脚本、R 包和网站的概率与类别一致性。
5. 部署至 shinyapps.io，检查上传、手填、筛选、下载及异常输入。
6. 确认公开访问并完成截图，再撰写与实际界面一致的 Website Usage。

本阶段需要反馈：找回的文件清单，以及交接脚本两条 `[PASS]` 或完整错误信息。没有模型时先完成文件交接，不必重跑所有建模脚本。
