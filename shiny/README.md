# METABRIC Explorer — local Shiny app

本地网站包含六个页面：Overview、Database、Visualise、Predict、Model、Guide。在线 shinyapps.io 部署尚未完成。

## 在 RStudio 启动

下载网站压缩包并解压，保留整个文件夹结构。在 RStudio Console 运行：

```r
source(file.choose())
```

在弹窗中选择解压后文件夹内的 **setup.R**。首次运行会安装缺失或过旧的 Shiny、bslib、DT、plotly 依赖。若未安装 metabricER，则使用随网站提供的本地安装包。随后浏览器打开本地网站。

网站运行时 Console 会保持占用，这是 Shiny 正常运行方式；点击 RStudio 的 Stop 结束本地服务。该本地地址仅在当前电脑及服务运行期间可用。

如果依赖已安装，也可直接运行：

```r
shiny::runApp("解压后的/METABRIC_Explorer", launch.browser = TRUE)
```

## 从 GitHub 源码启动

仓库的规范源数据位于 `data/METABRIC_RNA_Mutation.csv`。在仓库根目录运行：

```r
shiny::runApp("shiny", launch.browser = TRUE)
```

源码模式自动读取上一级 data 目录；单独分发的网站文件夹含自己的 data 目录。`scripts/6_deployment/23_prepare_shiny_app.R` 可从规范数据准备独立目录，不改动原始数据或模型。

## 页面与验收

| 页面 | 功能 |
| --- | --- |
| Overview | 数据背景、1,904 名患者、693 个字段、15 基因模型、ER / cohort 图及关键评价值 |
| Database | ER、cohort、年龄、亚型、临床文本和患者 ID 筛选；字段选择；分页与排序；全量及筛选 CSV 下载 |
| Field guide（Database 内） | 全部 693 个字段的说明、存储类型、缺失情况和模型输入身份；可搜索、筛选和导出 |
| Visualise | 同一筛选队列的分组分布图、散点图、悬停、缩放、图表图片导出与 Spearman 相关 |
| Predict / Upload CSV | 示例 CSV 下载、上传预览、批量预测、缺失与类型检查、结果导出 |
| Predict / Manual entry | 15 基因手动输入、ER+ / ER− 示例、部分缺失值填补和单条结果下载 |
| Model | 固定阈值、原测试 ROC、混淆矩阵、性能表下载及适用边界 |
| Guide | 与实际界面一致的操作步骤、数据来源、参考研究和联系方式 |

数据库表一次可显示任意最多 30 列，以便横向浏览。完整下载与筛选队列下载均包含全部 **693 列**。临床搜索与筛选均参与筛选队列导出；表格排序只影响显示顺序。

预测输入为提供的 mRNA z-score，不能直接用 raw counts / TPM 替代，不能按每次上传的批次重新标准化。支持 10,000 行以内、20 MB 以内的逗号分隔 CSV。额外字段不参与评分；可用 sample_id 或 patient_id 保留样本标识。

上传新文件或修改手动输入后会清除旧预测。个别 NA 使用已保存的训练中位数；整行缺失、缺少必需基因、重复列名和无效数值会给出错误提示。

## 评价与复现

网站只调用 `metabricER::predict_er()`，不重新拟合模型。对应模型为 metabric-er-enet-1.0.0，阈值 0.545，R 包版本 0.1.0。

原始完整 CSV 的 MD5 为 `c619471beb87af0f9fd4e4a40058654d`。应用启动会核对版本。原始生存变量 `overall_survival` 在这份文件中为 **1 = Living、0 = deceased**，已与 death_from_cancer 核对；字段指南按实际编码解释。

可从仓库根目录运行后端检查：

```r
source("shiny/tests/test_app.R")
```

## 数据、许可与联系

- 数据：Raghad Alharbi, [Breast Cancer Gene Expression Profiles (METABRIC), Zenodo v1](https://doi.org/10.5281/zenodo.4768794)，CC BY 4.0。
- [Kaggle 分发页](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric)。
- 原始研究：[Curtis et al., Nature (2012)](https://doi.org/10.1038/nature10983)；[Pereira et al., Nature Communications (2016)](https://doi.org/10.1038/ncomms11479)。
- 网站代码采用 MIT；数据保持其原始许可和署名信息。
- 维护者：Shengjie Sun，sunshengjie383@163.com。

## 部署阶段

本地运行验收后再配置 shinyapps.io。部署前需验证从 GitHub 安装的 R 包来源信息，并按作业要求确保公开访问；本地安装成功不等于平台已部署。本应用不包含账号令牌或部署凭证。
