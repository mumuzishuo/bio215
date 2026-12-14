# METABRIC Explorer 0.2.1 — local Shiny app

本地网站包含六个页面：Overview、Database、Visualise、Predict、Model、Guide。[在线使用](https://mumu123.shinyapps.io/metabric-explorer/) · [本地安装包及示例](https://github.com/mumuzishuo/bio215/tree/main/downloads) · [中文指南](https://github.com/mumuzishuo/bio215/blob/main/docs/QUICKSTART.zh-CN.md)

## 从上一版切换

如果旧版正在运行，先在 RStudio 点击 Stop。将新版 ZIP 解压到新目录，保留旧版文件。重新运行下方命令，选择新版的 `setup.R`。新版继续使用 metabricER 0.1.0。

## 在 RStudio 启动

下载网站压缩包并解压，保留整个文件夹结构。在 RStudio Console 运行：

```r
source(file.choose())
```

在弹窗中选择解压后文件夹内的 **setup.R**。首次运行会安装缺失或过旧的 Shiny、bslib、DT、plotly 依赖。若未安装 metabricER，则使用随网站提供的本地安装包。随后浏览器打开本地网站。

网站运行时 Console 会保持占用，这是 Shiny 正常运行方式；点击 RStudio 的 Stop 结束本地服务。该本地地址仅在当前电脑及服务运行期间可用。

如果依赖已安装，也可直接运行：

```r
shiny::runApp("解压后的/METABRIC_Explorer_v0.2.1", launch.browser = TRUE)
```

## 从 GitHub 源码启动

仓库的规范源数据位于 `data/METABRIC_RNA_Mutation.csv`。先安装 metabricER 和上述依赖，再在含有 shiny 目录的仓库根目录运行以下命令。

```r
shiny::runApp("shiny", launch.browser = TRUE)
```

源码模式自动读取上一级 data 目录；单独分发的网站文件夹含自己的 data 目录。`scripts/6_deployment/23_prepare_shiny_app.R` 可从规范数据准备独立目录，不改动原始数据或模型。

## 页面与验收

| 页面 | 功能 |
| --- | --- |
| Overview | 数据背景、1,904 名患者、693 个字段、受体分布、按组比较 ER、表达密度与突变频率 |
| Database | ER、cohort、年龄、亚型、临床文本和患者 ID 筛选；字段选择；分页与排序；全量及筛选 CSV 下载 |
| Field guide（Database 内） | 全部 693 个字段的说明、存储类型、缺失情况和模型输入身份；可搜索、筛选和导出 |
| Visualise | 按筛选队列绘制小提琴图、箱线图、直方图、散点、二维密度、基因热图与突变频率对比，支持 PNG 和数值导出 |
| Predict / Upload CSV | 一键加载示例、模板下载、上传预览、批量预测、得分直方图、结果导出 |
| Predict / Manual entry | 15 基因手动输入、ER+ / ER− 示例、部分缺失值填补和单条结果下载 |
| Model | 固定阈值、测试 ROC、混淆矩阵、两种排列重要性指标、得分分布和性能表 |
| Guide | 与实际界面一致的操作步骤、数据来源、参考研究和联系方式 |

数据库表一次可显示任意最多 30 列，以便横向浏览。完整下载与筛选队列下载均包含全部 **693 列**。临床搜索与筛选均参与筛选队列导出；表格排序只影响显示顺序。

预测输入为提供的 mRNA z-score，不能直接用 raw counts / TPM 替代，不能按每次上传的批次重新标准化。支持 10,000 行以内、20 MB 以内的逗号分隔 CSV。额外字段不参与评分；可用 sample_id 或 patient_id 保留样本标识。

上传新文件或修改手动输入后会清除旧预测。个别 NA 使用已保存的训练中位数；整行缺失、缺少必需基因、重复列名和无效数值会给出错误提示。

## 推荐的展示路线

1. Overview 中切换 ER、PR、HER2。右侧的分组图始终展示 ER，勾选 Show % 可比较不同大小的组。首页使用完整队列，封面为 [AI 生成的细胞示意图](COVER.md)。
2. 在 Database 取消 Positive，只保留 445 名 ER 阴性患者。进入 Visualise 后检查顶部患者数，点击 Edit filters 可返回修改。清除筛选后再对比两组。
3. 在 Distributions 选择 GATA3 与 MAPT，切换小提琴图和直方图。Scatter 图按组着色，Density 汇总所有入选患者的二维分箱人数。Spearman 相关基于所选两项均有记录的患者计算。
4. 在 Gene panel 比较亚型的 15 基因中位表达，右图是同一批患者的 Spearman 相关矩阵。至少需要三个患者，常数列对应的相关系数留空。下载按钮会导出一个长表 CSV，含两种矩阵。
5. Mutations 的排名来自所选患者中各基因非零突变注释的频率。右图按各 ER 组自己的人数计算比例，空组保留缺失值。下载文件覆盖 173 个字段，频率单位为 0 到 1 的比例。
6. Predict 中选择 Load example，再点击 Run batch prediction。10 条输入应得到 5 个 Positive 和 5 个 Negative。手填输入旁的刻度显示单个预测分数与 0.545 阈值的相对位置。
7. Model 中按 Log loss 或 AUROC 分别排序。每个基因在原始测试集置乱 100 次，误差线是一次标准差。测试集得分按真实标签着色，预测页的得分按预测类别着色。

带下载图标的图表可以单独导出双倍分辨率 PNG。图表使用本地资源，启动后无需另行加载远程图片。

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

线上版使用随应用打包的模型与评分函数。本地版依赖 metabricER。维护者更新部署时请参考 [部署文档](https://github.com/mumuzishuo/bio215/blob/codex/deployment-handoff-v1/docs/SHINY_CLOUD_DEPLOYMENT.md)，请勿上传账号凭证。
