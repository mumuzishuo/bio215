# METABRIC Explorer 中文上手指南

[项目首页](../README.md) · [在线使用](https://mumu123.shinyapps.io/metabric-explorer/) · [下载中心](../downloads/README.md) · [English guide](USER_GUIDE.md)

想先看效果，直接打开网站。需要在 R 里批量处理数据，下载 R 包即可。需要在自己的电脑上运行完整网站，下载本地版 ZIP，里面已经附带 R 包。

[下载独立 R 包手册](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0_manual.zip)，解压后打开 `index.html`，可以离线查阅函数、CSV 批量操作和模型评价。直接从 GitHub 安装请看[首页示例](../README.md#install-from-github)。

## 第一次使用网站

1. 打开 **Overview** 查看完整队列。1,904 例乳腺肿瘤中，ER 阳性 1,459 例，阴性 445 例。ER 指雌激素受体。
2. 进入 **Database**，保留默认的其他条件，取消勾选 **Positive**。此时应剩下 445 例。打开 **Visualise**，顶部人数也应变成 445。首页始终保留完整队列。
3. 点 **Edit filters** 返回并恢复两个 ER 组。在 **Visualise → Distributions** 选择 GATA3 和 MAPT。完整队列的 Spearman 秩相关系数约为 0.615。切换 **Scatter** 和 **Density** 可以分别看单个样本和各区域的样本数。
4. 打开 **Gene panel**，按分子亚型分组。左图比较各组的基因表达中位数，右图展示所选患者中各基因的两两相关性。图旁的下载按钮可保存 PNG，也可将两个矩阵一起导出为 CSV。

![左图为分子亚型表达中位数，右图为基因相关矩阵](images/gene-panel.webp)

在 **Database → Field guide** 可查字段含义和缺失情况。表格最多同时展示 30 列，下载完整队列或筛选队列时均保留 693 列。

## 试一次预测

进入 **Predict → Upload CSV**，点击 **Load example**，再点 **Run batch prediction**。前五行为 Positive，后五行为 Negative。第一行分数约为 0.999706，第六行约为 0.008126。十行的 `n_imputed` 都是 0，说明没有填补缺失值。

[示例输入](https://github.com/mumuzishuo/bio215/raw/main/downloads/example_input.csv) · [预期输出](https://github.com/mumuzishuo/bio215/raw/main/downloads/example_predictions.csv) · [字段与取值范围](https://github.com/mumuzishuo/bio215/raw/main/downloads/input_schema.csv)

这十行取自训练集，用于检查软件能否正常运行。评估模型请看 **Model** 页的 381 例留出测试结果。需要逐个输入时可改用 **Manual entry**。更改输入后需重新预测。

## 在 RStudio 安装 R 包

下载 [metabricER 0.1.0 安装包](https://github.com/mumuzishuo/bio215/raw/main/downloads/metabricER_0.1.0.tar.gz)，**保留 .tar.gz 原文件，不要解压**。使用 R 4.1 或更新版本。在 Console 运行第一行，在弹窗中选择安装包，安装完成后执行其余代码。

```r
install.packages(file.choose(), repos = NULL, type = "source")
library(metabricER)
packageVersion("metabricER")
predict_er(example_er(), type = "both")
```

版本应为 `0.1.0`。以后重新打开 RStudio 时只需加载 `library(metabricER)`。用 `er_gene_schema()` 查看输入字段，用 `er_model_info()` 查看模型版本和阈值。

### 批量读取自己的 CSV

每行一个样本。保留模板的 15 个小写基因列名，列顺序可以调整。网站每次最多接收 10,000 行、20 MB 的逗号分隔文件。请勿向公开网站上传含身份信息或未经授权的数据。

```r
library(metabricER)
x <- read.csv(file.choose(), check.names = FALSE)
stopifnot(all(er_gene_schema()$feature %in% names(x)))
out <- predict_er(x, type = "both")
ids <- intersect(c("sample_id", "patient_id"), names(x))
if (length(ids)) out <- cbind(x[ids], out)
write.csv(out, "metabric_predictions.csv", row.names = FALSE)
file.path(getwd(), "metabric_predictions.csv")
```

最后一行会显示保存位置。结果顺序与输入一致。`probability_positive` 为 ER 阳性分数，达到 0.545 时 `predicted_class` 为 Positive。`n_imputed` 记录用训练集基因中位数补过几项。

- 表达值应与 METABRIC 提供的 mRNA z-score 处于相同尺度。请勿直接使用原始计数、TPM，或对每个新批次单独做标准化。
- 少量缺失值可用 `NA` 表示。缺少必需列、重复列名、整行 15 项全缺失、混入文本、`Inf` 或 `NaN` 都可能导致校验失败。
- 结果仅供教学和研究。分数反映模型对已有 ER 标签的预测，不能解释为个人患癌概率或用于临床诊断。

## 在电脑上启动完整网站

1. 下载 [METABRIC Explorer 0.2.1 本地版](https://github.com/mumuzishuo/bio215/raw/main/downloads/METABRIC_Explorer_v0.2.1.zip)，**完整解压 ZIP**，保留文件夹结构。
2. 在 RStudio Console 运行 `source(file.choose())`，选择解压目录内的 `setup.R`。首次运行可能需要联网安装依赖。
3. 浏览器打开本机地址后保持 RStudio 运行，结束时点击 **Stop**。本地使用无需绑定 shinyapps.io 账号。

如果下载出现 404，请先确认登录的 GitHub 账号有仓库权限。没有权限也可直接使用[在线网站](https://mumu123.shinyapps.io/metabric-explorer/)。若安装时提示依赖正在使用，请选择 **Session → Restart R**，再运行安装命令。

[建模步骤](../METABRIC_ER_Model_Build_Guide.md) · [模型评价与局限](MODELLING.md) · [下载与校验](../downloads/README.md)
