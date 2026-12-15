# BIO215 交付检查

## 软件

| 模块 | 查看或运行 | 提交前应看到的结果 |
| --- | --- | --- |
| 机器学习 | [方法与图表](MODELLING.md) · [修订的 PR 区间](../validation/pr_intervals.csv) | 开发集 1,523 例，测试集 381 例，阈值 0.545，369 例分类正确。报告解释 ROC、PR、排列重要性、全局与局部 SHAP，并区分内部验证和外部验证。 |
| Shiny | [线上版](https://mumu123.shinyapps.io/metabric-explorer/) · [操作指南](QUICKSTART.zh-CN.md) | 用其他电脑或无痕窗口打开。检查 693 列全量导出、445 例 ER 阴性筛选、图表联动、手动和 CSV 两种预测，以及结果下载。 |
| R 包 | [安装与预测](../README.Rmd) · [验收指南](VALIDATION.md) | 用无仓库权限的干净环境进行下述安装。默认输出字符型分类标签。手册、示例、联系方式及许可齐全。 |

**公开访问仍需完成。** 仓库按小组当前决定暂时私有。提交前需经仓库所有者同意公开，并让未加入仓库的组员在未登录 GitHub、未配置访问令牌的环境中检查首页、下载安装和以下命令。GitHub 与 shinyapps.io 均须持续可访问至学期末，至少到 2027 年 1 月 15 日。不要删除网站页脚正在引用的开发分支，直至在线版本更新链接。

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("mumuzishuo/bio215", subdir = "metabricER",
                        upgrade = "never", force = TRUE)
library(metabricER)
stopifnot(identical(predict_er(example_er()), rep(c("Positive", "Negative"), each = 5)))
predict_er(example_er(), type = "both")
```

## 论文与提交

- 每人按实际分工登记姓名、学号和职责，放在论文开头。个人软件占 50%，个人负责的两节论文占 30%，整体项目占 20%。
- **ML** 负责 Materials and Methods、Results。加入工作流程图、软件版本、数据划分、训练和阈值选择过程。逐图引用并解释结果，保留清晰图例、坐标和图注。
- **Shiny** 负责 Introduction、Website Usage。结合原始数据论文交代生物与计算动机。按操作顺序配带标注的实际界面截图，覆盖筛选、可视化、预测及下载。
- **R package** 负责 Abstract、Discussion and Conclusion。摘要少于 200 词，覆盖研究问题、方法、结果、软件与局限。讨论全队列上游标准化、标签差异、校准及外部验证需求。
- 全文少于 15 页 A4，建议控制在 14 页以内。在摘要或末尾列出 [Kaggle 数据](https://www.kaggle.com/datasets/raghadalharbi/breast-cancer-gene-expression-profiles-metabric)、[Shiny](https://mumu123.shinyapps.io/metabric-explorer/) 和 [GitHub](https://github.com/mumuzishuo/bio215) 链接。核对导出后的超链接。
- 最终报告使用 Word 或 PDF。由一名代表在 2026 年 12 月 18 日 23:59 前提交 `BIO215_GroupXX_Project.zip`，将 XX 替换为正式组号。仓库源码 ZIP 不能代替研究报告。
