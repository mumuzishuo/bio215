# Shiny 本地网站验证（2026-12-14）

本地版 METABRIC Explorer 已完成，尚未部署 shinyapps.io。网站统一调用
`metabricER::predict_er()`，使用模型 `metabric-er-enet-1.0.0`、阈值 0.545；没有重训或改变原模型。

## 已运行的检查

| 检查 | 实际结果 |
| --- | --- |
| 完整数据 | 1,904 患者、693 列，MD5 `c619471beb87af0f9fd4e4a40058654d` |
| 字段指南 | 31 临床、489 mRNA、173 mutation 字段均有说明、类型及缺失统计；15 个模型输入有标记 |
| 队列筛选 | ER+ 1,459、ER− 445；cohort 1–5 分别 481 / 286 / 734 / 236 / 167；空选择、ID 和临床搜索均通过 |
| 下载 | 浏览器完整下载与源文件逐字节一致；筛选下载的患者 ID 与筛选结果一致且保留全部 693 列；字段指南可下载 |
| 图表 | Overview 两图、Visualise 分布/散点、Model ROC/混淆矩阵均实际渲染 |
| 批量预测 | 浏览器上传 381 行并下载结果，与包的参照概率最大差异 0，所有类别一致 |
| 手动预测 | ER− 示例正确；单基因空白按训练中位数填补，输出 n_imputed = 1；结果可下载 |
| 输入变化 | 新上传文件及修改手填值均清除旧结果；缺少必需基因或空 CSV 触发清晰错误 |
| 桌面与手机 | Chromium 156.0.8078.79，1440 × 1000 和 390 × 844；手机导航及手填页没有横向溢出 |
| 浏览器资源 | 最终检查无 JavaScript 错误，无 HTTP 失败 |
| 独立文件夹启动 | 实际 source(setup.R) 启动成功，下载网页模板并重新上传，10 行得到五个 Positive / 五个 Negative，均无填补 |

R 后端记录见 [shiny_local_checks.txt](../validation/shiny_local_checks.txt)，浏览器记录见
[shiny_browser_checks.json](../validation/shiny_browser_checks.json)，独立目录启动记录见
[shiny_bundle_checks.json](../validation/shiny_bundle_checks.json)。

后端检查可从仓库根目录复现：

```r
source("shiny/tests/test_app.R")
```

## 环境及范围

运行环境为 Linux / R 4.5.0，Shiny 1.10.0、bslib 0.9.0、DT 0.33、plotly 4.10.4、
metabricER 0.1.0。测试主机使用提取的 Debian 软件包，并补齐其前端资源路径；这些主机资源修复
未加入网站代码。交付文件夹含标准 R/Shiny 代码、原始 CSV 和 metabricER 源码安装包，
不含测试主机运行时或浏览器。

用户截图已确认 Windows R 4.6 的 R 包源码安装成功、10 个示例正常预测。本记录不将该截图
视为 Windows 网站验收，也不将本地浏览器检查视为 shinyapps.io 线上验收。首次自动安装依赖
需要用户电脑可访问 CRAN；本次独立启动检查使用已安装的依赖。

## 界面修正

浏览器检查发现 DT 表格默认填充布局会遮挡结果下载按钮，四处表格输出已设置 fill = FALSE。
批量结果现在位于 Upload CSV 页内；手填页保持独立。图例放到图表上方，避免手机端与轴标题重叠。

字段指南按源文件核对生存编码：overall_survival 的 1 对应 Living、0 对应 deceased。
源文件中的拼写和所有列保持原样；网站只增加解释和显示功能。

## 后续验收

1. 用户在 Windows RStudio 运行解压目录中的 setup.R，并验证完整队列和模板预测。
2. 配置可追溯的 GitHub 包来源，完成 shinyapps.io 部署。
3. 验证公开访问、线上上传/手填/下载、组员跨电脑访问，再完成 Website Usage 截图与报告。

仓库可见性和线上发布状态没有在本阶段改变。
