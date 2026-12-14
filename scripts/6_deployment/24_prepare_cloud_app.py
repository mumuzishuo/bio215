"""Build a Shiny deployment directory using the package's frozen scoring source.

Usage: python 24_prepare_cloud_app.py PROJECT_DIR NEW_DESTINATION
The canonical app and package are not modified. No account credentials are used.
"""
from pathlib import Path
import hashlib
import json
import shutil
import sys


def prepare(project, destination):
    project, destination = Path(project).resolve(), Path(destination).resolve()
    if destination.exists():
        raise FileExistsError(destination)
    destination.mkdir(parents=True)
    for entry in ('app.R', 'LICENSE', 'COVER.md', 'R', 'www', 'data'):
        source = project / 'shiny' / entry
        if source.is_dir():
            shutil.copytree(source, destination / entry)
        else:
            shutil.copy2(source, destination / entry)
    raw = project / 'data/METABRIC_RNA_Mutation.csv'
    assert hashlib.md5(raw.read_bytes()).hexdigest() == 'c619471beb87af0f9fd4e4a40058654d'
    shutil.copy2(raw, destination / 'data' / raw.name)
    package = project / 'metabricER'
    shutil.copytree(package / 'inst/extdata', destination / 'model')
    (destination / 'model/source').mkdir()
    original = (package / 'R/predict_er.R').read_text()
    (destination / 'model/source/predict_er.R.txt').write_text(original)
    old_path = 'system.file("extdata", name, package = "metabricER", mustWork = TRUE)'
    assert original.count(old_path) == 1
    runtime = original.replace(old_path, 'file.path(.model_dir, name)')
    (destination / 'R/model_runtime.R').write_text(runtime)
    app = (destination / 'app.R').read_text()
    app = app.replace(', "metabricER")', ')', 1)
    anchor = 'app_dir <- normalizePath(getwd(), winslash = "/")'
    assert app.count(anchor) == 1
    app = app.replace(anchor, anchor + '\ner_runtime <- new.env(parent = baseenv())\ner_runtime$.model_dir <- file.path(app_dir, "model")\nsys.source(file.path(app_dir, "R", "model_runtime.R"), envir = er_runtime)')
    app = app.replace('model_info <- metabricER::er_model_info()', 'model_info <- er_runtime$er_model_info()')
    app = app.replace('examples <- metabricER::example_er()', 'examples <- er_runtime$example_er()')
    (destination / 'app.R').write_text(app)
    helper = destination / 'R/data_helpers.R'
    helper.write_text(helper.read_text().replace('metabricER::', 'er_runtime$'))
    provenance = {
        'model_id': 'metabric-er-enet-1.0.0',
        'package_version': '0.1.0',
        'source_sha256': hashlib.sha256(original.encode()).hexdigest(),
        'resource_locator_change': 'Use bundled model directory instead of installed package extdata',
        'prediction_code': 'Copied from metabricER/R/predict_er.R, otherwise unchanged',
        'model_sha256': hashlib.sha256((destination / 'model/er_model_bundle.rds').read_bytes()).hexdigest(),
    }
    (destination / 'model/PROVENANCE.json').write_text(json.dumps(provenance, indent=2) + '\n')
    (destination / 'deploy.R').write_text('''# In RStudio run source(file.choose()) and choose this file.
script <- tryCatch(sys.frame(1L)$ofile, error = function(e) NULL)
if (is.null(script)) stop("Run source(file.choose()) and choose deploy.R.")
cloud_dir <- dirname(normalizePath(script, winslash = "/", mustWork = TRUE))
if (!requireNamespace("rsconnect", quietly = TRUE)) stop("Install rsconnect first.")
accounts <- rsconnect::accounts(server = "shinyapps.io")
if (!"mumu123" %in% accounts$name) stop("Connect the mumu123 shinyapps.io account first.")
needed <- c("shiny", "bslib", "DT", "plotly")
if (!all(vapply(needed, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1)))) {
  stop("Install shiny, bslib, DT and plotly first.")
}
# This file is intentionally excluded from the uploaded app.
app_files <- c("app.R", "LICENSE", "COVER.md", unlist(lapply(c("R", "www", "data", "model"),
  function(d) file.path(d, list.files(file.path(cloud_dir, d), recursive = TRUE)))))
options(repos = c(CRAN = "https://cloud.r-project.org"))
rsconnect::deployApp(appDir = cloud_dir, appFiles = app_files,
  appName = "metabric-explorer", appTitle = "METABRIC Explorer",
  account = "mumu123", server = "shinyapps.io", appMode = "shiny",
  launch.browser = TRUE)
''')
    (destination / 'README.md').write_text('''# METABRIC Explorer 0.2.1 cloud deployment

This directory contains the same evaluated model and scoring functions as metabricER 0.1.0. Only the model resource path is adapted. The original source is retained in model/source, with hashes in model/PROVENANCE.json. The cloud app uses CRAN dependencies and does not require the private GitHub repository or a locally installed metabricER package.

在 RStudio 运行 source(file.choose())，选择本文件夹中的 deploy.R。该操作会将网站和公开 METABRIC 数据上传至 mumu123 的 shinyapps.io 账号，应用名为 metabric-explorer。部署成功后会打开网站。网站公开可访问。若账号中已有同名应用，该命令会更新它。m6A 网站使用不同的应用名，不受影响。

不要选择旧版 setup.R。不要把 Token 或 Secret 写入此目录。发布脚本不包含账号凭证，使用本机已登记的账号。

仅本地预览时运行 shiny::runApp("本文件夹路径")。本文件夹保留 MIT 许可。图表、字号和模型均沿用本地 0.2.1 版本。

云端构建和实际网址仍需在你的电脑执行 deploy.R 后确认。Linux 本地验证不能替代真实云端部署。
''')
    print(destination)


if __name__ == '__main__':
    prepare(*sys.argv[1:])
