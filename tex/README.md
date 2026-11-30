# Facts on Optic Flow：原文 LaTeX 重排

[编译后的论文 PDF](output/facts-on-optic-flow.pdf) · [原始扫描 PDF](reference/original.pdf) · [原稿来源记录](reference/manifest.json) · [核验记录](validation/README.md)

本目录以用户提供的 **J. J. Koenderink、Andrea J. van Doorn, “Facts on Optic Flow”, Biological Cybernetics 56, 247–254 (1987)** 为唯一转录依据。正文、公式、图注、参考文献均按扫描页转录为可编辑 LaTeX；图 1–8 与期刊标识使用原扫描裁切图。没有以仓库的算法实现、后续数学分析或重新生成的实验图替换原论文内容。

保留原稿的八页、页面尺寸、双栏结构、印刷页码 247–254、段落分行、章节顺序、公式布局、八幅原图和图注。没有增补公式编号、纠错脚注或论文内容。各页使用以 PDF 点（bp）为单位的显式位置；原稿分行由 `\jline`（两端对齐）和 `\lline`（段末或原稿右侧不对齐行）固定。

## 编译

要求 Python 3、XeLaTeX，以及 TeX Live 或 MiKTeX 中的 `geometry`、`graphicx`、`amsmath`、`fontspec`、`unicode-math`、`eso-pic` 和 Latin Modern Math。Times 风格的 Nimbus Roman 四种 OpenType 字体随本目录保存，避免系统字体回退改变排版。

在仓库根目录执行：

```bash
python3 tex/build.py
```

Windows PowerShell 使用：

```powershell
python .\tex\build.py
```

也可以在 `tex/` 中直接运行：

```bash
xelatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=output facts-on-optic-flow.tex
```

产物为 `tex/output/facts-on-optic-flow.pdf`。构建脚本明确调用 `xelatex`；先在临时目录编译，成功且没有缺字、字体回退或越界诊断后才替换产物。辅助文件不进入版本控制。脚本也能处理已安装 TeX Live 文件但缺少缓存与预生成格式的精简 Debian 环境，缓存仅写入本目录的 `.build/`。

## 文件组织

| 路径 | 用途 |
|---|---|
| `facts-on-optic-flow.tex` | XeLaTeX 入口、字体与原稿页面定位宏 |
| `pages/page-01.tex`–`page-08.tex` | 八页正文、原生数学公式、图注与参考文献 |
| `assets/fig-01.png`–`fig-08.png` | 原扫描的八幅图，无损裁切，未重画 |
| `assets/journal-logo.png` | 第一页原刊物标识 |
| `fonts/` | 未修改的 Nimbus Roman 字体及其许可 |
| `reference/original.pdf` | 用户提供的原始 PDF，逐字节保留，供直接对照与默认完整核验 |
| `reference/manifest.json` | 原稿文件名、来源、尺寸与 SHA-256 |
| `output/facts-on-optic-flow.pdf` | 已编译产物 |
| `validation/`、`scripts/verify.py` | 图像裁切坐标、核验记录和可重复检查 |

## 原文保留规则

扫描图像优先于其 OCR 层。OCR 中的 `Doom`、`foUowing` 等误识别按可见印刷文字转录；这不改变原论文。原印刷内容中疑似有误的公式、用词和数值保持原样。例如，第 249 页初始化式仍是两个均值的并矢积，第 250 页仍保留 `radial per second` 和 `not small (say less than one tenth)`，第 252 页仍保留 `veridity`，第 254 页参考文献仍保留 `B208:385–387`。

原文件是扫描图像，不能从中恢复原排字机的字库。重排采用 Times 风格的字体和原位置、原分行；字符轮廓、扫描墨迹与噪点不与原扫描逐像素相同。八幅图保持原始像素；原始扫描 PDF 保存在 `reference/original.pdf`，并记录来源和 SHA-256，供直接对照。这一区别不作为修改原文或调整论文论述的理由。

需要再次核验时，安装 PyMuPDF 与 Pillow 后运行：

```bash
python3 tex/scripts/verify.py
```

无参数运行默认使用仓库内的 `reference/original.pdf`，完整复核原稿哈希和八幅图的原始裁切像素。也可通过参数指定另一份本地原稿：

```bash
python3 tex/scripts/verify.py --source-pdf /path/to/original.pdf
```

该检查覆盖页数、页面尺寸、可提取文本、原稿哈希、图像裁切像素、图像位置与编译诊断。编译诊断优先读取本地 `output/build-console.txt`；新检出目录没有该辅助文件时，使用已提交的 `validation/xelatex-build.txt`。全文和公式的正确转录仍须结合原扫描页进行视觉核对。
