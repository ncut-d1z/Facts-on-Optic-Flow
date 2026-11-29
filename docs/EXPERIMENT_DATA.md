# 实验数据与原始输入恢复

正式实验源代码为 `0e99add3815f0d8f64e275db44451e9c614b3832`，构建时工作树干净；协议为 `paper-v1`，种子19870601，每扫描点200次，共9,400次独立求解。图和统计来自真实C++执行。

## 仓库包含的结果

`experiments/results/paper-v1/`包含8份`trials.csv`、8份`summary.csv`、`manifest.ini`和`file_index.csv`。图像及其来源清单位于`docs/figures/`。文件索引记录75,217个源文件的大小与SHA-256。共享的Fig.1–3与Fig.6–7各自对应同一批底层试验，不能重复计入独立样本数。

逐点观测、真值、估计与诊断内容合计1,505,938,629字节，运行目录磁盘占用约1.7 GiB；它们不加入Git历史。仅有仓库统计表不足以重画时通过来源检查。可使用固定协议重新生成，或恢复已经随本次会话提供的原始归档。归档没有设置公共下载地址；其他仓库使用者可以运行README中的复现命令。

## 已交付的原始归档

七个归档均已保存，合计约619 MiB。它们仅包含原始`groups/`子树；不重复保存Git中的源代码和图表。

| 文件 | 内容 | 大小（MiB，约） |
|---|---|---:|
| `optic-flow-paper-v1-raw-g123.tar.gz` | Fig.1–3，共享组g123 | 48.7 |
| `optic-flow-paper-v1-raw-g4.tar.gz` | Fig.4，纯旋转组g4 | 23.5 |
| `optic-flow-paper-v1-raw-g5-small.tar.gz` | Fig.5，N=5至1000的s000–s005 | 50.3 |
| `optic-flow-paper-v1-raw-g5-n3000.tar.gz` | Fig.5，N=3000的s006 | 100.1 |
| `optic-flow-paper-v1-raw-g5-n10000.tar.gz` | Fig.5，N=10000的s007 | 332.1 |
| `optic-flow-paper-v1-raw-g67.tar.gz` | Fig.6–7，共享组g67 | 26.5 |
| `optic-flow-paper-v1-raw-g8.tar.gz` | Fig.8，视场组g8 | 38.0 |

准确字节数与归档校验和见[归档清单](../experiments/archives/paper-v1/manifest.json)和[SHA256SUMS](../experiments/archives/paper-v1/SHA256SUMS)。

## 恢复原始运行目录

将7个归档下载到同一个目录，下面以`/absolute/path/to/archives`为例。以下操作在仓库根目录执行。恢复位置应是新目录；不要覆盖自行修改过的实验。命令块在子shell中启用`set -e`，只有7个归档均通过校验才继续恢复。

```bash
(
set -e
archive_dir=/absolute/path/to/archives
repo_dir="$PWD"
(cd "$archive_dir" && sha256sum --check "$repo_dir/experiments/archives/paper-v1/SHA256SUMS")

mkdir -p results/paper-v1-restored
cp -a experiments/results/paper-v1/. results/paper-v1-restored/
for archive in "$archive_dir"/optic-flow-paper-v1-raw-*.tar.gz; do
  tar -xzf "$archive" -C results/paper-v1-restored
done

/usr/bin/python3 scripts/plot_figures.py \
  --input-dir results/paper-v1-restored \
  --output-dir results/paper-v1-restored-figures --validate
)
```

归档成员保留`groups/g<id>/trials/s<scan>/t<trial>/`相对路径，因此可与仓库的原始统计表合成完整输入目录。每个trial有8个文件，包括观测、真值、估计、指标、状态和末次迭代诊断。

可直接重放某次原始输入，例如：

```bash
./build/fof solve \
  --input results/paper-v1-restored/groups/g123/trials/s004/t000000/observations.csv \
  --model joint --output-dir results/replayed-trial
```

g4需要显式指定`--model rotation-only`。单次命令保存完整迭代轨迹，批量数据只保存末次轨迹，因此不能要求两种运行的`iterations.csv`逐字节相同。

## 可复现范围

固定相同代码、参数与环境时，原始输入和数值结果可重现；运行耗时、时间戳及相关文件哈希自然变化。跨编译器、数学库或Matplotlib版本不承诺二进制逐位相同。`file_index.csv`使用相对路径；图清单中的`input_dir`、`output_dir`绝对路径仅记录原执行环境，恢复时通过相对路径定位文件。

求解器成功计数不代表恢复正确；`record`策略下退出0只表示全部尝试已完整记录。Fig.8的小视场失败及错误驻点详见[验证报告](VALIDATION.md)，不通过补值或修改归档掩盖。

完整归档已经逐文件流式验证：75,200个成员全部匹配运行索引，0重复、0遗漏、0多余、0内容错误。详见[归档验证记录](validation/archive-validation.json)。
