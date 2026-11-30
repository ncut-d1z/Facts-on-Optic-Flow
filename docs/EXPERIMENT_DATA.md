# 实验数据、GitHub下载与恢复

## 1. 全部结果已经发布

公开入口：[paper-v1 全部实验结果与 Fig.8 诊断（2026-11-29）](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/tag/paper-v1-results-2026-11-29)。

Release包含**9个数据归档和1个校验清单**。9个归档合计676,054,740字节（约644.74 MiB）；其中原先会话交付的7个raw归档为649,286,229字节（619.21 MiB）。全部75,200个正式逐例文件都已上传，包含失败结果。大数据使用Release附件，轻量统计、图和文档保留在Git分支，均在同一GitHub仓库下。

正式求解器源码为 `0e99add3815f0d8f64e275db44451e9c614b3832`，构建时工作树干净；协议 `paper-v1`，种子19870601，每扫描点200次，共9,400次独立求解。Release标签指向原表图快照 `d97d4ceea054b0ecc938534320d5b990157933e6`；新增诊断文档位于 `feat/paper-reproduction` 分支及诊断附件。标签的文档提交与正式实验源码版本应分别辨认。

| 下载 | 内容 | 字节数 |
|---|---|---:|
| [optic-flow-paper-v1-raw-g123.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-paper-v1-raw-g123.tar.gz) | Fig.1–3 | 51,023,373 |
| [optic-flow-paper-v1-raw-g4.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-paper-v1-raw-g4.tar.gz) | Fig.4 | 24,657,350 |
| [optic-flow-paper-v1-raw-g5-small.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-paper-v1-raw-g5-small.tar.gz) | Fig.5，N≤1000 | 52,699,555 |
| [optic-flow-paper-v1-raw-g5-n3000.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-paper-v1-raw-g5-n3000.tar.gz) | Fig.5，N=3000 | 104,997,830 |
| [optic-flow-paper-v1-raw-g5-n10000.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-paper-v1-raw-g5-n10000.tar.gz) | Fig.5，N=10000 | 348,191,759 |
| [optic-flow-paper-v1-raw-g67.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-paper-v1-raw-g67.tar.gz) | Fig.6–7 | 27,826,502 |
| [optic-flow-paper-v1-raw-g8.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-paper-v1-raw-g8.tar.gz) | Fig.8全部2,000次原始试验 | 39,889,860 |
| [optic-flow-paper-v1-tables-and-figures.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-paper-v1-tables-and-figures.tar.gz) | 正式表图、来源索引及原验证报告的历史快照 | 8,129,091 |
| [optic-flow-fig8-diagnostics-20261129.tar.gz](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/optic-flow-fig8-diagnostics-20261129.tar.gz) | 2,000次全量预算对照、54次病例实验、数学诊断、代码和图 | 18,639,420 |
| [SHA256SUMS](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/download/paper-v1-results-2026-11-29/SHA256SUMS) | 9个数据归档的SHA-256清单 | 944 |

全部9个归档的GitHub服务端摘要均与本地一致。附件ID、URL、准确大小和摘要见[github-release.json](../experiments/archives/paper-v1/github-release.json)；全Release归档校验和见[RELEASE_SHA256SUMS](../experiments/archives/paper-v1/RELEASE_SHA256SUMS)。原7包专用的[SHA256SUMS](../experiments/archives/paper-v1/SHA256SUMS)及[manifest.json](../experiments/archives/paper-v1/manifest.json)保留不变。

补充归档的12,379个普通成员已独立流式检查，预算对照和病例发布索引均无遗漏或内容差异。另一次无认证HTTP请求成功下载公开`SHA256SUMS`，与本地944字节逐字节相同。验证范围与记录见[发布完整性验证](validation/fig8-publication-validation.json)；没有另行重新下载全部大型附件。

## 2. 下载与校验

可直接点击上表链接；也可从仓库根目录用Python标准库下载全部10个附件，无须增加第三方库：

```bash
python3 - <<'PY'
from pathlib import Path
import hashlib
import json
import urllib.request

manifest = json.loads(Path("experiments/archives/paper-v1/github-release.json").read_text())
download_dir = Path("downloads/paper-v1-results-2026-11-29")
download_dir.mkdir(parents=True, exist_ok=True)

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

for asset in manifest["assets"]:
    target = download_dir / asset["name"]
    if target.exists():
        if target.stat().st_size != asset["size_bytes"] or sha256(target) != asset["sha256"]:
            raise SystemExit(f"Existing file failed verification: {target}")
        print(f"Verified existing: {target}")
        continue
    partial = target.with_name(target.name + ".part")
    urllib.request.urlretrieve(asset["browser_download_url"], partial)
    if partial.stat().st_size != asset["size_bytes"] or sha256(partial) != asset["sha256"]:
        raise SystemExit(f"Download failed verification: {partial}")
    partial.rename(target)
    print(f"Downloaded and verified: {target}")
PY

(cd downloads/paper-v1-results-2026-11-29 && sha256sum --check SHA256SUMS)
```

## 3. 恢复原正式运行目录

仓库的 `experiments/results/paper-v1/` 包含8份 `trials.csv`、8份 `summary.csv`、运行清单和75,217个源文件的SHA-256索引。Fig.1–3与Fig.6–7各自共享底层试验，不能重复计入独立样本数。仅有轻量表不足以通过完整绘图来源检查，还需恢复7个原始组包。

以下命令在仓库根目录执行，要求目标运行目录尚不存在；7包全部校验通过后才解压：

```bash
(
set -e
archive_dir="$PWD/downloads/paper-v1-results-2026-11-29"
repo_dir="$PWD"
run_dir=results/paper-v1-final
test ! -e "$run_dir"
(cd "$archive_dir" && sha256sum --check "$repo_dir/experiments/archives/paper-v1/SHA256SUMS")

mkdir -p "$run_dir"
cp -a experiments/results/paper-v1/. "$run_dir/"
for archive in "$archive_dir"/optic-flow-paper-v1-raw-*.tar.gz; do
  tar -xzf "$archive" -C "$run_dir"
done

/usr/bin/python3 scripts/plot_figures.py \
  --input-dir "$run_dir" \
  --output-dir results/paper-v1-restored-figures --validate
)
```

7个raw归档保留 `groups/g<id>/trials/s<scan>/t<trial>/` 相对路径，每个trial有8个文件，包括观测、真值、估计、指标、状态和末次迭代诊断。原逐点数据内容合计1,505,938,629字节，运行目录磁盘占用约1.7 GiB。完整归档已流式验证：75,200个成员全部匹配运行索引，0重复、0遗漏、0多余、0内容错误，见[归档验证记录](validation/archive-validation.json)。

单次重放：

```bash
./build/fof solve \
  --input results/paper-v1-final/groups/g123/trials/s004/t000000/observations.csv \
  --model joint --output-dir results/replayed-trial
```

g4需显式指定 `--model rotation-only`。单次solve保存完整迭代轨迹，正式批量数据只保存末次轨迹，因此二者的 `iterations.csv` 不应要求逐字节相同。

表图包是原d97d4ce快照，应解压到独立目录查看，避免覆盖后来更新的说明文档。历史文档的会话交付描述保留当时状态；当前公开下载以本页和Release为准。

## 4. 恢复Fig.8完整诊断

```bash
mkdir -p results/fig8-diagnostics-restored
tar -xzf downloads/paper-v1-results-2026-11-29/optic-flow-fig8-diagnostics-20261129.tar.gz \
  -C results/fig8-diagnostics-restored
```

诊断包使用仓库相对路径，包含：

- `experiments/fig8-diagnostics/budget-audit/`：完整2,000次增大预算重跑输出、配对表、统计、协议、输入哈希、代码和补充图。完整索引覆盖12,019个文件，不包含索引自身和编译后二进制。
- `experiments/fig8-diagnostics/budget-cases/`：54次带噪/无噪声固定病例输出、代码、来源和发布校验索引。
- `experiments/fig8-diagnostics/profile/`：原五个坏解的独立消元和曲率分析、初始化及慢模态数据、C++诊断程序。
- `docs/FIG8_RETROSPECTIVE.md`、`FIG8_MATHEMATICAL_AUDIT.md`、`FIG8_PROTOCOL_AUDIT.md`：反思、数学审查和论文协议核对。

全量诊断以相对路径和SHA-256引用正式g8包中的原观测与真值，不重复保存。重放命令见[REPLAY.md](../experiments/fig8-diagnostics/budget-audit/REPLAY.md)；原路径、源版本和构建环境均有记录。Git保留budget-audit的轻量子集，完整 `runs/` 由Release附件提供。

## 5. 解释与复核范围

Fig.8原结果的4°–16°缺口很大程度上来自慢收敛与2,000次预算不足；全量增加预算后完成数由1,040增至1,789，但2°、4°仍有低质量解和散度长尾。原五个2°高残差解有错误局部极小的独立数值证据；新增低相关解不能自动归为同一种机制。详见[反思报告](FIG8_RETROSPECTIVE.md)。原始八图和失败记录保持不变。

固定相同代码、参数与环境时可复核输入和数值结果；耗时与时间戳自然变化，跨编译器、数学库或Matplotlib版本不承诺逐位相同。索引使用相对路径，图清单和命令中的绝对路径仅记录执行环境。

`record`批次退出0表示全部尝试已记录；`Converged`表示满足停止条件，均不等于物理正确、全局最优或“论文八图全部复现通过”。
