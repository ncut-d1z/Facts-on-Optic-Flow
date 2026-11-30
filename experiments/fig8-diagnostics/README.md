# Fig.8 补充诊断数据

本目录保存对原Fig.8失败原因的独立诊断。原正式算法、输入、统计及八幅图保持不变。

结论与解释见[反思报告](../../docs/FIG8_RETROSPECTIVE.md)、[数学诊断](../../docs/FIG8_MATHEMATICAL_AUDIT.md)和[原文协议审查](../../docs/FIG8_PROTOCOL_AUDIT.md)。完整数据发布在[GitHub Release](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/tag/paper-v1-results-2026-11-29)。

| 目录 | 内容 | 仓库与Release |
|---|---|---|
| [budget-audit](budget-audit/README.md) | 原2,000个Fig.8输入，统一从原初值重跑至200,000上限；配对表、汇总、质量诊断、图与代码 | Git保留轻量结果和索引；Release另包含全部2,000次逐例输出 |
| [budget-cases](budget-cases/README.md) | 4°/8°/16°各3个固定病例，3种预算×带噪/无噪声，共54次 | 全部结果及代码均纳入Git和Release |
| [profile](profile/) | 独立SVD消元、球面曲率、初始化和固定方向慢模态诊断 | 全部CSV及C++诊断代码均纳入Git和Release |

## 下载和校验

下载 `optic-flow-fig8-diagnostics-20261129.tar.gz` 和同一Release的 `SHA256SUMS`。该归档使用仓库相对路径，包含本目录的完整数据及三份反思/审查报告；不含作者PDF。解压到独立目录即可浏览全部结果。若需要重跑，另下载原始Fig.8的 `optic-flow-paper-v1-raw-g8.tar.gz` 及基线表图包，按[数据恢复说明](../../docs/EXPERIMENT_DATA.md)恢复原输入。

```bash
mkdir -p diagnostics-restored
tar -xzf optic-flow-fig8-diagnostics-20261129.tar.gz -C diagnostics-restored
```

`budget-audit/file_index.csv`覆盖完整发布目录的12,019个文件；在仅有Git轻量子集时，其中的`runs/`路径需要从Release补齐。原2,000个输入不重复打包，逐例`input_reference.json`和`inputs.csv`保留相对路径与SHA-256，指向原g8归档。

`budget-cases/diagnostic_index.csv`保留执行现场索引，其中记录了本地编译的driver。编译后二进制未发布，排除项与原哈希见`publication_exclusions.json`；该目录发布内容使用`publication_file_index.csv`校验。所有诊断源码都已提供，未加入新的第三方依赖。

## 复核与重放

全量预算实验的可移植命令见[REPLAY.md](budget-audit/REPLAY.md)。`commands.json`、协议和部分原始脚本保留实际运行时的绝对路径，属于执行来源记录；在另一机器重跑时应使用REPLAY中的路径参数。跨编译器或浮点环境不承诺逐位相同。

`Converged`仅表示满足停止条件。原五个高残差2°结果有错误局部极小的独立数值证据；新增低相关或负近度结果没有被自动归类为相同机制。所有失败、无定义指标和非物理原值均保留。
