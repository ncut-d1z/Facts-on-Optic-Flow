# 实现与验证说明

本文记录实际实现，不将设计要求或图片文件存在视为实验验收通过。

## 授权与实现范围

用户已于2026-11-29批准Eigen3并要求开始实现。已建立C++17核心库、`fof` CLI、合成数据/评估/批量实验、Matplotlib绘图、根CMake及针对性测试。源代码只使用Eigen3和C++标准库；Python只直接使用Matplotlib及标准库。

详细数学依据见 [详细设计](DETAILED_DESIGN.md)。主算法仍为 `paper-fixed-point-v1`，未增加阻尼、鲁棒核、多起点或替代优化器。

## 已确定的实现细节

| 项目 | 实际行为 |
|---|---|
| 数值核心 | 稳定全场RMS工作缩放；二阶矩解释初始化；固定点刷新；驻点和参数联合停止 |
| 印刷初始化 | `printed-dyad` 输出 `InitAmbiguous`，不任意选择其重根方向 |
| 迭代上限状态 | 规范输出为 `IterationLimit`，单次CLI退出5；数据读取兼容早期设计称谓 `MaxIterations` |
| 定号 | 仅终端按近度中位数同步翻转平移方向/近度，不读取真值 |
| 纯旋转 | 明确采用零平移先验；无平移或距离估计 |
| 输入输出 | 严格CSV与受限INI；CSV缺失数值为空并带状态；非空输出目录拒绝覆盖 |
| 极端数值 | 保留 `R_work`、`mu_work`；物理量无法表示时记录 `NumericRange` |
| 原始数据目录 | `groups/g<id>/trials/s<scan>/t<trial>/`；每trial整体临时写入、完成后原子改名 |
| 迭代轨迹 | 单次运行完整记录；批量 `final_only`，不保存全部历史轨迹 |
| 配置 | `solve/simulate --config` 接受 `[solver]`；`experiments/paper-v1.ini` 是冻结协议说明，实际通过 `reproduce --preset paper-v1` 选择 |
| 绘图校验 | 从trial重新计算summary、校验共享组及来源，再绘图；不替换/修补实验数据 |
| 相关系数舍入 | 只对64个机器epsilon以内的越界夹回[-100,100]；第一版未额外导出该舍入修正计数 |

## 本地工具链与验证

本地实际环境是Debian13、GNU g++14.2.0、CMake4.3.4、GNU Make4.4.1、Eigen3.4.0、Python3.12.14、Matplotlib3.10.8。目标环境仍为Ubuntu24.04；用户提供的GCC16.2.0尚未在此本地环境实测。

- Release构建成功，CTest的solver、experiments、cli、plotting四组全部通过。
- Debug构建启用AddressSanitizer和UndefinedBehaviorSanitizer，四组CTest全部通过。
- 运行环境的ptrace与LeakSanitizer不兼容；上述Debug测试使用 `ASAN_OPTIONS=detect_leaks=0`，因此不声称通过泄漏检查。
- 真实端到端smoke每扫描点5次，共235次求解，195次成功、40次失败；八图均通过数据一致性检查。它不作为正式200次结果交付。
- 初次smoke发现 `IterationLimit` 未进入非收敛桶，已修正并增加真实批量分类测试。旧数据未被改写；修正版使用新目录重新生成。

GitHub Actions包含Ubuntu24.04构建测试任务；是否实际运行成功需以对应的Actions结果为准，不能仅凭工作流文件存在宣称Ubuntu验证完成。

## 正式实验状态

正式`paper-v1`已完成47个扫描点，每点200次，共9,400次独立求解；其中7,625次达到求解成功状态，1,775次失败（1,768次IterationLimit、7次NearnessUnobservable）。Fig.1–3共用g123，Fig.6–7共用g67，不重复统计这些共享试验。

源码commit为`0e99add3815f0d8f64e275db44451e9c614b3832`，构建时`source_dirty=false`。发布结果位于`experiments/results/paper-v1/`；八幅PNG及八幅SVG位于`docs/figures/`。Fig.1、2、4、5通过预声明斜率检查，Fig.3、6、7、8保留人工审查需求；详见[验证报告](VALIDATION.md)。

Fig.8在4°、8°、16°下各有200次迭代上限，不能重现原图的小视场平台。2°仅5次Converged，且这些解明显非最优、结构错误；数值成功不代表正确恢复。失败、负近度和无效指标未被删除。

[Ubuntu24.04 CI](https://github.com/ncut-d1z/Facts-on-Optic-Flow/actions/runs/46245644037)已实际完成构建和四组测试，使用GCC13.3.0、CMake3.31.6。用户GCC16.2.0仍未实机验证。

## 数据发布约定

正式图及逐trial/summary表已纳入仓库产物；原始trial约1.7 GiB，打包为7个归档发布到[GitHub Release](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/tag/paper-v1-results-2026-11-29)。全部75,200个原始trial文件及失败结果都保留。恢复方式、准确大小和校验和见[实验数据说明](EXPERIMENT_DATA.md)。

## 2026-11-29：Fig.8原因诊断

补充实验没有修改基线求解器或原八图。相同2,000个输入仅提高迭代上限至200,000，完成数由1,040增至1,789；独立SVD消元及球面局部曲率检查支持原来5个2°高残差解位于错误局部极小附近。其余新增低相关解未被自动归为同一种局部盆地。详细证据见[反思报告](FIG8_RETROSPECTIVE.md)与[完整预算对照](../experiments/fig8-diagnostics/budget-audit/README.md)。基线缺少事先预算敏感性和窄视场初始化反例检查，是本次实现与实验设计的不足。
