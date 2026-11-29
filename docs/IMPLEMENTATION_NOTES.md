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

正式 `paper-v1` 要求47个扫描点，每点200次，共9,400次独立求解。Fig.1–3共用g123，Fig.6–7共用g67。正式结果、实际来源commit、科学验证和已知限制将在运行完成后记录于本节及README。

smoke已显示小视场（2°–16°）在当前2000次迭代上限内没有成功解。因此正式图必须展示失败比例，不能把宽视场的成功曲线外推为已重现论文的小视场平台。

## 数据发布约定

正式图及逐trial/summary表将提交仓库；大体积原始观测保留于运行目录，并记录原始文件哈希及重放命令。若提供归档下载，只记录实际可获得的位置。单独使用种子重跑不等同于原始输入字节已经归档交付。
