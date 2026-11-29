# Facts on Optic Flow

用 **C++17、Eigen3 和命令行接口**实现 Koenderink 与 van Doorn 的瞬时球面光流估计模型，以 **Python + matplotlib** 绘制对应论文 Fig. 1–8 的实验结果。

已完成 47 个扫描点、每点 200 次的正式实验与八图绘制。Fig. 1、2、4 的低噪声线性趋势，以及 Fig. 5 的运动误差约按 $N^{-1/2}$ 下降的趋势得到数值支持。强旋转与小视场下存在较多不收敛和错误驻点，**Fig. 8 的原图形态尚未完整复现**。全部尝试、失败分类和指标有效数均保留；八张图片不表示八项科学复现验收全部通过。

**2026-11-29 补充：** [全部实验结果的 GitHub Release](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/tag/paper-v1-results-2026-11-29)包含7个正式原始数据包、表图快照、完整Fig.8诊断包及SHA-256校验清单。对相同2,000个Fig.8输入仅增加迭代预算，达到停止条件的数量由1,040增至1,789；原来的5个2°坏解则有错误局部极小的独立数值证据。详见[失败原因反思](docs/FIG8_RETROSPECTIVE.md)。原始八图和失败数据保持不变。

论文：J. J. Koenderink, Andrea J. van Doorn. **Facts on Optic Flow**. *Biological Cybernetics*, 56, 247–254 (1987). [DOI: 10.1007/BF00365219](https://doi.org/10.1007/BF00365219)。

## 1. 实现范围与状态

程序接受单位视线及其瞬时球面光流，估计平移方向、角速度和逐点约化近度。也可给出合成场景、运动和噪声参数，运行同一求解器并输出真值对照。

| 功能 | 接口 |
|---|---|
| 球面光流联合估计 | `fof solve --model joint` |
| 已知平移为零的纯旋转估计 | `fof solve --model rotation-only` |
| 合成数据、求解及真值评估 | `fof simulate` |
| Fig. 1–8 冻结实验 | `fof reproduce --preset paper-v1` |
| 八图、来源哈希和汇总核验 | `scripts/plot_figures.py` |
| 数学、CLI、实验与绘图检查 | CTest；Python 验证使用标准库 |

输入不是图像或像素位移。项目不包含光流检测、视频特征跟踪、ROS、视觉里程计或轨迹积分。输出的旋转是瞬时角速度向量，不是有限帧间旋转矩阵。

设计资料：[需求分析](docs/REQUIREMENTS.md)、[概要设计](docs/ARCHITECTURE.md)、[详细设计](docs/DETAILED_DESIGN.md)、[冻结实验参数](experiments/paper-v1.ini)。设计文档保留了设计阶段背景；本 README 与运行清单记录当前实现和实际验证状态。

## 2. 环境、依赖与构建

### 2.1 目标与实际验证环境

| 项目 | 要求/用户目标 | 本次本地正式实验 | Ubuntu CI |
|---|---|---|---|
| 操作系统 | Ubuntu 24.04 | Debian 13，Linux x86_64 | Ubuntu 24.04.5 |
| C++ | C++17，`double` | C++17，Release | C++17，Release |
| 编译器 | GCC 的 `g++`；用户环境 GCC 16.2.0 | GNU 14.2.0 | GNU 13.3.0 |
| CMake | ≥3.28；用户环境 4.3.4 | 4.3.4 | 3.31.6 |
| 构建器 | GNU Make；用户环境 4.4.1 | 4.4.1 | 4.3 |
| 绘图 | Python 3.9+、matplotlib | Python 3.12.14、matplotlib 3.10.8 | Python 3.12.3、matplotlib 3.6.3 |
| 验证范围 | 目标工具链构建与运行 | 正式 200 次/点实验 | 构建及 4/4 CTest 通过 |

Ubuntu CI 已通过：[运行 46245644037](https://github.com/ncut-d1z/Facts-on-Optic-Flow/actions/runs/46245644037)，对应源码提交 `0e99add3815f0d8f64e275db44451e9c614b3832`。工作流见 [.github/workflows/build.yml](.github/workflows/build.yml)。

**用户的 GCC 16.2.0 尚未实机验证。** Ubuntu CI 验证的是其日志所列的 GCC 13.3.0；正式图来自本地 GCC 14.2.0 运行，不能混为同一环境。

### 2.2 Ubuntu 24.04 安装

项目直接使用的第三方依赖是 **Eigen3 ≥3.4** 和 **matplotlib**。C++ 的 CLI、CSV/INI 读写与测试不依赖其他解析器或测试框架；Python 不直接调用 NumPy、pandas 或 SciPy。matplotlib 自身会带有运行依赖。

```bash
sudo apt-get update
sudo apt-get install -y --no-install-recommends \
  build-essential cmake make git \
  libeigen3-dev python3 python3-matplotlib

cmake --version
g++ --version
make --version
/usr/bin/python3 -c "import matplotlib; print(matplotlib.__version__)"
```

已经安装自选 GCC/CMake 的用户可使用现有工具链；先核对 `g++`，不要只查看 `gcc`。CMake 从本地查找 Eigen，不自动下载依赖。

### 2.3 从仓库根目录构建

当前实现位于 `feat/paper-reproduction` 分支，审阅入口为 [PR #1](https://github.com/ncut-d1z/Facts-on-Optic-Flow/pull/1)。首次获取：

```bash
git clone --branch feat/paper-reproduction https://github.com/ncut-d1z/Facts-on-Optic-Flow.git
cd Facts-on-Optic-Flow
```

```bash
cmake -S . -B build -G "Unix Makefiles" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER=g++ \
  -DPython3_EXECUTABLE=/usr/bin/python3

cmake --build build --parallel
ctest --test-dir build --output-on-failure

./build/fof --version
./build/fof --help
```

使用虚拟环境时，将 `Python3_EXECUTABLE` 改为该环境的解释器，并用同一解释器绘图。Python/matplotlib 不可用时，CMake 不会注册绘图测试；检查配置输出，不能把跳过的测试当作通过。

标准实验不使用 `-ffast-math` 或 `-march=native`。独立 Debug 构建可启用 `-DFOF_ENABLE_SANITIZERS=ON`；不要将诊断构建的耗时与 Release 混合。

## 3. 算法、单位与尺度

对于单位视线 $\boldsymbol d_i$，定义

$$
\Pi_i=I-\boldsymbol d_i\boldsymbol d_i^\mathsf T,\qquad
\boldsymbol p_i=-\mu_i\Pi_i\boldsymbol t-\boldsymbol R\times\boldsymbol d_i.
$$

$\boldsymbol t$ 为单位平移方向，$\boldsymbol R$ 为角速度向量，$\mu_i=T/\rho_i$ 为约化近度。联合模式最小化

$$
\frac1N\sum_i
\left\|\boldsymbol p_i+\mu_i\Pi_i\boldsymbol t+
\boldsymbol R\times\boldsymbol d_i\right\|^2,\qquad
\|\boldsymbol t\|=1.
$$

初始化后，依据论文第 249 页的耦合驻点表达式迭代更新平移方向、旋转和约化近度。协议名为 `paper-fixed-point-v1`；联合求解默认上限 2000 次迭代，没有隐藏优化器回退。

| 量 | 单位/语义 |
|---|---|
| `d_x,d_y,d_z` | 无量纲，单位向量 |
| `p_x,p_y,p_z` | 瞬时单位视线导数，`s^-1`，必须切向 |
| `R_x,R_y,R_z` | `rad/s` |
| 平移向量生成参数 | 一致长度单位/秒 |
| 距离生成参数 | 同一长度单位 |
| `mu_est` | 约化近度，`s^-1` |
| `--fov-deg` | 视场完整角直径，单位为度；360° 为整个视球 |
| `--noise-relative 0.05` | 相对噪声 5%，不是 0.05% |

**单目瞬时光流不能分别恢复平移速度模长和绝对距离。** 默认输出 $\mu_i$。指定 `--speed-prior` 后，才以外部速度换算 $\rho_i=T_{\mathrm{prior}}/\widehat\mu_i$，且只对可用的正近度输出标定距离。

平移方向与全部近度同时翻号不改变模型。程序用估计近度中位数选择全局符号，不查阅真值；负近度原值保留，不逐点取绝对值或裁零。

### 3.1 复现中的公开解释

论文未提供作者程序及完整实验设置；`paper-v1` 是公开工程解释下的复现协议：

- **初始化：** 原文印刷式按均值向量外积解读时秩至多为 1。`second-moment` 使用二阶矩解释；`printed-dyad` 为印刷式诊断，返回 `InitAmbiguous`。没有声称查得正式勘误。
- **噪声：** 使用局部二维切向、逐点相对高斯噪声，保留原文无权最小二乘目标。
- **迭代：** 更新顺序、阈值及停止条件是已记录的工程选择，满足停止条件不证明全局最优。
- **Fig. 4：** 使用已知平移为零的 `rotation-only prior`，不据此声称一般联合求解在纯旋转下恢复了平移与深度。
- **指标：** Fig. 4–6 百分比运动误差采用公开的向量误差解释。nearness scatter 是 $\mu_{\mathrm{true}}/\widehat\mu$ 的变异系数，不是相对 RMSE，且不检测共同尺度变化。
- **场景：** 分布、种子、网格及重复次数均已冻结；Fig. 8 的视场中心与平移成 45° 是工程选择。

详细公式和歧义表见[详细设计](docs/DETAILED_DESIGN.md)。

## 4. CLI 使用

所有命令从仓库根目录执行。输出目录必须不存在或为空；重复运行请换目录，程序不会覆盖已有非空结果。

正常运行的标准输出为一行带表头的 CSV 状态摘要；日志和诊断写标准错误。`--help`、`--version` 输出说明文字。

### 4.1 生成观测并求解

```bash
./build/fof simulate \
  --translation 1,0,0 --rotation 0,0,0 \
  --points 100 --distance-min 10 --distance-max 11 \
  --fov-deg 360 --view-center 0,0,1 \
  --noise-relative 0.05 --seed 19870601 \
  --model joint --output-dir results/example
```

`--translation`、`--rotation` 仅用于生成真值，求解器只接收观测。输出包含观测、隔离真值、估计、逐点结果、指标和状态。

纯旋转示例：

```bash
./build/fof simulate \
  --model rotation-only --translation 0,0,0 --rotation 0,0,1 \
  --points 100 --fov-deg 360 \
  --noise-relative 0.05 --seed 19870601 \
  --output-dir results/rotation-example
```

纯旋转模式不输出有物理意义的平移方向或距离。

### 4.2 从已有球面观测求解

```bash
./build/fof solve \
  --input results/example/observations.csv \
  --model joint --init second-moment --max-iterations 2000 \
  --output-dir results/replay
```

输入 CSV 固定如下。这是可检查接口的完整无噪声八点例子，不是正式图数据：

```csv
id,d_x,d_y,d_z,p_x,p_y,p_z
0,0.5773502691896258,0.5773502691896258,0.5773502691896258,-0.06666666666666667,0.03333333333333333,0.03333333333333333
1,0.5773502691896258,0.5773502691896258,-0.5773502691896258,-0.06666666666666667,0.03333333333333333,-0.03333333333333333
2,0.5773502691896258,-0.5773502691896258,0.5773502691896258,-0.06666666666666667,-0.03333333333333333,0.03333333333333333
3,0.5773502691896258,-0.5773502691896258,-0.5773502691896258,-0.06666666666666667,-0.03333333333333333,-0.03333333333333333
4,-0.5773502691896258,0.5773502691896258,0.5773502691896258,-0.06666666666666667,-0.03333333333333333,-0.03333333333333333
5,-0.5773502691896258,0.5773502691896258,-0.5773502691896258,-0.06666666666666667,-0.03333333333333333,0.03333333333333333
6,-0.5773502691896258,-0.5773502691896258,0.5773502691896258,-0.06666666666666667,0.03333333333333333,-0.03333333333333333
7,-0.5773502691896258,-0.5773502691896258,-0.5773502691896258,-0.06666666666666667,0.03333333333333333,0.03333333333333333
```

`id` 必须唯一，所有数值有限；联合模式至少需要 5 点，但点数不能保证几何可辨识。明显违反单位长度或切向约束的输入被拒绝；只允许记录后的舍入量级修正。

有外部速度时：

```bash
./build/fof solve \
  --input results/example/observations.csv \
  --model joint --speed-prior 1.0 \
  --output-dir results/calibrated
```

### 4.3 可选求解配置

```ini
[solver]
model=joint
init=second-moment
max_iterations=2000
stable_iterations=3
objective_tolerance=1e-10
step_tolerance=1e-10
stationarity_tolerance=1e-8
```

保存后使用 `--config your-solver.ini`；显式 CLI 参数优先。未知键、重复键及非法值会报错。`experiments/paper-v1.ini` 是冻结实验的说明清单，**不是** `solve --config` 输入；编辑它不会自动改变程序中的冻结扫描表。

### 4.4 正式八图复现

```bash
./build/fof reproduce \
  --figure all --preset paper-v1 \
  --trials 200 --seed 19870601 \
  --failure-policy record --output-dir results/paper-v1

/usr/bin/python3 scripts/plot_figures.py \
  --input-dir results/paper-v1 \
  --output-dir docs/figures --validate
```

共进行 9400 次独立求解。Fig. 1–3 共享一组观测，Fig. 6–7 共享另一组，不能把八图的 trial 行数相加作为独立试验数。

绘图前必须保留完整运行目录。脚本从 trial 重算统计，验证来源路径与共享数据，生成 PNG、SVG、来源哈希和图清单。默认 300 dpi，使用 `Agg` 后端，不需要桌面或 LaTeX。

单图示例：

```bash
./build/fof reproduce \
  --figure 4 --preset paper-v1 --trials 200 --seed 19870601 \
  --failure-policy record --output-dir results/figure4

/usr/bin/python3 scripts/plot_figures.py \
  --figure 4 --input-dir results/figure4 \
  --output-dir results/figure4-plots --validate
```

快速检查可将 `--trials` 改为 5，使用独立目录，并省略绘图的 `--validate`。图会标记为 smoke/exploratory，不能替代正式实验。`--validate` 包含 200 次样本数检查。

## 5. 输出、状态与退出码

### 5.1 单次输出

| 文件 | 内容 |
|---|---|
| `observations.csv` | 实际单位视线与球面光流 |
| `estimate.csv` | 全局运动估计、求解/定号状态、残差及迭代数 |
| `features.csv` | 逐点约化近度、可选标定距离、预测光流及残差 |
| `status.ini` | 生效参数、阈值、数值诊断、环境及来源 |
| `iterations.csv` | 单次迭代诊断；非迭代模式可仅有表头 |
| `metrics.csv` | 带状态的指标；一般 solve 没有真值时只报可计算诊断 |
| `truth_features.csv`、`truth_motion.ini` | 合成运行真值，求解器不读取 |

无定义数值为空单元格并配状态，不用 `0`、`NaN` 或删行掩盖问题。

`Converged` 只表示满足固定点算法停止条件；`RotationOnlySolved` 表示纯旋转线性问题完成。不能单凭状态名证明恢复正确。`IterationLimit` 表示达到迭代上限；`NearnessUnobservable` 是当前近极点检查拒绝，不等于证明全场没有信息。

`orientation_status` 独立于求解状态。`SignAmbiguous` 时，有向平移及依赖全局符号的近度指标不可用；无向轴或旋转诊断仍可能可用。`NonphysicalRatio` 保留原始非物理值，不取绝对值加入主曲线。

### 5.2 退出码

| C++ 退出码 | 含义 |
|---:|---|
| 0 | 单次完成，或 record 批次完整记录；仍须查看状态和失败数 |
| 2 | 参数、配置或观测格式错误 |
| 3 | 文件读写错误或输出目录非空 |
| 4 | 数值、初始化或几何检查失败 |
| 5 | 单次达到迭代上限 |
| 6 | strict 批次完成但有求解失败 |
| 70 | 未预期异常 |

`record` 和 `strict` 均保留数值失败并继续独立试验；`strict` 在批次结束返回非零。文件或配置错误立即失败。

绘图退出码：`0` 表示绘图/所请求自动检查完成；`2` 为数据校验或绘图错误；`3` 为无法写出目录/清单；`4` 为至少一张所请求图没有有效可绘制数据；`6` 为 `--validate` 中统计检查失败。读取[图清单](docs/figures/figures_manifest.json)区分 `Rendered`、`DiagnosticOnly`、`Passed` 和 `NotRun`。

## 6. 正式实验结果

对应源码提交：[`0e99add3815f0d8f64e275db44451e9c614b3832`](https://github.com/ncut-d1z/Facts-on-Optic-Flow/commit/0e99add3815f0d8f64e275db44451e9c614b3832)。


`paper-v1` 每点 200 次，种子 `19870601`。尝试记录完整，整体状态 `CompletedWithFailures`：

| 组 | 对应图 | 尝试 | 求解器报告完成 | 迭代上限 | 近极点检查失败 |
|---|---|---:|---:|---:|---:|
| g123 | Fig. 1–3 | 2600 | 2427 | 173 | 0 |
| g4 | Fig. 4 | 1800 | 1800 | 0 | 0 |
| g5 | Fig. 5 | 1600 | 1461 | 139 | 0 |
| g67 | Fig. 6–7 | 1400 | 897 | 501 | 2 |
| g8 | Fig. 8 | 2000 | 1040 | 955 | 5 |
| 合计 | 五个独立组 | **9400** | **7625** | **1768** | **7** |

**“求解器报告完成”不是“正确恢复”。** 主线仅汇总求解完成且对应指标有效的试验，在困难条件下有样本选择效应；图下诊断分面以全部尝试为分母显示排除比例。

中心线为 RMS 或均值；阴影是逐次试验的 5%–95% 分位区间，不是中心估计的置信区间。淡色点为有效 trial，极端值没有为贴合论文而裁掉。

自动验证为 `RenderedReviewRequired`：Fig. 1、2、4、5 的预声明斜率与有效比例检查通过，Fig. 3、6、7、8 的定性验收没有被自动判为通过。

### Fig. 1：拟合残差与扰动

![Fig. 1：拟合残差与光流扰动](docs/figures/fig01.png)

纯平移、100 点、距离 10–11、全视球。低噪声 $\alpha\in[10^{-4},10^{-2}]$ 区间的对数斜率为 **0.99906**。归一化拟合 RMS 为输入扰动的 **0.688–0.697 倍**，接近论文约 $1/\sqrt2$ 的关系。低拟合残差不等于同等精度的参数或距离估计。

### Fig. 2：平移方向角误差

![Fig. 2：平移方向 RMS 角误差](docs/figures/fig02.png)

与 Fig. 1 共享数据。低噪声斜率 **0.98574**；噪声 0.1%、1%、10% 时方向 RMS 角误差约 **0.00663°、0.0653°、0.638°**。纵轴为度，不与 Fig. 5、6 的向量百分比误差混用。

### Fig. 3：近度相关与扰动

![Fig. 3：近度相关随扰动变化](docs/figures/fig03.png)

噪声 1%、3%、10%、30%、100% 时，可用估计的平均近度相关约为 **96.03%、76.82%、32.97%、11.46%、3.97%**。更高噪声下相关接近零，并出现较多不收敛；负相关保留。图注的 depth correlation 按论文近度变量计算。

### Fig. 4：已知纯旋转模型

![Fig. 4：纯旋转向量相对 RMS 误差](docs/figures/fig04.png)

采用明确的 **rotation-only prior**、$R=(0,0,1)$ rad/s、100 点和全视球。1800 次线性求解完成，低噪声斜率 **0.99057**。1%、10%、100% 输入噪声对应旋转向量相对 RMS 误差约 **0.1194%、1.1658%、12.1267%**。不评价平移或深度。

### Fig. 5：点数与估计精度

![Fig. 5：点数对运动误差与近度散布的影响](docs/figures/fig05.png)

$N\ge100$ 区间，旋转和平移向量 RMS 误差对 $N$ 的斜率分别为 **−0.50028、−0.49452**，支持约 $N^{-1/2}$ 的规律。

近度 scatter 没有同样下降：其中位数约 **4.25%–4.82%**，均值在大点数时约 **9.73%–10.21%**，受少数近零估计造成的大比值影响。没有完整重现平滑 5% 均值平台；长尾值保留。`N=5` 仅 66/200 次满足停止条件。

### Fig. 6：旋转增强对平移的影响

![Fig. 6：旋转模长与平移向量 RMS 误差](docs/figures/fig06.png)

旋转从 0.01 增至 0.03、0.1、1 rad/s 时，可用估计的平移向量 RMS 误差从 **1.11%** 增至 **36.44%、54.46%、116.20%**，对应求解完成数 **200、84、64、64/200**。大误差与不收敛同时增加，主线不是全部输入的无条件精度。

### Fig. 7：旋转增强对结构的影响

![Fig. 7：旋转模长与近度相关](docs/figures/fig07.png)

与 Fig. 6 共享数据。0.01、0.03、0.1、1 rad/s 时，可用估计的平均近度相关约 **99.69%、90.64%、79.99%、10.16%**。图中 $\psi=1$ 使用工程参考距离 $\sqrt{1000}$，不是作者公开的代表距离算法或普适阈值。

### Fig. 8：视场限制与当前固定点法的局限

![Fig. 8：视场宽度、近度散布及相关](docs/figures/fig08.png)

本次**尚未完整复现**论文中小视场 scatter 约 60% 平台且相关性接近 100% 的图形：

| 视场完整直径 | 求解器报告完成/200 | 有效 scatter 数 | scatter 均值 % | 有效相关数 | 相关均值 % |
|---:|---:|---:|---:|---:|---:|
| 2° | 5 | 3 | 894.529 | 5 | −7.281 |
| 4° | 0 | 0 | 无定义 | 0 | 无定义 |
| 8° | 0 | 0 | 无定义 | 0 | 无定义 |
| 16° | 0 | 0 | 无定义 | 0 | 无定义 |
| 32° | 42 | 42 | 6.639 | 42 | 99.820 |
| 64° | 200 | 200 | 4.311 | 200 | 99.810 |
| 128° | 197 | 196 | 8.056 | 197 | 99.741 |
| 180° | 196 | 196 | 6.969 | 196 | 99.760 |
| 256° | 200 | 200 | 4.328 | 200 | 99.756 |
| 360° | 200 | 200 | 4.436 | 200 | 99.746 |

4°–16° 主曲线保留缺口，诊断条为全部失败。32° 的高相关只来自 42 个满足停止条件的样本，不能声称整体可靠。

2° 的五个 `Converged` 均不是正确恢复：其归一化拟合 RMS 约 **30.23%–42.73%**，输入扰动仅 **4.61%–5.34%**；真实参数已能给出更低残差，故这些解不是全局最小二乘解。此处暴露了错误驻点及迭代上限问题，不能把所有失败归因于光流信息本身不存在。

为保留最高约 1423% 的有效 scatter，图中百分比范围扩大，相关性与宽视场细节被压缩；上表给出数值。相关系数本身仍在 −100%–100% 内。两个负平均比值的非物理 scatter 已保存并从主线排除，没有取绝对值。

### Fig. 8 补充诊断：预算、初始化与选择效应

独立协议 `fig8-budget-audit-v1` 对原Fig.8全部2,000个输入从相同初值重跑，仅将上限由2,000增至200,000，其余算法、噪声与容差不变。数值完成率由52.00%增至89.45%；仍有195个迭代超限及16个近度更新不可观测。

| 完整视场直径 | 原上限2,000完成/200 | 新上限200,000完成/200 | 新相关均值 % | 新scatter有效数/200 | 新scatter均值 % |
|---:|---:|---:|---:|---:|---:|
| 2° | 5 | 92 | 74.466 | 68 | 1063.801 |
| 4° | 0 | 121 | 94.867 | 113 | 177.388 |
| 8° | 0 | 183 | 99.823 | 180 | 18.726 |
| 16° | 0 | 200 | 99.816 | 200 | 9.269 |
| 32° | 42 | 200 | 99.811 | 200 | 5.686 |

相关和scatter仍只汇总数值完成且对应指标有效的试验，不能解释成全部输入的无条件精度。8°及以上的高近度相关得到更充分呈现，但2°、4°仍有低质量解与散度长尾，**增加预算没有完成原论文Fig.8的完整复现**。

此次诊断修正了对失败的解释：大量缺点来自慢收敛与不足的迭代预算；原来的5个2°高残差解则位于错误局部极小附近，所用二阶矩初始化在这些样本中明显偏向视场中心。此前没有先做预算敏感性与窄视场初始化反例检查，是本项目实验设计的不足。数值停止、拟合目标、物理正确性及全局最优性必须分别判断。

[补充对比图与完整统计](experiments/fig8-diagnostics/budget-audit/README.md) · [反思报告](docs/FIG8_RETROSPECTIVE.md) · [数学诊断](docs/FIG8_MATHEMATICAL_AUDIT.md) · [原文协议审查](docs/FIG8_PROTOCOL_AUDIT.md)。54次固定病例对照和全量2,000次逐例输出均随Release发布；没有用它们替换原始主图。

## 7. 数据、可复现性与来源

### 7.1 仓库内结果快照

| 图 | 逐次试验 | 汇总 |
|---|---|---|
| Fig. 1 | [trials.csv](experiments/results/paper-v1/fig01/trials.csv) | [summary.csv](experiments/results/paper-v1/fig01/summary.csv) |
| Fig. 2 | [trials.csv](experiments/results/paper-v1/fig02/trials.csv) | [summary.csv](experiments/results/paper-v1/fig02/summary.csv) |
| Fig. 3 | [trials.csv](experiments/results/paper-v1/fig03/trials.csv) | [summary.csv](experiments/results/paper-v1/fig03/summary.csv) |
| Fig. 4 | [trials.csv](experiments/results/paper-v1/fig04/trials.csv) | [summary.csv](experiments/results/paper-v1/fig04/summary.csv) |
| Fig. 5 | [trials.csv](experiments/results/paper-v1/fig05/trials.csv) | [summary.csv](experiments/results/paper-v1/fig05/summary.csv) |
| Fig. 6 | [trials.csv](experiments/results/paper-v1/fig06/trials.csv) | [summary.csv](experiments/results/paper-v1/fig06/summary.csv) |
| Fig. 7 | [trials.csv](experiments/results/paper-v1/fig07/trials.csv) | [summary.csv](experiments/results/paper-v1/fig07/summary.csv) |
| Fig. 8 | [trials.csv](experiments/results/paper-v1/fig08/trials.csv) | [summary.csv](experiments/results/paper-v1/fig08/summary.csv) |

仓库发布轻量 trial/summary 快照、协议和八图。大量逐点观测、真值、估计文件不全部加入 Git。

**仅拉取轻量表不能直接通过完整绘图验证。** 其中原始路径相对原运行根目录；可以先 `fof reproduce` 生成完整本地目录，也可以从[GitHub Release](https://github.com/ncut-d1z/Facts-on-Optic-Flow/releases/tag/paper-v1-results-2026-11-29)下载7个原始trial归档（共619.21 MiB），恢复后交给绘图器。所有75,200个原始trial文件都在这些Release附件中；[实验数据说明](docs/EXPERIMENT_DATA.md)给出下载、校验和恢复命令。

### 7.2 完整本地运行目录

| 路径 | 内容 |
|---|---|
| `results/<run>/manifest.ini` | 源码提交、dirty 标记、环境、参数、随机协议和计数 |
| `results/<run>/groups/g123/` 等 | 共享组，按 scan/trial 保存观测、真值、估计和诊断 |
| `results/<run>/figNN/trials.csv` | 各图视图，包含所有尝试及失败 |
| `results/<run>/figNN/summary.csv` | 每扫描点、每指标统计和有效数 |
| `results/<run>/file_index.csv` | 绘图阶段生成的文件大小与 SHA-256 |
| `docs/figures/figures_manifest.json` | 图像状态、来源、输入/输出哈希和统计检查 |

同一观测 CSV 可重复求解；随机协议固定引擎、种子派生、52 位中点均匀映射及 Box–Muller 变换。不同数学库、编译器和浮点行为可能产生小差异，不承诺跨环境 PNG 或浮点结果逐位相同。

复核时先比较保存的输入、数值容差和状态，再比较统计趋势。不要通过改种子、丢弃失败、裁剪负相关或调整近度符号改善曲线。

## 8. 验证边界与后续工作

逐图统计、失败解释与CI证据见[正式实验验证报告](docs/VALIDATION.md)及[实现说明](docs/IMPLEMENTATION_NOTES.md)。

检查覆盖模型、切向约束、旋转专用求解、近度指标、失败状态、真值隔离、CLI 协议、共享组和汇总重算。`--validate` 的斜率范围是项目预声明工程目标，不是论文定理或信息论下界。

当前主要限制：

1. 原文缺少完整实现细节，本项目公开了初始化修订、迭代顺序、噪声解释及实验补充。
2. 固定点法没有全局收敛保证；`Converged` 可对应错误驻点，没有隐藏优化器替换这条基线。
3. 强旋转和窄视场受算法收敛、病态几何及成功子集统计共同影响。
4. 近度比值 scatter 对近零估计敏感，且不检测共同尺度变化，必须结合其他误差和状态解释。
5. 当前结果不支持“完整复原作者数据”“八图均通过复现”或“达到所有算法的最优统计精度”。

后续改进应采用独立协议版本，保留当前基线及失败证据，再比较初始化、迭代策略和原文缺失参数对 Fig. 8 的影响。
