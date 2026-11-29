# 详细设计：Facts on Optic Flow 算法与 Fig. 1–8 复现

- 文档版本：0.1；日期：2026-11-29。
- 状态：**已批准进入实现的详细设计基线；实际状态见 [实现说明](IMPLEMENTATION_NOTES.md)。**
- 配套文档：[需求分析](REQUIREMENTS.md)、[概要设计](ARCHITECTURE.md)。
- 文中“本轮仅文档”指最初设计阶段；该阶段已结束，下文保留设计规格与历史边界供追溯。
- 用户已批准Eigen3并授权实现；实现使用Eigen3 3.4.0，未新增其他C++第三方库。

## 1. 依据、证据等级与复现口径

[R] 表示用户要求；[P] 表示论文明确给出的内容；[D] 表示本项目制定的工程选择或数学解释；[U] 表示原文没有充分披露。页码使用期刊页码，247–254 对应所给 PDF 的第 1–8 页。

主要来源：[J. J. Koenderink and Andrea J. van Doorn, “Facts on Optic Flow”, Biological Cybernetics 56, 247–254 (1987)](https://doi.org/10.1007/BF00365219)。公式及图注以用户提供的 8 页扫描 PDF 为准，已核对 pp.249–253 的页面图像。该 PDF 的 SHA-256 为 `8f495bf993784edfa1f8ee64c81ca849ce556e0d9cc0c923808a9282ab24373a`；不将原始 PDF 或扫描原图纳入本仓库交付。

`paper-v1` 的含义是“按本文件公开解释和设置运行的论文复现实验协议”，不是作者未公开程序的逐行复制。算法协议单独命名为 `paper-fixed-point-v1`。修改目标函数、初始化解释、噪声模型、指标或采样协议，必须更新对应版本并保留旧结果的版本信息。

### 1.1 必须公开的原文歧义

| 编号 | 原文证据 | 本项目处理 |
|---|---|---|
| U01 初始化 | p.249 印刷式为 $\langle p\times d\rangle\otimes\langle p\times d\rangle$，即均值向量的外积，秩至多为 1 | 主协议采用二阶矩解释 $\langle(p\times d)(p\times d)^\mathsf T\rangle$，明确标为 [D]；另设印刷式诊断选项，不声称查得正式勘误 |
| U02 噪声维度 | p.250 称 Cartesian components 独立 Gaussian，同时使用二维方向/模长不确定性；p.248 要求光流切向 | [D] 采用局部二维切向高斯噪声；不能称世界坐标三个分量独立 |
| U03 scatter | p.251 使用 $\mu/\mu'$ 比值的变异系数；相邻文字称其敏感于绝对距离 | 保留公式。共同缩放 $\mu'=c\mu$ 时该指标为零，因此另报误差与偏差，不能据它判断共同尺度正确 |
| U04 百分比运动误差 | Fig.4、5、6 纵轴为 %，但缺少完整计算式 | [D] 采用旋转向量、单位平移向量的相对 RMS，另报角度与旋转模长误差 |
| U05 拟合残差归一化 | p.249 定义无权原始平方残差，Fig.1 使用 % | 保存原始目标；绘图时以真实无噪声光流的全场 RMS 归一化，[D]，不更改求解目标 |
| U06 经验常数 | p.250 距离相对不确定性约为 $\alpha/\sqrt2$，p.254 写 0.58 倍 | 如实说明差异，不将任一常数设为通用严格验收值 |
| U07 Fig.8 平台 | p.252 正文提到 scatter 到 100%，p.253 图注说明平台约 60% | 不以 100% 或 60% 为硬阈值；报告实际结果、指标定义和差异 |
| U08 实验细节 | 缺少程序、随机种子、完整扫描表、重复次数、分布、迭代顺序及部分视场/运动设置 | 下文逐项冻结 [D]，不反推为作者真实设置 |

## 2. 统一数学模型

### 2.1 坐标、符号与单位

[P, pp.248–249] 所有向量在同一个随观察者运动的右手坐标系中表达。第 $i$ 个静止场景点的位置为 $\boldsymbol Q_i=\rho_i\boldsymbol d_i$。

| 符号/字段 | 定义 | 单位 |
|---|---|---|
| $\boldsymbol d_i$ / `d_x,d_y,d_z` | 单位视线，$\|\boldsymbol d_i\|=1$ | 无量纲 |
| $\boldsymbol p_i$ / `p_x,p_y,p_z` | 瞬时视线导数，$\boldsymbol d_i^\mathsf T\boldsymbol p_i=0$ | $\mathrm{s}^{-1}$ |
| $\boldsymbol T=T\boldsymbol t$ | 观察者平移速度，$T\ge0$，$T>0$ 时 $\|\boldsymbol t\|=1$ | 一致长度单位/秒 |
| $\boldsymbol R$ | 角速度向量，**不是旋转矩阵或有限帧间旋转** | $\mathrm{rad/s}$ |
| $\rho_i$ | 径向距离 | 一致长度单位 |
| $\mu_i=T/\rho_i$ | reduced nearness，本文称“约化近度” | $\mathrm{s}^{-1}$ |
| $\Pi_i=I-\boldsymbol d_i\boldsymbol d_i^\mathsf T$ | 视线正交补投影 | 无量纲 |

基本模型：

$$
\boldsymbol p_i=-\mu_i\Pi_i\boldsymbol t-\boldsymbol R\times\boldsymbol d_i.
$$

一般求解输入只有 $(\boldsymbol d_i,\boldsymbol p_i)$。平移速度模长及绝对距离不能分别由这些输入恢复。若用户另外提供 `--speed-prior`，才可输出 $\rho_i^*=T_{\mathrm{prior}}/\widehat\mu_i$，且必须标为外部速度标定结果。不存在把仿真真值 $T$ 自动传入一般求解器的接口。

原文 appearance point 为 $\boldsymbol t$，vanishing point 为 $-\boldsymbol t$。一致变换真值与估计值时，两者角误差相同。

### 2.2 最小二乘目标

[P, p.249] 联合模式求解

$$
\min_{\|\boldsymbol t\|=1,\boldsymbol R,\mu_1,\ldots,\mu_N}
E=\frac1N\sum_i
\|\boldsymbol p_i+\mu_i\Pi_i\boldsymbol t+\boldsymbol R\times\boldsymbol d_i\|^2.
$$

仅施加单位平移方向约束；主协议不加入 $\mu_i\ge0$、鲁棒核、逐点权重、正则化或运动先验。局部相对噪声会产生异方差，但复现仍保留原文无权目标，不将其宣称为该噪声下的高斯最大似然估计或普适统计下界。

$N\ge5$ 是自由度计数的必要条件，不保证解唯一。`joint` 模式要求至少 5 点，并另做数值检查。

## 3. 联合求解器

### 3.1 输入检查和统一缩放

[D] 使用 `double`。输入点 ID 必须唯一；数值必须有限；视线非零。严格拒绝超过 `unit_tolerance=1e-10` 的单位长度偏差，或超过 `tangent_tolerance=1e-10` 的相对径向分量。

相对径向检查使用 $|\boldsymbol d_i^\mathsf T\boldsymbol p_i|/\|\boldsymbol p_i\|$；零光流单独视为切向。通过检查后，允许仅对舍入量级的视线做归一化、对光流去除舍入量级径向分量；必须记录修正点数及最大修正量，不能无声修复明显错误输入。

令 $s_p=\sqrt{\langle\|\boldsymbol p_i\|^2\rangle}$，由**实测输入**以稳定缩放平方和计算。仅当原始各分量均为零时返回 `ZeroFlow`，不构造平移方向；非零数据的数值下溢不能解释为零流。为统一数值尺度，[D] 内部使用 $\widetilde{\boldsymbol p}_i=\boldsymbol p_i/s_p$；下文算法公式默认作用于这一工作尺度。输出时 $\widehat{\boldsymbol R}=s_p\widetilde{\boldsymbol R}$、$\widehat\mu_i=s_p\widetilde\mu_i$、$E=s_p^2\widetilde E$。这是统一缩放，不是逐点加权。

归一化或反缩放后参数超出 `double` 可表示范围时返回 `NumericRange`；保留工作尺度候选。若仅原始单位MSE不能表示而运动参数仍可表示，保留成功解，令 `fit_mse_raw` 为空、`fit_mse_status=NumericRange`，另保存 `fit_mse_work` 与 `flow_scale`；不能把非零下溢记成精确零。相对残差可直接由工作量稳定计算，无需先形成 $s_p^2$。

### 3.2 初始化

令

$$
H=\langle I-\boldsymbol d\boldsymbol d^\mathsf T\rangle,\qquad
\boldsymbol c=\langle\boldsymbol p\times\boldsymbol d\rangle.
$$

[P] 旋转初始化等价于

$$
H\boldsymbol R^0=\boldsymbol c.
$$

[D] 通过对称矩阵分解求解线性方程，不显式形成 $H^{-1}$。保存 $H$ 的特征值、条件指标和分解结果供迭代复用。

主选项 `--init second-moment` 定义

$$
M=\langle
(\boldsymbol p\times\boldsymbol d)(\boldsymbol p\times\boldsymbol d)^\mathsf T
\rangle,\qquad
\boldsymbol t^0=\operatorname{eigvec}_{\min}(M).
$$

此式是 U01 中公开声明的二阶矩解释。在纯平移时，$\boldsymbol t^\mathsf T(\boldsymbol p_i\times\boldsymbol d_i)=0$ 提供其数学依据。它不保证混合运动时得到接近真值的初值。

特征向量的初始符号按“绝对值最大的分量取正，平局按 x、y、z 顺序”固定。这只固定计算规范，不是物理定号。

诊断选项 `--init printed-dyad` 形成 $M_{\mathrm{printed}}=\boldsymbol c\boldsymbol c^\mathsf T$，输出其谱及 `InitAmbiguous` 后结束。第一版不任意选择其二维最小特征子空间中的一个方向。该状态表示印刷初始化无法唯一确定，**不表示当前数据必然无法恢复运动**。

### 3.3 约化近度更新

[P, p.249]

$$
\mu_i(\boldsymbol t,\boldsymbol R)=
-\frac{\boldsymbol t^\mathsf T
(\boldsymbol p_i-\boldsymbol d_i\times\boldsymbol R)}
{1-(\boldsymbol t^\mathsf T\boldsymbol d_i)^2}.
$$

[D] 分母实际计算为 $q_i=\|\boldsymbol d_i\times\boldsymbol t\|^2$，减少接近极点时的相消。若任一点 $q_i\le\tau_q$，主协议返回 `NearnessUnobservable` 并保留点 ID、输入与诊断；不将分母替换为 epsilon、不删除该点、不用任意近度继续运行。该规则可能保守拒绝一个仍含其他可用信息的样本，必须计入失败率，不能解释为全场信息必然丧失。

得到 $(\boldsymbol t^0,\boldsymbol R^0)$ 后先计算全部 $\mu_i^0$。

### 3.4 一次迭代的确定时序

[P] 三个驻点表达式见 p.249；下面刷新顺序及归一化分支是 [D]：

$$
\boldsymbol a^k=\langle\mu^k\boldsymbol p\rangle,\quad
\boldsymbol b^k=\langle\mu^k\boldsymbol d\rangle,\quad
C^k=\langle(\mu^k)^2\boldsymbol d\boldsymbol d^\mathsf T\rangle,
$$

$$
\boldsymbol w^k=C^k\boldsymbol t^k-\boldsymbol a^k-
\boldsymbol R^k\times\boldsymbol b^k,
\qquad
\boldsymbol t^{k+1}=\frac{\boldsymbol w^k}{\|\boldsymbol w^k\|},
$$

$$
H\boldsymbol R^{k+1}=
\boldsymbol c+\boldsymbol t^{k+1}\times\boldsymbol b^k,
\qquad
\mu_i^{k+1}=\mu_i(\boldsymbol t^{k+1},\boldsymbol R^{k+1}).
$$

完整刷新后再计算目标、参数变化和驻点残差。不要在更新 $\boldsymbol t$ 后单独翻号却继续使用旧 $\boldsymbol b$。第一版不隐藏阻尼、多初值、LM 或其他优化器回退。

原文没有给出上述具体顺序的收敛证明。目标偶尔上升不直接判错；达到上限、非有限值或退化时显式停止，不能用低残差证明全局最优。

### 3.5 收敛量与默认阈值

在工作尺度下定义

$$
e_E=\frac{|E^{k+1}-E^k|}{\max(E^k,64\epsilon)},\quad
e_t=\|\boldsymbol t^{k+1}-\boldsymbol t^k\|,
$$

$$
e_R=\frac{\|\boldsymbol R^{k+1}-\boldsymbol R^k\|}
{\max(1,\|\boldsymbol R^k\|)},\quad
e_\mu=\frac{\sqrt{\langle(\mu^{k+1}-\mu^k)^2\rangle}}
{\max(1,\sqrt{\langle(\mu^k)^2\rangle})}.
$$

驻点检查：

$$
\boldsymbol r_i=\boldsymbol p_i+\mu_i\Pi_i\boldsymbol t+
\boldsymbol R\times\boldsymbol d_i,\quad
h_{\mu,i}=(\Pi_i\boldsymbol t)^\mathsf T\boldsymbol r_i,
$$

$$
\boldsymbol h_R=\langle\boldsymbol d_i\times\boldsymbol r_i\rangle,\quad
\boldsymbol h_t=(I-\boldsymbol t\boldsymbol t^\mathsf T)
\langle\mu_i\boldsymbol r_i\rangle,
$$

$$
e_g=\max\left(
\sqrt{\langle h_\mu^2\rangle},
\|\boldsymbol h_R\|,
\frac{\|\boldsymbol h_t\|}{\max(1,\sqrt{\langle\mu^2\rangle})}
\right).
$$

以下全部为 [D]，不是作者参数：

| 参数 | 默认值 | 规则 |
|---|---:|---|
| `max_iterations` | 2000 | 完成的整轮更新次数 |
| `objective_tolerance` | $10^{-10}$ | $e_E$ 上界 |
| `step_tolerance` | $10^{-10}$ | $e_t,e_R,e_\mu$ 同时满足 |
| `stationarity_tolerance` | $10^{-8}$ | $e_g$ 上界 |
| `stable_iterations` | 3 | 连续满足全部停止条件 |
| `geometry_rcond_min` | $10^{-12}$ | $\lambda_{\min}(H)/\lambda_{\max}(H)$ 下限 |
| `init_gap_min` | $10^{-12}$ | $M$ 升序特征值满足 $(\lambda_1-\lambda_0)/\lambda_2$ 的下限 |
| `near_pole_min` | $10^{-12}$ | $q_i$ 下限 |

正阈值的有效下限均不小于 $64\epsilon$，$\epsilon=\texttt{numeric\_limits<double>::epsilon()}$；记录请求值与有效值。$M$ 零能量或重复最小特征值返回 `InitAmbiguous`；$H$ 不满足条件返回 `DegenerateGeometry`，不静默加对角正则项。

令 $S_w=\|C\|_F+\|\boldsymbol a\|+\|\boldsymbol R\times\boldsymbol b\|$。若 $S_w=0$ 或 $\|\boldsymbol w\|\le64\epsilon S_w$，返回 `ZeroDirectionUpdate`。任意非有限中间量返回 `NonFinite`。

迭代轨迹至少保存 `iteration,objective_work,e_E,e_t,e_R,e_mu,e_g`。失败时可保存最后候选解，但必须标记 `candidate_only`，不能与 `Converged` 结果混合统计。

### 3.6 全局符号、物理可用性与尺度

模型满足 $(\boldsymbol t,\boldsymbol\mu)\mapsto(-\boldsymbol t,-\boldsymbol\mu)$ 不变。[D] 仅在终止后以约化近度中位数定号：中位数显著为负时同步翻转 $\boldsymbol t$ 和全部 $\mu$；显著为正时保持。显著性阈值为 $64\epsilon\max(1,\operatorname{RMS}(\widetilde\mu))$。

中位数和阈值统一在工作尺度 $\widetilde\mu$ 下比较。中位数接近零时记录 `SignAmbiguous`；可输出无向轴及计算规范下的有符号 $\mu$，有向平移指标不可用。近度相关性、paper scatter、比值均值、近度相对RMSE及标定距离也依赖这一全局符号，主结果均标为 `UndefinedOrientation`；可以另存候选诊断，但不进入主图统计。拟合残差、旋转误差和无向轴角仍可用。禁止通过与真值比较来选择符号。

负 $\mu$ 原值保留，另报正/负/零比例；不逐点取绝对值或截零。$1/\mu$ 可作为单位速度规范下的时间量，不能无单位地称为米制距离；首版默认只输出 $\mu$。指定正的外部速度时，只对正、有限且非近零的 $\mu$ 输出标定距离，其余留空并附原因。

`Converged` 仅表示该算法的停止条件满足，不等于方向唯一、所有距离物理合理或全局最优。

## 4. 纯旋转模式

`--model rotation-only` 明确施加 $T=0$ 先验，[D] 用于 Fig.4 的基线解释：

$$
H\widehat{\boldsymbol R}=\langle\boldsymbol p\times\boldsymbol d\rangle.
$$

该模式不运行联合固定点迭代；至少两条非平行视线，且 $H$ 通过同一条件检查。输出 `RotationOnlySolved`。若所有观测光流恰为零且 $H$ 合格，直接返回 $\widehat R=0$，不进行除以零的工作缩放；这不适用联合模式的 `ZeroFlow` 失败规则。平移方向、平移角误差、约化近度估计及距离均标为 `NotApplicable`；$\mu=0$ 是该先验模型的假设，不是独立恢复出的场景信息。

[U] 原文说明 Fig.4 真值为纯旋转，但没有明确程序是否将纯旋转作为已知条件。因此图注、清单和 README 必须写 `rotation-only prior`。联合求解纯旋转可作为单独诊断，不能与基线曲线混名。Fig.1–3、5–8 使用 `joint`；即便真值旋转为零，也不能偷偷将 $R=0$ 固定。

## 5. 合成观测和随机协议

### 5.1 场景采样

[D] 距离按 $\rho_i\sim U[\rho_{\min},\rho_{\max}]$ 独立采样，不按近度均匀，不按球壳体积均匀。距离与方向独立。真值近度为 $T/\rho_i$。

视场参数 `fov_deg` 是圆锥视场的**完整角直径** $\delta$，合法范围 $0<\delta\le360^\circ$。半角 $\beta=\delta/2$；$360^\circ$ 表示全视球 $4\pi$ sr，$180^\circ$ 表示半球。原图横轴刻度到 $1000^\circ$ 不代表允许生成该视场。

令单位中心方向为 $\boldsymbol c_f$。建立与其正交的确定性基 $(\boldsymbol e_1,\boldsymbol e_2)$，取

$$
u,v\sim U(0,1),\quad z=1-u(1-\cos\beta),\quad\phi=2\pi v,
$$

$$
\boldsymbol d=z\boldsymbol c_f+
\sqrt{\max(0,1-z^2)}
(\cos\phi\,\boldsymbol e_1+\sin\phi\,\boldsymbol e_2).
$$

这给出对立体角均匀的方向。不能均匀取极角代替。构造基时选择与中心绝对点积最小的坐标轴，平局按 x、y、z；将其投影并归一化得 $\boldsymbol e_1$，令 $\boldsymbol e_2=\boldsymbol c_f\times\boldsymbol e_1$。局部切向噪声基采用同一规则。

Fig.8 每个视场重新按球冠采样并固定 100 点，不从全视球简单裁剪成数量变化的点集。预设全视场中心取 $(0,0,1)$；Fig.8 取 $(1,1,0)/\sqrt2$，与 $\boldsymbol t=(1,0,0)$ 成 $45^\circ$。这是 [D]，不是已知作者设置。

### 5.2 噪声

[P, pp.250–251] 视线准确、光流有零均值高斯扰动，噪声能量与光流能量的比例由 $\alpha$ 描述。

[D] `relative-tangent-gaussian-v1` 定义为

$$
\boldsymbol p_{i,m}=\boldsymbol p_{i,\mathrm{true}}+\boldsymbol e_i,\qquad
\boldsymbol e_i=
\frac{\alpha\|\boldsymbol p_{i,\mathrm{true}}\|}{\sqrt2}
(z_{i1}\boldsymbol b_{i1}+z_{i2}\boldsymbol b_{i2}),
$$

其中 $z_{ij}$ 独立标准正态，$(\boldsymbol b_{i1},\boldsymbol b_{i2})$ 为该视线切空间正交基。其条件期望满足

$$
\mathbb E\|\boldsymbol e_i\|^2=\alpha^2\|\boldsymbol p_{i,\mathrm{true}}\|^2,\qquad
\operatorname{Cov}(\boldsymbol e_i)=
\frac{\alpha^2\|\boldsymbol p_{i,\mathrm{true}}\|^2}{2}\Pi_i.
$$

这同时满足全场期望能量关系；有限样本均值无需恰为零、实现噪声强度无需恰等于名义值。禁止样本去均值、固定每个噪声向量长度或事后强制缩放以贴理论曲线。保存 `noise_relative_requested` 与 `noise_relative_realized`，后者由全场能量比计算。

不使用像素噪声、错误匹配或独立运动物体替换论文噪声模型。

### 5.3 随机数与重复试验

[D] 预设 `seed=19870601`，每扫描点 `trials=200`。`--trials 5` 可作冒烟检查，输出必须标记 `smoke`，不能作为最终图。

使用 `std::mt19937_64`；不依赖 `std::normal_distribution` 的实现细节。从引擎整数 $r$ 取 $j=r\gg12$（52位），定义 $u=(\operatorname{double}(j)+0.5)2^{-52}$，严格位于 $[2^{-53},1-2^{-53}]\subset(0,1)$。52位中点及缩放在二进制双精度中可精确表示，避免53位中点在上端舍入成1。每两个独立 $u_1,u_2$ 用 Box–Muller 得两正态数；两个都按固定顺序消费，不另缓存跨特征点样本。

种子派生用明示的无符号 64 位混合函数，而不是 `std::hash`。定义 $F(x)$：

1. $x\leftarrow x+\texttt{0x9E3779B97F4A7C15}$；
2. $x\leftarrow(x\mathbin{\mathrm{xor}}(x\gg30))\cdot\texttt{0xBF58476D1CE4E5B9}$；
3. $x\leftarrow(x\mathbin{\mathrm{xor}}(x\gg27))\cdot\texttt{0x94D049BB133111EB}$；
4. 返回 $x\mathbin{\mathrm{xor}}(x\gg31)$；所有运算模 $2^{64}$。

从 master seed $s$ 和元组 `(group_id,scan_index,trial_index,stream_id)`，依序执行 $x\leftarrow F(x\mathbin{\mathrm{xor}}v)$，初始 $x=s$，最后 $x$ 为引擎种子。流 ID 0 为场景、1 为噪声；扫描和 trial 序号从 0 开始。组 ID 固定为 123、4、5、67、8。每个点按 ID 升序消费方向 $u,v$、距离随机数；噪声引擎按点 ID 消费正态对。改变一个实验组不会改变其他组。

保存完整观测、真值及实际派生种子。承诺同环境重放和跨环境数值容差一致；不保证不同 `libm` 对数/三角函数产生逐位相同结果。跨环境复核优先重用已保存观测，不重新生成样本。

## 6. 评估指标与有效性

评估器与求解器隔离。以下真值只在评估器中可见。每个指标均包含 `value` 和 `metric_status`；空值不是零。

### 6.1 拟合残差、方向及旋转

| 字段 | 计算式/意义 |
|---|---|
| `fit_mse_raw` | $E=\langle\|\boldsymbol p_m-\widehat{\boldsymbol p}\|^2\rangle$，单位 $\mathrm{s}^{-2}$ |
| `fit_rms_relative_pct` | $100\sqrt{E/\langle\|\boldsymbol p_{\mathrm{true}}\|^2\rangle}$；Fig.1 的 [D] 归一化 |
| `translation_angle_deg` | $\arccos(\operatorname{clamp}(\widehat{\boldsymbol t}^\mathsf T\boldsymbol t,-1,1))180/\pi$；有向且定号有效 |
| `translation_axis_angle_deg` | $\arccos(\operatorname{clamp}(|\widehat{\boldsymbol t}^\mathsf T\boldsymbol t|,0,1))180/\pi$；仅辅助无向轴误差，不能取代有向主图 |
| `translation_vector_error_pct` | $100\|\widehat{\boldsymbol t}-\boldsymbol t\|$；分母 $\|\boldsymbol t\|=1$；Fig.5、6 的 [D] 百分比解释 |
| `rotation_vector_error_pct` | $100\|\widehat{\boldsymbol R}-\boldsymbol R\|/\|\boldsymbol R\|$；Fig.4、5 的 [D] 百分比解释 |
| `rotation_abs_error_rad_s` | $\|\widehat{\boldsymbol R}-\boldsymbol R\|$；真值零旋转时仍有意义 |
| `rotation_modulus_error_pct` | $100|\|\widehat{\boldsymbol R}\|-\|\boldsymbol R\||/\|\boldsymbol R\|$；辅助，不替代向量误差 |

真值 $T=0$ 时平移方向指标为 `NotApplicable`；真值 $R=0$ 时旋转相对误差及旋转轴角指标为 `NotApplicable`。用于相对残差的真实光流能量为零时为 `UndefinedDenominator`。

### 6.2 论文 nearness scatter 与相关性

[P, p.251] 令 $r_i=\mu_{i,\mathrm{true}}/\widehat\mu_i$：

$$
S_{\mathrm{paper}}=
100\frac{\sqrt{\langle r^2\rangle-\langle r\rangle^2}}
{\langle r\rangle}.
$$

字段 `paper_nearness_scatter_pct` 严格使用该方向的比值，不能交换分子分母，不能用相对 RMSE 代替。实现采用两遍中心化方差或 Welford，除数为 $N$，避免直接相减造成数值误差。

任一估计近度为零/非有限、比值溢出、或平均比值为零，整次该指标不可定义，不通过删点凑出数值。近零判据以 $64\epsilon$ 乘相应 RMS 尺度定义并记录。平均比值为负时可计算的负原值保留，状态为 `NonphysicalRatio`；不取绝对值，不画成零。主图成功汇总只使用 `Valid`，必须同时显示排除数。

[P] 图注所谓 depth correlation 为近度的 Pearson 相关：

$$
C_{\mathrm{paper}}=
100\frac{\langle(\mu-\langle\mu\rangle)
(\widehat\mu-\langle\widehat\mu\rangle)\rangle}
{\sqrt{\langle(\mu-\langle\mu\rangle)^2\rangle
\langle(\widehat\mu-\langle\widehat\mu\rangle)^2\rangle}}.
$$

字段 `paper_nearness_correlation_pct`。零方差返回 `UndefinedVariance`；保留负相关。仅对舍入造成的极微小超出 $[-100,100]$ 修正并记录，不裁去真实负相关。

辅助字段 `nearness_relative_rmse_pct` 定义为
$100\sqrt{\langle((\widehat\mu-\mu)/\mu)^2\rangle}$，仅在全部真实 $\mu>0$ 时有效；同时保存 `nearness_ratio_mean`、负近度数、近零近度数。$\widehat\mu=c\mu$ 时论文 scatter 为零而辅助误差通常不为零，应作为指标验收样例。

### 6.3 汇总、失败与统计口径

每组、每扫描点独立保存 `n_attempted,n_solver_success,n_solver_failed`；失败按互斥原因细分为 `n_nonconverged,n_geometry_failed,n_init_failed,n_other_failed`，四者之和等于 `n_solver_failed`。对每一个指标另保存 `n_valid,n_undefined,n_nonphysical`，不假定所有指标有效数相同。计数约束为 `n_attempted=n_solver_success+n_solver_failed`，且 `n_solver_success=n_valid+n_undefined+n_nonphysical`；失败候选的指标仅作诊断，不进入后三项。先判断求解状态，再判断指标状态，防止一次失败重复计数。

`Converged` 和 `RotationOnlySolved` 计入求解成功，独立的 `SignAmbiguous` 只影响相应指标。图下诊断比例统一以 `n_attempted` 为分母，分别展示 solver失败、成功但指标无定义、成功但指标非物理的比例，不使用不同分母混绘。

- Fig.1 的中心线用 $100\sqrt{\operatorname{mean}(E/P_{\mathrm{true}}^2)}$。
- Fig.2 使用角度误差的 RMS；Fig.4–6 使用上述向量百分比误差的 RMS。
- Fig.3、7、8 的相关，以及 Fig.5、8 的 scatter，使用各次有效指标的算术平均，同时输出中位数，避免隐藏长尾。
- 每个指标保留逐 trial 值及 5%、50%、95% 分位数；分位数用排序后位置 $(n-1)p$ 的线性插值。
- 没有有效样本时汇总值留空；只有一个样本时可保留中心值，但标记不足以评估随机波动。
- 图中中心线的总体 RMS 与逐 trial 分位区间含义不同，必须分别标注。分位区间不是均值的置信区间。
- 非收敛候选不进入成功中心线；绘图必须展示失败/不可定义比例，说明结果条件化于可用样本。

不为了平滑曲线增加事后筛点、调整符号、删除大误差或挑选随机种子。

## 7. Fig. 1–8 冻结实验规格

### 7.1 共同设置

[D] 主协议用 `double`、`joint`、`second-moment`、`paper-fixed-point-v1`、`relative-tangent-gaussian-v1`、200 次/点。Fig.4 的模式例外见第 4 节。除明确例外，视场为完整视球，方向与距离按第 5 节采样。

下面精确网格是工程选择，不是从原图恢复的原始样本表：

- 噪声网格 $A=[10^{-5},3\cdot10^{-5},10^{-4},3\cdot10^{-4},10^{-3},3\cdot10^{-3},10^{-2},3\cdot10^{-2},10^{-1},3\cdot10^{-1},1,3,10]$。
- 点数网格 $N_s=[5,10,30,100,300,1000,3000,10000]$。
- 角速度模长网格 $R_s=[0.001,0.003,0.01,0.03,0.1,0.3,1]$，单位 rad/s。
- 视场直径网格 $D_s=[2,4,8,16,32,64,128,180,256,360]$，单位度。

Fig.1–3 共用组 123 的原始试验数据；Fig.6–7 共用组 67。`reproduce --figure 1` 与 `--figure all` 对组 123 使用同一网格索引，避免选图改变种子。共享数据只求解一次，各图有独立视图及输出。

### 7.2 逐图规格与原文定位

| 图 | 原文明示 [P] | 本项目横纵轴 | 补充及验收重点 [D/U] |
|---|---|---|---|
| Fig.1，pp.251–252 | $T=(1,0,0)$，纯平移，距离 10–11，100 点，全视场；最佳拟合 RMS 随扰动变化 | x=$100\alpha$（log），y=`fit_rms_relative_pct`（log）；使用 $A$ 中 $\alpha\le1$ | 实测中心线与 $y=x/\sqrt2$ 参考虚线分开；低噪声比较近似线性，不能把有限样本系数当精确等式 |
| Fig.2，pp.251–252 | 同 Fig.1；消失点 RMS 角误差 | x=$100\alpha$（log），y=`translation_angle_deg` 的 RMS（log），使用 $10^{-4}\le\alpha\le1$ | 单位为度；可画 $180\alpha/(\pi\sqrt{(2/3)N})$ 的原文近似参考线，注明条件 |
| Fig.3，pp.251–252 | 同 Fig.1；depth correlation；深度范围只有约 10% 变化 | x=$100\alpha$（log），y=近度 Pearson %（linear），使用完整 $A$ | $\alpha$ 接近/超过 0.1 时考察相关性下降；负相关保留，不硬要求某点归零 |
| Fig.4，p.252 | 真值纯旋转，距离无关；rotation RMS deviation % | x=$100\alpha$（log），y=`rotation_vector_error_pct` 的 RMS（log），使用 $10^{-4}\le\alpha\le1$ | $R=(0,0,1)$、100 点、全视球、`rotation-only` 为工程补充；图注必须注明先验与向量误差解释 |
| Fig.5，pp.252–253 | $T=(1,0,0)$，$R=(0,0.001,0.005)$，距离10–100，噪声5%，变点数 | x=$N_s$（log）；左 y=旋转/平移向量误差 RMS %（log）；右 y=paper scatter %（log） | 散布八边形、旋转三角形、平移星号；观察运动误差下降、scatter不随 $N$ 无界下降；不是所有曲线都强制 $N^{-1/2}$ |
| Fig.6，pp.252–253 | $T=(1,0,0)$，$R=(r,0,0)$，距离10–100，100 点，噪声5% | x=$R_s$（log），y=平移向量误差 RMS %（log） | 检查旋转增强后退化；原文纵轴不是度 |
| Fig.7，p.253 | 同 Fig.6 | x=$R_s$（log），y=近度 Pearson %（linear） | 共用 Fig.6 数据；画 100% 参考线及 $\psi=1$ 的工程参考位置 |
| Fig.8，pp.252–253 | 单位速度纯平移，距离10–100，100 点，噪声5%；变视场角直径 | x=$D_s$（log）；左 y=paper scatter %（linear）；右 y=近度 Pearson %（linear） | $T=(1,0,0)$、中心与 $t$ 成45°、均匀球冠为工程选择；scatter星号、相关八边形；不强制出现60%平台或完美相关 |

Fig.5–7 的完整视场由本协议补充固定，不能将图注未写出的内容标为原文明示。Fig.4 不生成虚构的距离真值来评价深度。

### 7.3 特征数与参考线

[P, pp.250–251]

$$
\psi=\frac{\rho_{\mathrm{rep}}\|\boldsymbol R\|}{T},\qquad
\theta=\frac{\alpha}{\delta_{\mathrm{rad}}}.
$$

[D] Fig.6–7 取 $\rho_{\mathrm{rep}}=\sqrt{\rho_{\min}\rho_{\max}}=\sqrt{1000}$ 作为明示的几何中点参考，因此 $\psi=1$ 的位置为 $r=1/\sqrt{1000}\ \mathrm{rad/s}$。原文没有指定代表距离的算法；此箭头不宣称与原图位置完全相同。同时可标代表距离范围对应的 $r\in[1/100,1/10]$，不得调代表距离只为贴合原图。

Fig.8 中心夹角45°时，$\alpha\tan45^\circ=0.05$ rad 约2.86°，含 $1/\sqrt2$ 时约2.03°，与原文2–3°数量级相容；不能据此断言作者就选了45°。小视场区的失败率必须和成功样本的统计同时展示。

零平移时不计算有限 $\psi$，标 `NotApplicablePureRotation`。$\theta$ 只使用弧度，不能直接用度代入。

## 8. CLI 规格

程序名 `fof`。选项使用 `--key value`；三维向量采用单个 `x,y,z` 参数；浮点按 C locale 解析。`--help` 与 `--version` 不需要输入文件。未知选项、重复标量选项、非法范围立即报错。

所有命令 stdout 为固定表头 CSV 状态摘要：
`schema_version,command,status,output_dir,n_attempted,n_success,n_failed`。
日志、进度和错误仅写 stderr。详细估计写文件，避免进度文本污染机器读取。

### 8.1 一般求解

~~~bash
./build/fof solve \
  --input observations.csv \
  --output-dir results/single \
  --model joint \
  --init second-moment \
  --max-iterations 2000
~~~

| 选项 | 默认/约束 |
|---|---|
| `--input` | 必填，见第9节观测 CSV |
| `--output-dir` | 必填；默认拒绝已存在且非空目录 |
| `--model` | `joint` 或 `rotation-only`；默认 `joint` |
| `--init` | 联合模式默认 `second-moment`；`printed-dyad` 仅诊断；旋转专用模式不接受 |
| `--max-iterations` | 默认2000，正整数；旋转专用模式不接受 |
| `--config` | 可选 INI；显式CLI覆盖；未知键拒绝 |
| `--speed-prior` | 可选正数，仅标定输出，不参与优化 |
| `--objective-tol,--step-tol,--stationarity-tol` | 第3.5节默认值；写入完整有效配置 |
| `--geometry-rcond-min,--init-gap-min,--near-pole-min` | 第3.5节默认值及适用范围 |

INI 采用 `[solver]` 等已声明节及 `key=value`；仅支持完整行 `#` 注释，不支持嵌套、变量展开、include 或表达式。重复键、未知键拒绝，完整参数必须写入结果清单。协议允许使用标准库实现，不申请配置解析库。

### 8.2 生成并求解合成观测

~~~bash
./build/fof simulate \
  --translation 1,0,0 --rotation 0,0,0 \
  --points 100 --distance-min 10 --distance-max 11 \
  --fov-deg 360 --view-center 0,0,1 \
  --noise-relative 0.05 --seed 19870601 \
  --model joint --output-dir results/example
~~~

`--translation`、`--rotation` 是生成器真值；只将生成的观测对象交给求解器。`--noise-relative 0.05` 表示5%，不是0.05%。距离上下界满足 $0<\rho_{\min}\le\rho_{\max}$；视场、数量、seed有显式边界检查。默认生成器中心为 $(0,0,1)$，方向参数归一化并记录有效值。纯旋转场景不评价深度。

输出包括 `observations.csv`、隔离的 `truth_features.csv`/`truth_motion.ini`、估计文件与评估文件。输入既可保存后重新用 `solve` 读取，也可用于独立复核。

### 8.3 论文实验

~~~bash
./build/fof reproduce \
  --figure all --preset paper-v1 \
  --trials 200 --seed 19870601 \
  --failure-policy record \
  --output-dir results/paper-v1

python3 scripts/plot_figures.py \
  --input-dir results/paper-v1 \
  --output-dir docs/figures
~~~

`--figure` 允许 `all` 或整数1–8。预设扫描表不可通过隐藏默认值改变；调整网格、模型或噪声需另存 `custom` 配置及版本标签，不能覆盖同名标准结果。

`--failure-policy record` 在完整记录可预期的数值失败后继续独立试验；批次完整可返回0，但总体状态为 `CompletedWithFailures` 时 stdout 和 manifest 必须写明失败数。`strict` 同样收集完整批次，任一数值失败最终返回非零。两者遇到文件写入失败、配置错误、意外异常均立即非零退出，不称实验完整。

### 8.4 退出码

| 值 | 含义 |
|---:|---|
| 0 | 单次成功，或 record模式批次完整；仍需读取状态及失败计数 |
| 2 | 参数、配置或输入数据格式错误 |
| 3 | 文件读写失败、非空输出目录冲突 |
| 4 | 数值/初始化/几何失败，包括 `InitAmbiguous`、`ZeroFlow` |
| 5 | 单次达到迭代上限未收敛 |
| 6 | strict批次完整但包含失败 |
| 70 | 未预期内部异常 |

## 9. 文件协议

所有 CSV 为 UTF-8、逗号分隔、有表头、点号小数、LF换行；浮点输出使用 `max_digits10`。字符串按CSV规则转义。缺失数值为空单元格并配状态，不输出数字0、无穷或非标准 `NaN` 代替。

### 9.1 单次数据

| 文件 | 必需字段/内容 |
|---|---|
| `observations.csv` | `id,d_x,d_y,d_z,p_x,p_y,p_z`；无真值列 |
| `truth_features.csv` | `id,rho_true,mu_true,p_true_x,p_true_y,p_true_z`；仅仿真/评估访问 |
| `truth_motion.ini` | `T_x,T_y,T_z,R_x,R_y,R_z`、坐标和单位；仅评估/生成器访问 |
| `estimate.csv` | 一行：`schema_version,solver_status,orientation_status,t_x,t_y,t_z,R_x,R_y,R_z,fit_mse_raw,fit_mse_status,fit_mse_work,flow_scale,iterations,stationarity,positive_mu_fraction` |
| `features.csv` | `id,mu_est,mu_status,rho_calibrated,rho_status,p_hat_x,p_hat_y,p_hat_z,residual_norm` |
| `status.ini` | 配置、版本、退出状态、单位、阈值有效值、输入修正统计、条件/谱诊断 |
| `iterations.csv` | 第3.5节逐次量；非迭代模式可仅有表头 |
| `metrics.csv` | 长表：`metric,value,unit,metric_status`；solve没有真值时只报可计算拟合诊断 |

`orientation_status` 与 `solver_status` 分开；数值收敛但方向无物理定号时不能将两个状态合并成普通成功方向。

### 9.2 实验目录与清单

未来目录约定：

| 路径 | 内容 |
|---|---|
| `results/<run>/manifest.ini` | schema、preset、算法/噪声/随机协议、源码commit/dirty标记、平台、编译器、构建选项、时间、完整参数、汇总状态 |
| `results/<run>/groups/g123/trials/s000/t000000/` 等 | 共享实验组；每次trial在同一原子发布目录保存观测、真值、估计、指标与状态 |
| `results/<run>/fig01/trials.csv` 到 `fig08/trials.csv` | 指向组内原始样本；一行一个 trial，保留所有失败 |
| `results/<run>/figNN/summary.csv` | 每扫描点、每指标一行，冻结统计口径 |
| `results/<run>/file_index.csv` | 文件相对路径、字节数和由Python标准库计算的 SHA-256 |
| `docs/figures/fig01.png` 等 | 未来实际实验图，不是本轮文件 |
| `docs/figures/figures_manifest.json` | Python标准库写入的输入/输出哈希、命令、环境、对应图号 |

`trials.csv` 的共同字段：

`schema_version,figure_id,group_id,scan_index,scan_name,scan_value,scan_unit,trial_index,scene_seed,noise_seed,observation_path,truth_path,estimate_path,solver_status,orientation_status,iterations,solve_time_ms`。

后续为第6节各指标及相应 `<metric>_status`、实际噪声、实际点数、视场和条件数。求解耗时使用 `steady_clock`，只包围算法，不包含数据生成、读写和绘图；它是诊断字段，不是论文图的性能结论。

`summary.csv` 使用长表字段：

`schema_version,figure_id,scan_index,scan_value,scan_unit,metric,metric_unit,aggregate_kind,value,mean,median,q05,q95,n_attempted,n_solver_success,n_solver_failed,n_nonconverged,n_geometry_failed,n_init_failed,n_other_failed,n_valid,n_undefined,n_nonphysical`。

每个 trial 先写临时目录，完成后原子改名；失败也写完整状态。单次运行保留完整迭代轨迹，批量实验使用 `record_trace=false`，仅保留最后一条完整迭代记录并明确标记 `final_only`，控制大批量数据量。第一版不要求并行调度或断点续跑；重跑写新目录。不得只保留汇总图而丢弃原始观测与失败记录。

原始逐点数据可能显著大于汇总表。[D] Git常规提交保留预设、逐trial指标、汇总、清单和8幅图；不将全部大型原始观测自动加入Git。完整 `results/` 在运行设备保留，必要时用Python标准库打包并另行指定交付位置；README说明其位置、可获得性和哈希，不使用未实际上传的下载链接。从种子重新生成不能替代对本次图所用输入的留存。

## 10. 绘图详细约定

`scripts/plot_figures.py` 直接使用标准库 `argparse,csv,configparser,json,hashlib,pathlib,math,statistics` 与 `matplotlib`。本项目不直接导入 NumPy、pandas、SciPy。Matplotlib 自身传递依赖的安装环境需在下一轮依赖说明中列出。

使用 `Agg` 非交互后端，不要求桌面、GUI工具包或外部 LaTeX；后端依据见 [Matplotlib官方安装说明](https://matplotlib.org/stable/install/index.html)。未来输出8张主图：`fig01.png`–`fig08.png`（建议300 dpi）及同名SVG。英文轴标签与MathText避免依赖额外中文字体，README用中文解释。

绘图器负责：

1. 校验 schema、预设、数据组关系、指标状态、重复/缺失扫描点和有效样本计数。
2. 从 `trials.csv` 复核 `summary.csv`，拒绝显著不一致，不能重解运动参数。
3. 绘制实际点与连接线；理论线有独立图例 `theory/reference`，不得把理论值写入实验数据列。
4. 主坐标继承第7节；双轴图保持各自单位，不用单轴误导不同度量。
5. 对数轴上的零值、负值或不可定义值不加任意epsilon“显示”；记录在图下诊断条或附图中。
6. 每幅图附小型诊断条展示 solver失败率及该指标不可用比例。图注明确重复次数、噪声解释、初始化解释、Fig.4先验和补充参数。
7. 主图范围容纳全部有效观测；负相关、超过100%的scatter或误差不能静默裁掉。必要时扩展原图范围并解释。
8. 计算输入与输出文件SHA-256，写图清单；若某图无任何有效点，生成显式“无有效估计”的诊断图并标失败，不能作为已通过的复现结果。

绘图清单对每张图记录 `render_status`（`Rendered/DiagnosticOnly/Failed`）、`data_status`（`Complete/Incomplete/NoValidData`）和验证状态（`NotRun/Passed/Failed`），整体状态取最严重项。默认要求输入目录对应8图；若目录仅含单图运行，使用 `--figure 1` 等明确选择，不能推断缺图已经成功。绘图器在缺少所请求图、schema/汇总不一致、任一所请求图全无有效数据或写入失败时返回非零，并保留已生成诊断图；正常生成返回0。返回0仅表示绘图完成，验证状态 `NotRun` 仍不等于复现验收通过。

不得复制原论文图像、拟合原图点或手工制造理论趋势来替代实验数据。

## 11. 后续构建与模块接口

目标 C++17，GCC工具链 `g++`，目标操作系统Ubuntu24.04。用户报告 CMake4.3.4、GCC16.2.0、GNU Make4.4.1；它们是目标环境信息，不是Ubuntu默认软件版本。本轮没有核验目标机器的 `g++`，后续必须检查它与 `gcc` 的版本一致。

[D] 根CMake最低版本拟设3.28，支持用户的4.3.4。未来目标：

| 目标 | 用途 |
|---|---|
| `fof_core` | 模型、求解、数值诊断；不访问真值和文件系统 |
| `fof_experiments` | 采样、噪声、评估及实验批处理 |
| `fof` | CLI和CSV/INI读写，连接上述模块 |
| `fof_tests` | 标准库测试程序，由CTest运行；不引入GoogleTest |

建议的小接口边界如下，名称为设计约定：

| 接口 | 输入 | 输出 |
|---|---|---|
| `predict_flow` | 方向、约化近度、运动 | 无噪声球面光流 |
| `solve_joint` | `ObservationSet,SolverOptions` | `Estimate,SolverDiagnostics` |
| `solve_rotation_only` | `ObservationSet,SolverOptions` | 旋转及状态 |
| `generate_scene` | `SceneConfig,SceneSeed` | 真值场景 |
| `make_observations` | 真值场景、噪声配置及seed | `ObservationSet` |
| `evaluate` | 观测、估计、独立真值 | 有状态的指标集合 |
| `run_experiment` | 已解析预设 | 试验记录、汇总、清单 |

已获用户批准的 Eigen3 3.4兼容接口用于 `SelfAdjointEigenSolver` 和小型对称线性求解。使用 `find_package(Eigen3 3.4 REQUIRED NO_MODULE)` 与 `Eigen3::Eigen`；依据 [Eigen官方CMake说明](https://libeigen.gitlab.io/eigen/docs-3.4/TopicCMakeGuide.html)。不启用 `FetchContent` 自动下载，不引入OpenCV、ROS、Boost或额外优化库。

未来命令示例，当前不可执行：

~~~bash
cmake -S . -B build -G "Unix Makefiles" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER=g++
cmake --build build --parallel
ctest --test-dir build --output-on-failure
~~~

编译选项建议 `-Wall -Wextra -Wpedantic`；Release使用常规优化，不开 `-ffast-math` 或 `-march=native` 作为标准实验配置。Debug可选GCC sanitizers，不作为新增第三方库。本轮不创建 `CMakeLists.txt`、测试程序或任何源码骨架。

联合求解每轮复杂度为 $O(N)$，3×3分解成本固定，工作内存为 $O(N)$；这是算法结构分析，不是实测性能。范数和RMS采用缩放平方和等稳定计算，避免有限输入在直接平方时溢出/下溢后被误判为零流；无法安全计算的情况返回明确数值失败。均值/方差采用稳定累计，记录实际编译配置。

## 12. 后续验证计划

下面是实现后的验证规格，不是已执行记录。失败必须促使修正实现或公开协议差异，不得修改真实结果迎合预期。

| 编号 | 验证内容 | 判定/证据 |
|---|---|---|
| V01 | 正确性模型 | 任意一般场景满足切向性；真实参数预测残差在双精度舍入量级 |
| V02 | 旋转专用闭式 | 无噪声、条件良好时相对旋转向量误差建议 $\le10^{-10}$，无平移/距离伪输出 |
| V03 | 联合一般配置 | 多个固定无噪声、宽视场、非退化样例；同时检查目标、角误差、旋转及近度；收敛结果的暂定验收目标为相对残差 $\le10^{-8}$、平移角误差 $\le10^{-4}$ 度、归一化参数误差 $\le10^{-5}$ |
| V04 | 指标独立验证 | 手算小数组核验scatter、相关、RMSE；共同缩放反例必须scatter为零而辅助误差非零 |
| V05 | 失败语义 | 非法输入、零流、极点、奇异H、印刷初始化、多重特征值、迭代上限和文件错误各有明确状态 |
| V06 | 真值隔离 | solver接口不接收真值；改变truth文件不改变相同观测下的估计 |
| V07 | 噪声/采样 | 大样本切向性、均值/能量、立体角分布与协议相符；按采样误差评价，不要求每次噪声恰为名义值 |
| V08 | 可重放 | 同一已保存观测重复求解一致；跨工具链按容差比较且记录差异，不比较时间或PNG字节为数值等价 |
| V09 | 汇总完整性 | 每个扫描点尝试数和状态数守恒；所有图都能追溯每次trial及输入文件 |
| V10 | 图1–4趋势 | 预先规定小噪声区 $\alpha\in[10^{-4},10^{-2}]$；Fig1/2/4的对数斜率应接近1，拟定参考带[0.7,1.3]；报告有效比例与随机波动 |
| V11 | 图5趋势 | 在 $N\ge100$ 且成功率足够区间，检查运动误差大致随 $N^{-1/2}$ 改善；可报告斜率参考带[-0.8,-0.2]，不拿混合运动下旋转误差的偏离当作可删数据 |
| V12 | 图3、6–8 | 检查相关性/退化趋势；不能要求单次随机曲线严格单调、Fig8必为60%或100%平台 |
| V13 | 图文交付 | 8张真实结果图、输入/输出清单、复现命令、README说明齐全；全无有效点的图不能算复现通过 |

V03/V10/V11是待实现验证的工程目标，不是论文保证；若固定点法本身达不到，先区分算法不收敛、数值实现错误、统计口径和原文缺失参数。原文不能支持的阈值不得包装成原论文定理。

正式发布图要求每个扫描点有200次完整尝试记录。在参考线斜率验证区，成功及指标有效比例建议至少95%；不足时标为未通过并报告原因。困难区域允许失败，要求记录完整，不能用“都成功”作为唯一验收。

## 13. README与阶段出口

依赖申请完成、算法和CLI实现、验证通过后，才准备最终根 `README.md`，至少包含：

- 论文引用、目标环境、依赖及实际验证版本；
- 从根目录配置、编译、CTest的命令；
- 一般CSV输入示例、参数/单位、单次估计输出及失败状态；
- Fig.1–8的批量命令、运行规模、数据路径及Matplotlib命令；
- 八幅真实结果 `docs/figures/fig01.png`–`fig08.png` 的相对链接；
- 每幅图的论文条件、工程补充、有效样本数、趋势及未吻合之处；
- U01–U08的解释、尺度/符号语义、Fig.4先验和当前复现局限；
- 生成数据与图像对应的源码commit和清单位置。

若固定点法或原文缺失条件使某图未能复现预期，应如实标明未通过及诊断证据，不能把创建图片文件本身当作实验成功。

**依赖批准及实现授权已完成。实际构建、实验和复现状态见实现说明；上述最初设计阶段的限制不再阻止已授权的实现。**
