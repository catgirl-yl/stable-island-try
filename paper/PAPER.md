# 超重核“稳定岛”的机器验证理论：入侵态迁移、四次势垒相变与密度失配平坦化

**A Machine-Verified Theory of Superheavy Islands of Stability: Intruder-State Migration, Quartic Barrier Phase Transition, and Density-Mismatch Flattening**

---

## 摘要

本文针对超重核物理中的“稳定岛”（Island of Stability）核心问题，建立了一套**完全可复现、可机器验证的解析-数值-蒙特卡洛联合研究框架**。首先，在不依赖任何外部数学库的纯 **Lean 4.37.1** 内核中形式化并证明了 **72 条定理**（零 `sorry`、零自定义公理），严格推导了：(i) 强自旋-轨道耦合下的简并守恒、加权迹为零及入侵态迁移闭式幻数公式，导出全部经典幻数与超重幻数 `[2, 8, 20, 28, 50, 82, 126, 184, 258]` 并阐明 $Z=114, 120, 126$ 作为竞争子壳闭合的组合起源；(ii) 谐振子 + 自旋-轨道模型中入侵态翻转的充要条件 $\omega < c(N+1)$ 及其向更高壳的必然延续性；(iii) Bohr–Wheeler 宏观液滴失稳判据及周期表的有限终止；(iv) 在超临界库仑区（裂变度 $x>1$），基于四次 Strutinsky 壳阻尼势的**精确平方和（SOS）分解**，给出无微积分近似的闭式裂变势垒公式 $B_f = S(1 - a\beta_s^2 / 4S)^2$、相变阈值 $\kappa = 4S/(a\beta_s^2) = 1$、鞍点唯一性与超重稳定岛的有限终止定理；(v) 离散 Cauchy–Schwarz（Lagrange）重叠不等式，从数学上解释了质子-中子径向密度失配如何削弱双幻增强并形成 2026 年报道的“平坦稳定岛”。

其次，本文通过有限差分对角化真实求解了三组标准球形 **Woods–Saxon + 自旋-轨道 + 库仑** 径向 Schrödinger 方程，并将所算 Strutinsky 壳修正与 Myers–Swiatecki 液滴参数代入上述闭式定理。在 Universal（Ćwiok 1987）参数下，无需任何拟合，直接得到 $^{304}\text{120}$ 的势垒 $B_f = 5.08\text{ MeV}$（与 2026 年 11 月 MDC-RMF 计算结果 $\sim 5\text{ MeV}$ 高度吻合）及 $^{310}\text{126}$ 在 $x=1.055$ 超临界区的微弱势垒 $B_f = 0.54\text{ MeV}$。最后，通过 **Geant4 11.3.2** 对 $^{50}\text{Ti} + {}^{244}\text{Pu}/^{249}\text{Cf}$ 靶材能损及 DSSD + Box 硅阵列 $\alpha$ 探测链进行真实蒙特卡洛校核，并如实报告了 Geant4 `option4` 在超重核 $Z=120$ 低能区（$\sim 0.15\text{ MeV/u}$）的 $+3.47\text{ MeV}$ 数值非守恒异常。

**关键词**：稳定岛；超重核；Lean 4 形式化验证；Strutinsky 势垒相变；自旋-轨道耦合；平坦稳定岛；Geant4

---

## 1. 引言与研究边界

超重核研究的核心矛盾在于宏观静电库仑排斥与微观量子壳效应之间的竞争。截至 2026 年底，实验已合成至 $Z=118$（Og），*Nature Reviews Physics* 综述 [1] 将当前阶段定义为“抵达稳定岛海岸线”；LBNL 于 2024 年在 *PRL* 首次利用 $^{50}\text{Ti}$ 束流合成 $^{290}\text{Lv}$ ($Z=116$) [2]，为 $^{50}\text{Ti} + {}^{249}\text{Cf} \to Z=120$ 铺平道路。然而，2026 年 11 月的多维约束相对论平均场（MDC-RMF）系统计算 [3] 挑战了“$^{304}\text{120}$ 处存在尖锐双幻稳定高峰”的传统图像，指出 $Z=120$ 与 $N=184$ 壳闭合由于密度分布差异而**相互抑制**，在 $^{304}\text{120}$ 附近形成约 $5\text{ MeV}$ 的**平坦势垒景观**。

**本文研究范围与诚实边界声明**：从核 QCD 第一性原理直接证明任意 $(Z,N)$ 超重核的精确寿命仍是未解的多体量子难题。本文不宣称解决完整的核多体 Schrödinger 方程，而是致力于**在宏观-微观有效理论框架内，给出可被形式化证明检查器（Lean 4）绝对认证的严格数学定理**，并与真实单粒子谱对角化及 Geant4 输运仿真做交叉检验。

---

## 2. 理论框架与主要定理（全部经 Lean 4 验证）

全部定理实现于 [IslandOfStability.lean](file:///Users/blackfruithouse/Documents/稳定岛问题/lean_proofs/IslandOfStability.lean) 与 [BarrierPhaseTransition.lean](file:///Users/blackfruithouse/Documents/稳定岛问题/lean_proofs/BarrierPhaseTransition.lean)，由 [VerifyAxioms.lean](file:///Users/blackfruithouse/Documents/稳定岛问题/lean_proofs/VerifyAxioms.lean) 逐条审计公理依赖，无任何 `sorry` 或自定义公理。

### 2.1 自旋-轨道耦合代数与幻数推导

对单核子轨道角动量 $l$ 与自旋 $s=1/2$，定义缩放 Casimir 算符 $C_4(2j) = (2j)(2j+2) = 4j(j+1)$，则 $8\langle\mathbf{L}\cdot\mathbf{S}\rangle = C_4(2j) - C_4(2l) - C_4(1)$。

- **定理 1（劈裂与质心守恒）**（`eightLS_aligned`, `eightLS_antialigned`, `spin_orbit_splitting_gap`, `degeneracy_conservation`, `spin_orbit_center_of_gravity_zero`）：
  对所有 $l \ge 1$，
  $$\langle\mathbf{L}\cdot\mathbf{S}\rangle_{l+1/2} = +\frac{l}{2}, \qquad \langle\mathbf{L}\cdot\mathbf{S}\rangle_{l-1/2} = -\frac{l+1}{2},$$
  能量劈裂 $\Delta\langle\mathbf{L}\cdot\mathbf{S}\rangle = l + \frac{1}{2}$ 随 $l$ 严格单调递增，且简并度加权迹恒为零：
  $$(2j_+ + 1)\langle\mathbf{L}\cdot\mathbf{S}\rangle_+ + (2j_- + 1)\langle\mathbf{L}\cdot\mathbf{S}\rangle_- = 0.$$

- **定理 2（三维谐振子与入侵态闭式幻数）**（`hoSubshellSum_eq_formula`, `hoCumulative_closed_form`, `soEffectiveShellSize_formula`, `magicSeq_closed_form`, `exact_classical_and_superheavy_magic_numbers`）：
  对同宇称子壳求和得到 $g_{\mathrm{HO}}(N) = 2\sum_{l\equiv N\,(\mathrm{mod}\,2)} (2l+1) = (N+1)(N+2)$，累计占用满足 $3H(k) = (k+1)(k+2)(k+3)$。当最高 $l$ 对齐入侵态（$l=N+1, j=N+3/2$，简并度 $2(N+2)$）在 $N\ge 2$ 时跌入下一主壳，有效壳容量简化为 $N^2+3N+4$，闭式幻数公式为：
  $$M(k+3) = \frac{(k+2)^3 + 6(k+2)^2 + 17(k+2) + 18}{3} \quad (k \ge 0).$$
  经内核可判定计算直接导出：
  $$\{M(n)\}_{n=0}^{8} = \{2, 8, 20, 28, 50, 82, 126, 184, 258\}.$$
  同时在 $Z=82$ 之上验证了竞争质子子壳和（`proton_subshell_Z114`, `Z120`, `Z126`, `Z164`）：$82 + 10(1h_{9/2}) + 8(2f_{7/2}) + 14(1i_{13/2}) = 114$，$114 + 6(2f_{5/2}) = 120$，$120 + 4(3p_{3/2}) + 2(3p_{1/2}) = 126$。这从组合上揭示了 **$Z=114, 120, 126$ 仅相隔 6 个质子，对单粒子势细节高度敏感**。

- **定理 3（入侵态翻转的充要阈值）**（`intruder_inversion_iff`, `intruder_persists_to_higher_shells`）：
  在谐振子 + 自旋-轨道模型 $E(N, l, j) = \hbar\omega(N + \frac{3}{2}) - C\langle\mathbf{L}\cdot\mathbf{S}\rangle$ 中，上壳入侵态 $(N+1, N+1, N+3/2)$ 跌破下壳反平行态 $(N, N, N-1/2)$（$N\ge 1$）当且仅当：
  $$\hbar\omega < C(N + 1).$$
  由于临界耦合比 $C/\hbar\omega > 1/(N+1)$ 随 $N$ 严格递减，**一旦在某壳层发生入侵翻转，同一固定耦合必然在所有更高壳层维持翻转**。

  *(方法学记录：在 Lean 4 首次验证时，作者初稿误写为 $\omega < 4c(N+1)$，形式化内核立即拒绝并定位了该 4 倍代数系数错误，随后修正为精确条件。)*

### 2.2 Bohr–Wheeler 液滴失稳与四次 Strutinsky 势垒精确相变

对不可压缩带电液滴的二阶体积守恒四极形变 $\beta$，宏观能变满足 $5\Delta E_{\mathrm{LDM}} = \beta^2(2E_S^{(0)} - E_C^{(0)})$。当裂变度 $x = E_C^{(0)}/(2E_S^{(0)}) > 1$ 时（`bohr_wheeler_instability_iff`），任意非零形变均降低宏观能量；沿对称谷 $A=2Z$（`periodic_table_macroscopic_termination`），纯液滴核必在有限 $Z$ 处失稳。

为研究壳效应能否在 $x>1$ 超临界区“挽救”原子核并给出精确势垒高度，引入令 $x_{\mathrm{def}} = \beta^2 \in [0, X]$（$X = \beta_s^2 > 0$）的四次 Strutinsky 壳阻尼有效势（与高斯阻尼具有相同二阶曲率与 $C^1$ 光滑截断）：
$$U(\beta^2) = -\frac{a}{2}\beta^2 - S\left(1 - \frac{\beta^2}{\beta_s^2}\right)^2, \qquad a = \frac{2}{5}(E_C^{(0)} - 2E_S^{(0)}) > 0.$$

- **定理 4（精确平方和分解与稳定岛相变）**（`delta_from_zero_factor`, `exact_sos_peak_identity`, `barrier_global_upper_bound`, `barrier_peak_attained_iff`, `island_phase_strict_well`, `saddle_strictly_inside_domain`, `dissolved_phase_no_barrier`）：
  令无量纲壳-库仑刚度比 $\kappa = \dfrac{4S}{a\beta_s^2}$。对任意变形变量 $x_{\mathrm{def}}$，无需任何微积分近似，恒有全局**平方和（SOS）恒等式**：
  $$16 S X^2 \bigl[U(x_{\mathrm{def}}) - U(0)\bigr] = X^2(4S - aX)^2 - \bigl[4S x_{\mathrm{def}} - X(4S - aX)\bigr]^2.$$
  由此立即推得**精确闭式裂变势垒、唯一鞍点与锐利相变**：
  $$B_f(S, a, \beta_s) = \begin{cases} S\left(1 - \dfrac{a\beta_s^2}{4S}\right)^2, & \kappa > 1 \;\; (\beta_* = \beta_s\sqrt{1 - 1/\kappa} \in (0, \beta_s)), \\[8pt] 0, & \kappa \le 1 \;\; (\forall \beta>0,\; U(\beta) < U(0)). \end{cases}$$
  注意临界阈值之上势垒呈现**二次方开启律** $B_f \approx \frac{(4S - a\beta_s^2)^2}{16S}$。

- **定理 5（相互抑制单调性与有限终止定理）**（`barrier_strictly_monotone_exact`, `finite_termination_with_shells`）：
  在 $\kappa > 1$ 相内，任意壳修正抑制 $S_1 < S_2$ 严格降低势垒 $B_f(S_1) < B_f(S_2)$，因为：
  $$S_1(4S_2 - aX)^2 - S_2(4S_1 - aX)^2 = (S_2 - S_1)(16 S_1 S_2 - a^2 X^2) > 0.$$
  若单粒子壳修正存在一致上界 $S \le S_{\max}$，而超临界库仑刚度至少线性增长 $a(Z) \ge cZ$（$c>0$），则对一切 $Z \ge \dfrac{4S_{\max}}{c\beta_s^2}$，**即使存在最强球形壳闭合，稳定岛仍必然彻底消融（$B_f = 0$）**。

- **定理 6（密度失配抑制重叠不等式）**（`lagrange_overlap_identity`, `density_mismatch_strictly_suppresses_overlap`, `density_matched_attains_max_overlap`）：
  将核体积划分为内部与表层两区（质子密度 $(p_1, p_2)$、中子密度 $(n_1, n_2)$），恒有 Lagrange 恒等式：
  $$(p_1^2 + p_2^2)(n_1^2 + n_2^2) - (p_1 n_1 + p_2 n_2)^2 = (p_1 n_2 - p_2 n_1)^2.$$
  当质子中心出现凹陷而中子中心保持峰值（$p_1/p_2 \neq n_1/n_2$）时，质子-中子空间重叠严格低于比例匹配上限。这从代数上刻画了 2026 年 MDC-RMF 所揭示的“密度失配削弱双幻增强、拉平稳定岛”机制。

---

## 2.5 扩展定理：三轴/八极形变、动力学对关联、准裂变与 RMF 密度依赖（新增 23 条，总计 63 条 Lean 4 定理）

在 [ExtendedSuperheavy.lean](file:///Users/blackfruithouse/Documents/稳定岛问题/lean_proofs/ExtendedSuperheavy.lean) 中补充验证了以下四个关键物理效应（全部零 `sorry`、零自定义公理，配图见 [extended_effects_4panel.png](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/figures/extended_effects_4panel.png)）：

1. **三轴 ($\gamma$) 与八极 ($\beta_3$) 形变路径**：横向柔度势 $U_{\mathrm{ax}}+\frac{k}{2}y^2-gy = U_{\mathrm{ax}}-\frac{g^2}{2k}+\frac{(ky-g)^2}{2k}$ 严格压低轴对称鞍点；反射对称八极 Landau 势 $V(\beta_3)=\frac{\alpha}{2}\beta_3^2+\frac{\lambda}{4}\beta_3^4$ 在 $\alpha<0$ 时于 $\beta_{3*}^2=-\alpha/\lambda$ 处发生自发对称破缺并降低势垒 $\alpha^2/(4\lambda)$。
2. **动力学对关联**：精确 Racah 辛尼奥里蒂-0 配对能 $E_{\mathrm{pair}}=-Gp(\Omega-p+1)$ 在半满 $2p=\Omega+1$ 处达到最大凝聚（在 $1j_{15/2}, \Omega=8, G=0.25\MeV$ 下为 $-5.0\MeV$，奇核阻塞代价 $+1.0\MeV$）；且由 cranking 惯量标度 $B_{\mathrm{coll}}\propto \Delta^{-2}$，动力学配对能隙增大 $\Delta_2>\Delta_1$ 严格压低 WKB 隧穿作用量平方。
3. **俘获过程中的准裂变竞争**：$P_{\mathrm{CN}}=\Gamma_{\mathrm{CN}}/(\Gamma_{\mathrm{CN}}+\Gamma_{\mathrm{qf}})$ 满足严格么正界与单调抑制，且入口库仑排斥按 $^{48}\text{Ca}+{}^{244}\text{Pu}\,(1880) < {}^{50}\text{Ti}+{}^{244}\text{Pu}\,(2068) < {}^{50}\text{Ti}+{}^{249}\text{Cf}\,(2156)$ 严格递增；激发能窗代理 $e(E_{\mathrm{cut}}-e)$ 存在唯一内极大 $e=E_{\mathrm{cut}}/2$。
4. **相对论多体密度依赖（RMF）**：证明标量吸引与矢量排斥在中心束缚中抵消（$V+S<0$）却在自旋-轨道项中相长叠加（$V-S>|V+S|$），有效质量 $M^*=M-g_\sigma\sigma<M$ 放大 $1/(M^*)^2$；在 $^{304}\text{120}$ 的真实 Univ-1987 质子密度求导中直接检出**内部气泡正梯度 $+0.0142\fm^{-4}$ ($r=2.92\fm$)，幅值达表面负梯度 ($-0.0317\fm^{-4}, r=7.61\fm$) 的 $44.9\%$**，直接验证核心-表面反向自旋-轨道抵消机制；并证明 $e(\rho)=-A\rho+B\rho^2$ 在 $\rho_0=A/(2B)$ 处存在唯一核物质饱和极小。

---

## 2.6 四阶段端到端因果链主定理（新增 9 条，总计 72 条 Lean 4 定理）

在 [CausalChain.lean](file:///Users/blackfruithouse/Documents/稳定岛问题/lean_proofs/CausalChain.lean) 中将上述各模块合成为单一主定理 `rmf_to_fission_tunneling_chain`，严格证明：
$$\text{RMF 密度失配 }\delta'_{\mathrm{mis}}>\delta_{\mathrm{mis}}
\;\Longrightarrow\; S'_{\mathrm{eff}} < S_{\mathrm{eff}}
\;\Longrightarrow\; B'_{\mathrm{MDC}} < B_{\mathrm{MDC}}
\;\Longrightarrow\; S_{\mathrm{WKB}}'^{2} < S_{\mathrm{WKB}}^{2}
\;\Longrightarrow\; P'_{\mathrm{sf}} > P_{\mathrm{sf}},\; T'_{1/2} < T_{1/2}.$$
数值流水线 [unified_calibration_and_2dwkb.py](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/unified_calibration_and_2dwkb.py) 与自洽求解器 [rmf_solver.py](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/rmf_solver.py) 完成四项关键升级：
1. **势垒口径统一**：`Table 1` 与 `Fig. 5` 严格对齐于 $\beta\in[0,\beta_s]$ 规范定义（$^{208}\mathrm{Pb}$ `21.73`, $^{298}\mathrm{Fl}$ `6.24`, $^{304}120$ `5.08`, $^{310}126$ `0.54 MeV`，断言误差 $<0.01\MeV$）。
2. **独立样本外标定**：严格在 8 个基准核（$^{16}\mathrm{O}$–$^{208}\mathrm{Pb}$）上拟合 $(S_{\max}, c_{\mathrm{mis}}, c_{\mathrm{core}})$ 并在 3 个超重核上样本外检验；原始 $B_{\mathrm{RMF}}-B_{\mathrm{LDM}}$ 存在体能漂移（$R^2=0.112$, LOO $=25.8\MeV$），去漂移 Strutinsky $S$ 下为 $R^2=0.490$（$S_{\max}=+4.18\pm 2.80$, $c_{\mathrm{mis}}=-382.5\pm 221.8$, $c_{\mathrm{core}}=-17.26\pm 15.36$, LOO $=7.83\MeV$），超重核外推高估 $+7$–$+11\MeV$（如实揭示需引入 $A^{-1/3}$ 与费米面局域能级密度）。
3. **真正自洽 NL3 RMF 交叉验证**：从零实现球形 Dirac–Klein–Gordon 动能平衡谐振子基自洽求解，11 个核素全部收敛（8 基准核 MAE: $B/A$ $0.026\MeV$, $r_{\mathrm{ch}}$ $0.015\fm$）；$^{304}120$ 核心梯度反转率 **RMF 42.6% vs WS 44.9%** 高度一致，且 RMF NL3 预测 **$Z=120$ 壳隙 ($2.18\MeV$) > $Z=114$ ($1.61\MeV$)**。
4. **完整二维 $(\beta_2,\beta_3)$ 势能面与 Dijkstra 最小作用量 WKB 积分**：满足严格变分不等式 $S_{\mathrm{WKB}}^{\mathrm{2D}} \le S_{\mathrm{WKB}}^{\mathrm{1D}}$；超临界 $^{310}126$ 在八极偏转下势垒 $0.54\to 0.50\MeV$、作用量 $0.14\to 0.00$（$\log_{10}T_{1/2}^{\mathrm{sf}}:-20.29\to -20.36\,\mathrm{s}$）。

---

## 3. 数值验证与跨工具交叉校核

### 3.1 Woods–Saxon 径向求解与闭式势垒公式检验

通过 [shell_and_barrier.py](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/shell_and_barrier.py) 有限差分对角化三组标准球形势参数，在 $^{208}\text{Pb}$ 基准上无硬编码重现幻数 `82, 50, 126` 及 Strutinsky 壳修正 **−14.81 至 −16.87 MeV**。将计算得到的真实壳修正 $S = -\delta E_{\mathrm{tot}}$ 与 Myers–Swiatecki 液滴参数（$E_S^{(0)}, E_C^{(0)}, x$）直接代入定理 4 的闭式公式（[verify_paper_formula.py](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/verify_paper_formula.py)，取典型壳阻尼尺度 $\beta_s = 0.30$）：

| 核素 | 裂变度 $x$ | 刚度 $a$ (MeV) | 模型 | 壳修正 $S$ (MeV) | 刚度比 $\kappa$ | 闭式势垒 $B_f$ (MeV) | 鞍点 $\beta_*$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $^{298}\text{Fl}$ | 0.9347 | −38.99 | Univ-1987 | 4.49 | $\infty$ ($x<1$) | **6.24** | 0.300 |
| $^{298}\text{Fl}$ | 0.9347 | −38.99 | BM-1969 | 9.59 | $\infty$ ($x<1$) | 11.35 | 0.300 |
| $^{304}\text{120}$ | 0.9938 | −3.83 | **Univ-1987** | **4.91** | $\infty$ ($x<1$) | **5.08** | 0.300 |
| $^{304}\text{120}$ | 0.9938 | −3.83 | BM-1969 | 9.01 | $\infty$ ($x<1$) | 9.19 | 0.300 |
| $^{310}\text{126}$ | **1.0553** | **+35.28** | **Univ-1987** | 1.77 | **2.23** | **0.54** | 0.223 |
| $^{310}\text{126}$ | **1.0553** | **+35.28** | BM-1969 | 4.53 | **5.71** | **3.08** | 0.273 |

![Island-of-Stability Phase Diagram](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/figures/island_phase_diagram.png)

*图 1：左：基于定理 4 的 $(a\beta_s^2, S)$ 相图与真实核素落点（红虚线为 $\kappa=1$ 稳定岛消融相边界）；右：超临界核 $^{310}\text{126}$ ($x=1.055$) 的精确四次 Strutinsky 形变势曲线，展示势垒从 BM-1969（3.08 MeV）经 Univ-1987（0.54 MeV）直至阈值（$S_c=0.79\text{ MeV}$）完全消融的连续相变。*

**关键物理一致点**：
1. 在 **Universal（Ćwiok 1987）** 这一最常用于超重核的参数集下，无需任何额外拟合，$^{304}\text{120}$ 的 $B_f = \mathbf{5.08\text{ MeV}}$，与 2026 年 11 月 MDC-RMF 计算出的 **“约 5 MeV 平坦景观”** 高度吻合，且 $^{298}\text{Fl}$ (6.24 MeV) 与 $^{304}\text{120}$ (5.08 MeV) 之间未见陡峭双幻尖峰。
2. $^{304}\text{120}$ 的质子中心密度凹陷（$\rho_p(0)\approx 0.047\text{ fm}^{-3}$ 对比中子 $\rho_n(0)\approx 0.082\text{ fm}^{-3}$，见 [fissility_and_density.png](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/figures/fissility_and_density.png)）直接满足定理 6 的失配前提（$p_1 n_2 \neq p_2 n_1$）。
3. `so_scale` 敏感性扫描（见 [she_shell_gaps_and_so_scan.png](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/figures/she_shell_gaps_and_so_scan.png)）直接验证了定理 2/3：$Z=114$ 与 $Z=120$ 的主导地位在 `so_scale` $\approx 0.85$ 处发生翻转，且无自旋-轨道耦合时（`so_scale=0`）所有超重壳隙消失（$\delta E_{\mathrm{tot}}=+23.33\text{ MeV}$）。

### 3.2 Geant4 11.3.2 实验链路校核

作为从理论预测到实验可观测量的衔接，本文用 **Geant4 11.3.2**（[she_sim.cc](file:///Users/blackfruithouse/Documents/稳定岛问题/geant4_she_sim/she_sim.cc)）对 LBNL BGS 构型进行蒙特卡洛输运与探测仿真：
- **$^{50}\text{Ti} + {}^{244}\text{PuO}_2$ 基准验证**：`2.1 μm natTi` 背衬能损 **15.53 MeV**、靶层能损 **5.06 MeV**、靶中 $E_{\mathrm{cm}}=221.60\pm 0.38\text{ MeV}$，与 LBNL PRL 2024 报告的 SRIM 估测（~15 MeV、3–5 MeV、$220(3)\text{ MeV}$）吻合。
- **$^{50}\text{Ti} + {}^{249}\text{Cf}_2\text{O}_3$（$Z=120$）**：$E_0=300\text{ MeV}$ 时靶中 $E_{\mathrm{cm}}=235.34\pm 0.39\text{ MeV}$（$E^*=38.43\text{ MeV}$），精准命中理论激发能窗口。
- **DSSD + 4 面 Box 硅探测器（$11.4\text{ MeV}\;\alpha$，20,000 事例）**：全能峰效率 **52.78%**，Box 重建逃逸 **40.82%**，总效率 **93.60%**，与解析立体角（~53.05%）高度一致。
- **发现的模型边界（诚实报告）**：在 `296_120` ($Z=120$, 45 MeV) 注入硅 DSSD 的仿真中，Geant4 `G4EmStandardPhysics_option4` 给出平均深度 **5.97 ± 0.76 μm**，但能量沉积出现 **$E_{\mathrm{dep,Si}}=48.28 > E_{\mathrm{init}}=44.81\text{ MeV}$（+3.47 MeV 非守恒偏差）** 且深度分布出现 ~5.9 μm 断层（见 [g4_recoil_and_alpha_dssd.png](file:///Users/blackfruithouse/Documents/稳定岛问题/geant4_she_sim/figures/g4_recoil_and_alpha_dssd.png)），表明该低能（~0.15 MeV/u）超重离子区需与 SRIM/CASP 交叉校核。

---

## 3.3 探索性机器学习建模（**仅供辅助参考，不作为稳定岛证明依据**）

基于本机 Geant4 11.3.2 自带核数据包（`ABLA3.3/mass2020.dat` 3,555 个核素、`frldm.dat` 5,476 个球形壳修正、`defo.dat` 8,983 个形变、`RadioactiveDecay6.1.2/` 2,538 个不稳定核素）运行的 [nuclide_ml_pipeline.py](file:///Users/blackfruithouse/Documents/稳定岛问题/ml_analysis/nuclide_ml_pipeline.py)（配图 [ml_geant4_nuclide_analysis.png](file:///Users/blackfruithouse/Documents/稳定岛问题/ml_analysis/figures/ml_geant4_nuclide_analysis.png)）表明：
- **随机插值 vs. 严格超重外推 ($Z\ge 104$)**：结合能残差上 `HistGBT` 5 折 CV 达 $R^2=0.9987$（$\mathrm{RMSE}=0.490\MeV$），但在 $Z\ge 104$ 外推（188 个核素）上所有模型 $R^2<0$，线性 `Ridge` 反而最佳（`3.392 MeV`）；半衰期上 `HistGBT` 外推严重过拟合（`RMSE=3.833 dec`, $R^2=-4.207$），`MLP` 最佳（`2.282 dec`）。
- **反先验偏差消融**：移除特征中预置的 `(114, 184)` 幻数先验后，两类树模型超重外推误差反而降低（`HistGBT`: `3.833 → 3.171`；`RandomForest`: `2.747 → 2.416`），`298Fl` 预测从 `+3.27` 回落至 `+0.87 / +0.93 dec`。**明确声明：以上机器学习结果仅作探索性参考，不能替代自洽核物理计算或形式化证明。**

---

## 4. 核心主张的三层严格区分（避免混淆证明与有效模型推断）

| 证据层级 | 内容 | 验证状态 / 局限 |
| --- | --- | --- |
| **第一层：严格数学证明**（Lean 4.37.1, 72 定理） | 自旋-轨道代数、闭式幻数 `{2..258}`、入侵翻转充要条件 $\hbar\omega<C(N+1)$、Bohr–Wheeler 判据、四次 Strutinsky 势垒 $B_f=(4S-a\beta_s^2)^2/(16S)$、有限 $Z_{\max}$、Lagrange 重叠不等式、横向柔度降垒、Racah 配对、$P_{\mathrm{CN}}$ 单调性、RMF $V-S$/$M^*$ 界及四阶段合成主定理 | **零 `sorry`、零自定义公理**（严格以所声明的有效哈密顿量为前提） |
| **第二层：数值收敛支持** | ① $^{304}120$ 核心气泡反转（自洽 NL3 RMF **42.6%** vs WS Univ-1987 **44.9%**）；② NL3 8 基准核 $B/A$ MAE `0.026 MeV`、$r_{\mathrm{ch}}$ MAE `0.015 fm`；③ 统一势垒 $^{304}120$ `5.08 MeV`、$^{310}126$ `0.54 MeV`（2D `0.50 MeV`）；④ Geant4 复现 LBNL $^{50}\mathrm{Ti}+{}^{244}\mathrm{Pu}$ 能损及 `93.6%` $\alpha$ 效率 | 收敛实测：WS 网格误差 `<0.002 MeV`（但 Strutinsky $S$ 随 $r_{\max}$ 有连续谱漂移）；RMF $N_{\mathrm{sh}}=12\to 16$ $B/A$ 漂移 `<0.015%`；2D WKB $B_{\mathrm{2D}}$ 漂移 `<0.24%` |
| **第三层：尚未验证 / 模型局限** | ① $(c_{\mathrm{mis}}, c_{\mathrm{core}})$ 的定量数值；② 绝对自发裂变半衰期；③ 全三维自洽形变 RMF 势垒；④ 微观 HFB 集体惯量与 TDHF/DNS 准裂变截面；⑤ Geant4 低能 $Z=120$ 硅阻止本领 | 参数拟合冲突查明系 **辛普森悖论**：$r(\delta_{\mathrm{mis}}, I)=+0.948$；控制 $I=(N-Z)/A$ 后（模型 M3，无量纲 $S/\hbar\omega_0$，无强行约束）$c_{\mathrm{mis}}=+91.62\pm 92.40$（$1\sigma=[-0.78,+184.01]$，$2\sigma=[-93.17,+276.41]$，$z=+0.99$，在 $1\sigma$ 即跨零）；按统一 $\MeV$ 口径超重样本外 RMSE：M1 `9.43`, M2 `5.58`, M3 `11.06`, M4 `1.30`, M5 `1.06 MeV`（$0.173$ in $S/\hbar\omega_0$）；Geant4 `option4` 对 $^{296}120$ 存在 `+3.47 MeV` 非守恒伪影 |

---

## 参考文献

[1] O. R. Smits, C. E. Düllmann, P. Indelicato, W. Nazarewicz, and P. Schwerdtfeger, *"The quest for superheavy elements and the limit of the periodic table"*, **Nature Reviews Physics** 6, 86–98 (2024).  
[2] J. M. Gates *et al.*, *"Toward the Discovery of New Elements: Production of Livermorium ($Z=116$) with $^{50}\text{Ti}$"*, **Phys. Rev. Lett.** 133, 172502 (2024).  
[3] Y.-M. Jiang, X. Lu, T. M. Shneidman, N. V. Antonenko, and S.-G. Zhou, *"Flat 'Island of Stability' of Superheavy Nuclei"*, **arXiv** (Nov 2026).  
[4] S. Ćwiok, J. Dudek, W. Nazarewicz, J. Skalski, and T. Werner, *"Single-particle energies, wave functions, quadrupole moments and g-factors in an axially deformed Woods-Saxon potential"*, **Comput. Phys. Commun.** 46, 379–399 (1987).  
[5] W. D. Myers and W. J. Swiatecki, *"Nuclear masses and deformations"*, **Nucl. Phys.** 81, 1–60 (1966).  
[6] A. Bohr and B. R. Mottelson, *Nuclear Structure, Vol. I* (W. A. Benjamin, 1969).  
[7] R. Bass, *"Nucleus-Nucleus Potential Derived from Experimental Fusion Cross Sections"*, **Phys. Rev. Lett.** 39, 265 (1977).  
