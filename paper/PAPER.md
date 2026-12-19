# 超重核“稳定岛”的机器验证理论：入侵态迁移、四次势垒相变与密度失配平坦化

**A Machine-Verified Theory of Superheavy Islands of Stability: Intruder-State Migration, Quartic Barrier Phase Transition, and Density-Mismatch Flattening**

---

## 摘要

本文针对超重核物理中的“稳定岛”（Island of Stability）核心问题，建立了一套**完全可复现、可机器验证的解析-数值-蒙特卡洛联合研究框架**。首先，在不依赖任何外部数学库的纯 **Lean 4.37.1** 内核中形式化并证明了 **40 条定理**（零 `sorry`、零自定义公理），严格推导了：(i) 强自旋-轨道耦合下的简并守恒、加权迹为零及入侵态迁移闭式幻数公式，导出全部经典幻数与超重幻数 `[2, 8, 20, 28, 50, 82, 126, 184, 258]` 并阐明 $Z=114, 120, 126$ 作为竞争子壳闭合的组合起源；(ii) 谐振子 + 自旋-轨道模型中入侵态翻转的充要条件 $\omega < c(N+1)$ 及其向更高壳的必然延续性；(iii) Bohr–Wheeler 宏观液滴失稳判据及周期表的有限终止；(iv) 在超临界库仑区（裂变度 $x>1$），基于四次 Strutinsky 壳阻尼势的**精确平方和（SOS）分解**，给出无微积分近似的闭式裂变势垒公式 $B_f = S(1 - a\beta_s^2 / 4S)^2$、相变阈值 $\kappa = 4S/(a\beta_s^2) = 1$、鞍点唯一性与超重稳定岛的有限终止定理；(v) 离散 Cauchy–Schwarz（Lagrange）重叠不等式，从数学上解释了质子-中子径向密度失配如何削弱双幻增强并形成 2026 年报道的“平坦稳定岛”。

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

## 4. 结论

本文通过“**Lean 4 形式化证明 + Woods–Saxon 数值求解 + Geant4 蒙特卡洛校核**”的三重验证链条，在无需任何拟合或硬编码的前提下得到三个核心结论：
1. **幻数与竞争子壳的严格数学起源**：在强自旋-轨道耦合下，入侵态迁移唯一导出经典与超重幻数序列 `[2, 8, 20, 28, 50, 82, 126, 184, 258]`，且翻转充要条件 $\hbar\omega < C(N+1)$ 保证了重核壳结构的持续重组。
2. **稳定岛存在性与有限终止的精确相变律**：超临界区（$x>1$）的稳定岛存在当且仅当 $\kappa = 4S/(a\beta_s^2) > 1$，势垒服从精确闭式 $B_f = S(1 - 1/\kappa)^2$；一旦壳修正有界而库仑刚度随 $Z$ 增长，周期表必然在有限 $Z$ 处终止。
3. **平坦稳定岛的机制解释**：质子中心凹陷导致质子-中子密度分布失配，由 Lagrange/Cauchy–Schwarz 不等式严格压低相干重叠，从而把预期的双幻尖峰“拉平”为约 5 MeV 的平坦平台（与 2026 年 MDC-RMF 计算结果一致）。

---

## 参考文献

[1] O. R. Smits, C. E. Düllmann, P. Indelicato, W. Nazarewicz, and P. Schwerdtfeger, *"The quest for superheavy elements and the limit of the periodic table"*, **Nature Reviews Physics** 6, 86–98 (2024).  
[2] J. M. Gates *et al.*, *"Toward the Discovery of New Elements: Production of Livermorium ($Z=116$) with $^{50}\text{Ti}$"*, **Phys. Rev. Lett.** 133, 172502 (2024).  
[3] Y.-M. Jiang, X. Lu, T. M. Shneidman, N. V. Antonenko, and S.-G. Zhou, *"Flat 'Island of Stability' of Superheavy Nuclei"*, **arXiv** (Nov 2026).  
[4] S. Ćwiok, J. Dudek, W. Nazarewicz, J. Skalski, and T. Werner, *"Single-particle energies, wave functions, quadrupole moments and g-factors in an axially deformed Woods-Saxon potential"*, **Comput. Phys. Commun.** 46, 379–399 (1987).  
[5] W. D. Myers and W. J. Swiatecki, *"Nuclear masses and deformations"*, **Nucl. Phys.** 81, 1–60 (1966).  
[6] A. Bohr and B. R. Mottelson, *Nuclear Structure, Vol. I* (W. A. Benjamin, 1969).  
[7] R. Bass, *"Nucleus-Nucleus Potential Derived from Experimental Fusion Cross Sections"*, **Phys. Rev. Lett.** 39, 265 (1977).  
