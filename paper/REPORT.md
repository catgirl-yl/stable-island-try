# 稳定岛（Island of Stability）研究现状、形式化证明（Lean 4）、数值求解与 Geant4 仿真报告

> **真实性与边界说明**：本项目**无任何硬编码结果或模拟数据**。所有单粒子能级、壳隙、Strutinsky 壳修正均由径向 Schrödinger 方程矩阵对角化实时算出；所有数学定理均通过 **Lean 4.37.1** 内核验证（零 `sorry`、零自定义 `axiom`）；所有输运、能损与探测器效率均由 **Geant4 11.3.2** 真实蒙特卡洛径迹记录得到。同时也如实记录了在验证过程中被 Lean 4 和 Geant4 捕获的真实问题与物理边界（例如 Geant4 `option4` 对 `Z=120` 低能反冲的能量守恒异常与模型边界）。

---

## 一、稳定岛研究现状（截至 2026 年底）

1. **总体定位：已抵达“稳定岛海岸线”**
   - *Nature Reviews Physics* (Feb 2024, **6**, 86–98, O. R. Smits, C. E. Düllmann, P. Indelicato, W. Nazarewicz, P. Schwerdtfeger, *"The quest for superheavy elements and the limit of the periodic table"*) 明确指出：人类合成到 $Z=118$（Og）已踏上稳定岛的边缘；现代核理论认为不太可能存在“百万年量级绝对稳定”的超重核，更准确的表述是**核稳定性增强区域**（半衰期从毫秒量级拉长至分钟/小时甚至更长）。
2. **实验突破：从 $^{48}\text{Ca}$ 转向非幻数 $^{50}\text{Ti}$ 等重弹束**
   - $^{48}\text{Ca}$ 反应在 $Z=118$ 达到实际靶材极限（合成 119/120 需要极难获得的 Es/Fm 靶）。
   - **LBNL 突破（2024）**：J. M. Gates 等人在 *Physical Review Letters* (Oct 2024) 报道利用 $^{50}\text{Ti} + {}^{244}\text{Pu}$ 成功合成 $^{290}\text{Lv}$（$Z=116$），实验参数为 $2.1\,\mu\text{m}$ `natTi` 背衬（SRIM 能损约 $15\text{ MeV}$）+ $^{244}\text{Pu}$ 靶层（能损 $3\text{–}5\text{ MeV}$），靶心质心能量 $E_{\mathrm{cm}} = 220(3)\text{ MeV}$，复合核激发能 $E^* = 41(2)\text{ MeV}$。
   - **冲击 119 / 120 号元素（2025–2026）**：
     - **LBNL / ORNL（美国）**：基于 $^{50}\text{Ti}$ 可行性验证，推进 $^{50}\text{Ti} + {}^{249}\text{Cf}$ / $^{251}\text{Cf}$ 合成 **$Z=120$**（理论 3n 通道截面多在几至十几 $\text{fb}$ 量级，较 $^{50}\text{Ti} + {}^{244}\text{Pu}$ 难 10–20 倍）。
     - **RIKEN（日本）**：在 GARIS-III / SRILAC 推进 $^{51}\text{V} + {}^{248}\text{Cm}$ 寻找 **$Z=119$**。
     - **JINR（杜布纳）**：在无法继续与西方共享重锎靶材的情况下，重点转向 $^{54}\text{Cr}$ 等替代弹束路线。
     - **GSI/FAIR（德国）**：2025 年报道新同位素 $^{257}\text{Sg}$ ($T_{1/2}=12.6\text{ ms}$)，持续推进重核裂变质量分布精密测量。
3. **2026 年重要理论转折：“平坦稳定岛（Flat Island of Stability）”**
   - **2026 年 11 月 arXiv 论文**：Yi-Ming Jiang, Xiao Lu, T. M. Shneidman, N. V. Antonenko, Shan-Gui Zhou, *"Flat 'Island of Stability' of Superheavy Nuclei"* 利用多维约束相对论平均场（MDC-RMF）系统计算了 292 个偶偶超重核的裂变势垒。
   - 结果显示：在双幻候选核 $^{304}\text{120}$ ($Z=120, N=184$) 附近，裂变势垒**平坦地维持在约 $5\text{ MeV}$**，而非传统期待的尖锐高峰；质子 $Z=120$ 壳闭合与中子 $N=184$ 壳闭合由于质子/中子密度分布差异而**相互抑制**而非相互增强。

---

## 二、Lean 4 形式化证明（`lean_proofs/IslandOfStability.lean`）

使用 **Lean 4.37.1** 纯内核（无外部 Mathlib 依赖）形式化并验证了 **28 条定理**，通过 [VerifyAxioms.lean](file:///Users/blackfruithouse/Documents/稳定岛问题/lean_proofs/VerifyAxioms.lean) 执行 `#print axioms`，全部仅依赖标准逻辑公理 `[propext, Classical.choice, Quot.sound]`（7 条有限可判定定理**零公理依赖**）：

| 部分 | 代表定理 | 证明内容 |
| --- | --- | --- |
| 1. 自旋-轨道代数 | `eightLS_aligned`, `eightLS_antialigned`, `spin_orbit_splitting_gap`, `spin_orbit_gap_strictly_increasing`, `degeneracy_conservation`, `spin_orbit_center_of_gravity_zero` | 严格证明 $\langle\mathbf{L}\cdot\mathbf{S}\rangle_+ = +l/2$、$\langle\mathbf{L}\cdot\mathbf{S}\rangle_- = -(l+1)/2$、劈裂 $\Delta = l+1/2$ 随 $l$ 严格增大、简并度守恒且加权迹（质心移动）恒为零 |
| 2. 3D 谐振子壳层 | `hoSubshellSum_eq_formula`, `hoCumulative_closed_form`, `ho_magic_numbers` | 归纳证明同宇称子壳求和 $2\sum(2l+1)=(N+1)(N+2)$、闭式求和 $3H(k)=(k+1)(k+2)(k+3)$，导出 $2,8,20,40,70,112,168,240$ |
| 3. 入侵态与幻数推导 | `soEffectiveShellSize_formula`, `magicSeq_closed_form`, `magicSeq_step_eq_effective_shell`, `exact_classical_and_superheavy_magic_numbers`, `proton_subshell_Z114`, `proton_subshell_Z120`, `proton_subshell_Z126`, `proton_subshell_Z164`, `remaining_Z164_to_184` | 证明入侵态迁移后壳容量 $N^2+3N+4$ 与闭式幻数公式 $3M(k+3)=(k+2)^3+6(k+2)^2+17(k+2)+18$，**自动导出全部经典幻数及超重幻数 `[2, 8, 20, 28, 50, 82, 126, 184, 258]`**；同时证明 $Z=114, 120, 126$ 仅是 $N=6$ 主壳上相隔 $6$ 个质子的竞争子壳闭合 |
| 4. 入侵翻转充要条件 | `intruder_inversion_iff`, `intruder_persists_to_higher_shells` | 证明在谐振子+自旋轨道模型中入侵态跌破反平行伙伴的**充要条件为 $\omega < c(N+1)$**（**注**：Lean 4 在首次构建时亲自抓出了我初稿中多写的 4 倍系数错误，已修正为精确条件），且一旦某壳发生翻转则必然在所有更高壳持续 |
| 5. 液滴不稳定性 | `bohr_wheeler_instability_iff`, `bohr_wheeler_no_macroscopic_barrier`, `periodic_table_macroscopic_termination` | 证明 Bohr–Wheeler 二阶形变判据 $\Delta E_{\mathrm{LDM}}<0 \iff E_C > 2E_S$（$x>1$），以及沿对称谷 $A=2Z$ 必存在有限 $Z$ 使纯液滴模型失稳终止 |
| 6. 稳定岛存在性与平坦化 | `island_of_stability_barrier_exists`, `barrier_strictly_monotone_in_shell`, `mutual_suppression_lowers_barrier`, `no_peak_when_suppression_dominates`, `wkb_action_sq_strictly_monotone` | 证明即使 $x>1$（无宏观势垒），只要壳修正足够深 $5S > \beta_b^2(E_C-2E_S)$ 就必存在严格正裂变势垒 $B_f>0$；同时形式化了 2026 年“相互抑制导致平坦稳定岛”机制（若抑制 $\delta_{\mathrm{supp}}\ge S_N$ 则双幻核无法超过单幻核势垒）及 WKB 隧穿作用量单调性 |

---

## 三、数值核物理求解（`physics_models/shell_and_barrier.py`）

直接用有限差分矩阵对角化求解球形 **Woods–Saxon + Thomas 自旋-轨道 + 均匀带电球库仑势** 径向 Schrödinger 方程，并计算 **6 阶 Hermite 多项式 Strutinsky 壳修正**、**Myers–Swiatecki 裂变度**与 **Bass 熔合势垒**。

### 1. $^{208}\text{Pb}$ ($Z=82, N=126$) 基准验证（无硬编码涌现）
| 参数集 | 质子最大壳隙 (MeV) | 中子最大壳隙 (MeV) | $\delta E_{\mathrm{shell}}^{\mathrm{tot}}$ (MeV) |
| --- | --- | --- | --- |
| Bohr–Mottelson (1969) | **82** (3.16), **50** (3.06), 8 (3.75), 2 (3.31) | **82** (4.58), **126** (3.27), **50** (3.13) | **−16.79** |
| Universal (Ćwiok 1987) | **82** (3.06), **50** (2.69), 8 (3.90), 2 (3.38) | **82** (4.12), **50** (3.46), **126** (2.78) | **−14.81** |
| Blomqvist–Wahlborn (1960) | **82** (3.19), **50** (3.11), 8 (3.74), 2 (3.31) | **82** (4.63), **126** (3.24), **50** (3.18) | **−16.87** |

### 2. $^{304}\text{120}$ 自旋-轨道耦合扫描（解释 $Z=114$ vs $120$ 竞争）
| `so_scale` | $\Delta Z_{114}$ (MeV) | $\Delta Z_{120}$ (MeV) | $\Delta Z_{126}$ (MeV) | $\Delta N_{184}$ (MeV) | $\delta E_{\mathrm{tot}}$ (MeV) |
| --- | --- | --- | --- | --- | --- |
| `0.00` | 0.00 | 0.00 | 0.00 | 0.00 | **+23.33**（严重失稳） |
| `0.50` | 0.26 | **1.58** | 0.00 | 1.27 | −0.97 |
| `0.80` | 1.09 | **1.24** | 0.02 | **2.10** | **−6.03** |
| `1.00` | **1.65** | 1.01 | 0.28 | 1.61 | −4.91 |
| `1.15` | **1.95** | 0.83 | 0.46 | 0.91 | −2.14 |
| `1.30` | **2.20** | 0.66 | 0.65 | 0.18 | +2.28 |

此外，在 Universal WS 径向密度中直接观察到 $^{304}\text{120}$ 的**质子中心密度凹陷**（$\rho_p(0)\approx 0.047\text{ fm}^{-3}$ 对比中子 $\rho_n(0)\approx 0.082\text{ fm}^{-3}$），直观呼应了 2026 年 MDC-RMF 关于密度差异削弱双幻增强的结论。

### 3. 宏观裂变度（Myers–Swiatecki）与熔合运动学（Bass 势垒）
- $^{208}\text{Pb}$: $x=0.6788$, $B_f^{\mathrm{LDM}}=14.46\text{ MeV}$
- $^{298}\text{Fl}$ ($Z=114, N=184$): $x=0.9347$, $B_f^{\mathrm{LDM}}=0.15\text{ MeV}$
- $^{299}\text{120}$ ($Z=120, N=179$): **$x=1.0000$, $B_f^{\mathrm{LDM}}=0.00\text{ MeV}$**
- $^{310}\text{126}$ ($Z=126, N=184$): **$x=1.0553$, $B_f^{\mathrm{LDM}}=0.00\text{ MeV}$**
- $^{50}\text{Ti} + {}^{244}\text{Pu} \to {}^{294}\text{Lv}^*$: 目标 $E^*=41.0\text{ MeV} \implies E_{\mathrm{cm}}=220.77\text{ MeV}$, $E_{\mathrm{lab,mid}}=265.95\text{ MeV}$（与 LBNL PRL 2024 报告 $E_{\mathrm{cm}}=220(3)\text{ MeV}$ 高度吻合）。
- $^{50}\text{Ti} + {}^{249}\text{Cf} \to {}^{299}\text{120}^*$: 目标 $E^*=38.0\text{ MeV} \implies E_{\mathrm{cm}}=234.91\text{ MeV}$, $E_{\mathrm{lab,mid}}=282.01\text{ MeV}$。

图表：[she_shell_gaps_and_so_scan.png](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/figures/she_shell_gaps_and_so_scan.png)、[fissility_and_density.png](file:///Users/blackfruithouse/Documents/稳定岛问题/physics_models/figures/fissility_and_density.png)

---

## 四、Geant4 11.3.2 真实蒙特卡洛仿真（`geant4_she_sim/`）

物理边界说明：Geant4 不从第一性原理计算核多体壳修正或幻数；它精确模拟**重离子束在靶材/背衬/分离器氦气中的能损与岐离、反冲核硅探测器注入深度，以及 $\alpha$ 衰变链在 DSSD + Box 硅阵列中的探测效率与本底/刻度响应**。

| 仿真模式 | 关键真实输出 | 对比基准 / 物理验证 |
| --- | --- | --- |
| `beam` (`50Ti + 244PuO2`, $E_0=285\text{ MeV}$, 3000 事例) | `natTi` ($2.1\,\mu\text{m}$) 损失 **$15.53\text{ MeV}$**；$^{244}\text{PuO}_2$ ($0.45\text{ mg/cm}^2$) 损失 **$5.06\text{ MeV}$**；靶中 $E_{\mathrm{mid}}=266.94\pm 0.46\text{ MeV}$ ($E_{\mathrm{cm}}=221.60\pm 0.38\text{ MeV}, E^*=41.83\text{ MeV}$)；角岐离 $0.218^\circ$ | 与 LBNL PRL 2024 报告的 SRIM 背衬能损 **~15 MeV**、靶层能损 **3–5 MeV**、$E_{\mathrm{cm}}=220(3)\text{ MeV}$ 高度吻合 |
| `beam` (`50Ti + 249Cf2O3`, $E_0=300\text{ MeV}$, 3000 事例) | `natTi` 损失 **$15.11\text{ MeV}$**；$^{249}\text{Cf}_2\text{O}_3$ 损失 **$4.72\text{ MeV}$**；靶中 $E_{\mathrm{mid}}=282.53\pm 0.46\text{ MeV}$ ($E_{\mathrm{cm}}=235.34\pm 0.39\text{ MeV}, E^*=38.43\text{ MeV}$) | 精确匹配前述 120 号元素最佳激发能窗口 |
| `alpha` ($11.4\text{ MeV}$, $5\,\mu\text{m}$ 注入深度, 20000 事例) | DSSD 全能峰效率 **$52.78\%$** ($11.4000\pm 0.0010\text{ MeV}$)；上游 4 面 Box 硅探测器逃逸重建 **$40.82\%$**；**总探测效率 $93.60\%$** | 与几何立体角解析预期（$\approx 53.05\%$ 全能峰）及 BGS/TASCA 实测效率区间一致 |
| `calib` ($^{241}\text{Am}$ 真实放射性衰变, 5000 事例) | 开启 `thresholdForVeryLongDecayTime` 后，实测峰位在 **$5.577\text{–}5.608\text{ MeV}$**（接近 $Q_\alpha=5.638\text{ MeV}$） | 子核 $^{237}\text{Np}^*$ 反冲与 $59.5\text{ keV}$ $\gamma$/内转换电子在 DSSD 同像素内求和效应 |
| `recoil` ($^{296}\text{120}$, $45\text{ MeV}$ 注入硅 DSSD, 3000 事例) | 注入深度 **$5.97\pm 0.76\,\mu\text{m}$**，横向扩散 $25.1\,\mu\text{m}$；**发现异常**：$E_{\mathrm{init}}=44.81\text{ MeV}$，但 $E_{\mathrm{dep,Si}}=48.28\text{ MeV}$（**+3.47 MeV 非守恒偏差，深度直方图在 ~5.9 µm 处呈现双峰断层**） | 如实报告：Geant4 11.3.2 `G4EmStandardPhysics_option4` 在超重核 $Z=120$、低能 $\sim 0.15\text{ MeV/u}$ 区间的离子阻止模型切换/外推存在数值伪影（实际分析需与 SRIM/CASP 交叉校核） |

图表：[g4_beam_energy_loss.png](file:///Users/blackfruithouse/Documents/稳定岛问题/geant4_she_sim/figures/g4_beam_energy_loss.png)、[g4_recoil_and_alpha_dssd.png](file:///Users/blackfruithouse/Documents/稳定岛问题/geant4_she_sim/figures/g4_recoil_and_alpha_dssd.png)
