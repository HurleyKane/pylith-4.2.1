# IsotropicLinearGenMaxwell 核心说明（PyLith FE Kernels）

本文件介绍 [lib/pylith-4.2.1/libsrc/pylith/fekernels/IsotropicLinearGenMaxwell.hh](lib/pylith-4.2.1/libsrc/pylith/fekernels/IsotropicLinearGenMaxwell.hh) 中的核函数与物理模型。该组件实现各向同性、线性广义 Maxwell（三支路）黏弹性材料在有限元中的应力计算、状态变量更新以及平面应变/三维的残差与雅可比条目。

## 概览
- **材料模型**：广义 Maxwell（3 并行 Maxwell 支路），体积响应采用线性弹性体积模量 `bulk_modulus`，剪切响应为弹性与黏性并联组合。
- **主要参数与状态**（随单元/积分点而定）：
  - `shear_modulus`（G），`bulk_modulus`（K）
  - `maxwell_time[i]`（第 i 支路的松弛时间 $\tau_i$）
  - `shear_modulus_ratio[i]`（第 i 支路的剪切模量比例 $r_i$，满足 $\sum r_i \le 1$）
  - `viscous_strain[i]`（各支路的黏性应变张量）
  - `total_strain`（总应变张量），可选 `reference_stress`、`reference_strain`
  - `dt`（时间步长，来自常量域）

## 关键数据结构
- `IsotropicLinearGenMaxwell::Context`：聚合一次求值所需的材料参数与状态变量，包括 `shearModulus`、`bulkModulus`、`maxwellTime[3]`、`shearModulusRatio[3]`、`dt`、`viscousStrain[3]`、`totalStrain`、可选 `refStress`/`refStrain`。
- `setContext()` / `setContext_refState()`：从辅助场（aux fields）读入并组装 `Context`。

## 核心函数与用途
- `viscousStrain_asVector(...)`：根据当前应变，计算三个 Maxwell 支路的黏性应变并以向量形式输出（用于结果输出）。
- `cauchyStress(...)` / `cauchyStress_refState(...)`：在无/有参考态下计算 Cauchy 应力（新更新的黏性应变参与）。
- `cauchyStress_stateVars(...)` / `cauchyStress_refState_stateVars(...)`：使用当前状态变量（不在此函数中再更新黏性应变）计算应力，便于输出阶段。
- `shearModulusElastic(...)`：计算等效弹性剪切模量（扣除各黏性支路比例）。
- `_deviatoricStress(...)` / `_deviatoricStress_refState(...)`（私有）：计算偏应力贡献并合成总应力。

- `IsotropicLinearGenMaxwellPlaneStrain`（2D 平面应变）：
  - `f1v_infinitesimalStrain(...)` / `f1v_infinitesimalStrain_refState(...)`：装配体方程中的 f1 项（与应力相关的残差贡献）。
  - `Jf3vu_infinitesimalStrain(...)`：装配雅可比条目（线性化的刚度项）。
  - `f0l_neg_*` / `f0l_pos_*`：断层负/正面接触条件的面项核。
  - `viscousStrain_infinitesimalStrain_asVector(...)`、`cauchyStress_*_asVector(...)`：输出用的状态/应力向量化核。

- `IsotropicLinearGenMaxwell3D`（三维）：与 2D 类似，提供 3D 情况下的残差、雅可比、断层面项与输出核。

## 数学模型与公式
- **广义 Maxwell 剪切松弛模量**（偏应力部分）：
  $$
  G_{\mathrm{el}} = G\left(1 - \sum_{i=1}^{3} r_i\right),\quad
  G_{\mathrm{eff}}(\Delta t) = G\Big(\sum_{i=1}^{3} r_i\,dq_i + (1 - \sum_{i=1}^{3} r_i)\Big)
  $$
  其中 $dq_i$ 为与时间步长 $\Delta t$ 和松弛时间 $\tau_i$ 有关的离散系数（代码通过 `IsotropicLinearMaxwell::viscousStrainCoeff(dt, maxwellTime)` 计算）。

- **Cauchy 应力分解**：
  $$
  \boldsymbol{\sigma} = \underbrace{K\,\mathrm{tr}(\boldsymbol{\varepsilon})\,\mathbf{I}}_{\text{mean (体积) 部分}}\;+
  \underbrace{\boldsymbol{\sigma}^{\mathrm{dev}}}_{\text{偏部分}}
  $$

- **偏应力（无参考态）**：
  $$
  \boldsymbol{\sigma}^{\mathrm{dev}}
  = 2\,G_{\mathrm{el}}\,\boldsymbol{\varepsilon}^{\mathrm{dev}}
  + 2\,G\sum_{i=1}^{3} r_i\,\boldsymbol{\varepsilon}^{v}_i
  $$
  其中 $\boldsymbol{\varepsilon}^{\mathrm{dev}}$ 为应变的偏部分，$\boldsymbol{\varepsilon}^{v}_i$ 为第 i 支路的黏性应变。

- **偏应力（有参考态）**：设参考应力/应变的偏部分为 $\boldsymbol{\sigma}^{\mathrm{dev}}_\mathrm{ref}$ 与 $\boldsymbol{\varepsilon}^{\mathrm{dev}}_\mathrm{ref}$，则：
  $$
  \boldsymbol{\sigma}^{\mathrm{dev}}
  = \boldsymbol{\sigma}^{\mathrm{dev}}_\mathrm{ref}
    + 2\Big(G_{\mathrm{el}}\,\boldsymbol{\varepsilon}^{\mathrm{dev}}
             - G\,\boldsymbol{\varepsilon}^{\mathrm{dev}}_\mathrm{ref}\Big)
    + 2\,G\sum_{i=1}^{3} r_i\,\boldsymbol{\varepsilon}^{v}_i.
  $$

- **黏性应变离散更新（示意）**：
  $$
  \boldsymbol{\varepsilon}^{v}_i(t+\Delta t)
  = \alpha_i\,\boldsymbol{\varepsilon}^{v}_i(t)
    + \beta_i\,\boldsymbol{\varepsilon}^{\mathrm{dev}}(t+\Delta t),\quad
  \alpha_i = e^{-\Delta t/\tau_i},\;\beta_i = 1 - \alpha_i.
  $$
  实际系数在代码中通过 `IsotropicLinearMaxwell::viscousStrain(...)` 与 `viscousStrainCoeff(...)` 统一计算。

- **雅可比唯一分量（线性各向同性）**：在 2D/3D 下，核中使用的唯一非零分量为：
  $$
  C_{1111} = K + \frac{4}{3}G_{\mathrm{eff}},\quad
  C_{1122} = K - \frac{2}{3}G_{\mathrm{eff}},\quad
  C_{1212} = G_{\mathrm{eff}}.
  $$
  其余条目通过对称性或为零；代码中已按索引位置填充到 `Jf3[...]`。

## 字段与偏移约定（摘要）
- 解场（solution）：位移等；梯度用于应变计算。
- 辅助场（aux）：`density`、`body_force`、`gravity_field`、可选参考态、`shear_modulus`、`bulk_modulus`、`maxwell_time[3]`、`shear_modulus_ratio[3]`、`viscous_strain`（按支路拼接）与 `total_strain`。在 `setContext*` 中通过末尾倒序定位索引（确保必需项就位）。

## 典型使用路径（求解/输出阶段）
- 残差装配：构造 `StrainContext` → 构造 `Context` → 通过 `Elasticity::f1v(...)` 与本模型的 `cauchyStress*` 完成体积分项。
- 雅可比装配：`Jf3vu_infinitesimalStrain(...)` 计算并填充非零条目（`C1111`、`C1122`、`C1212`）。
- 断层面项：`f0l_neg_*` / `f0l_pos_*` 调用接触核，把本模型应力与牵引核组合。
- 输出：`viscousStrain_*_asVector`、`cauchyStress_*_asVector` 将张量序列化为向量供写出。

## 参考
- PyLith FE 核：`Elasticity.hh`、`IsotropicLinearElasticity.hh`、`IsotropicLinearMaxwell.hh`
- 本文件：`IsotropicLinearGenMaxwell.hh`（平面应变与三维两套核），对应实现位于同路径下的 `.cc`。

> 注：本文档为源码级摘要，便于在 VS Code 中快速理解核函数接口与物理含义；具体数值稳定性与离散公式细节以 PyLith 源码与文档为准。
