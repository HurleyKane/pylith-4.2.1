# Maxwell 黏弹模型公式概要

## 模型假设
- 等方各向同性、线性 Maxwell 黏弹；偏量（剪切）走 Maxwell 串联弹簧-黏子通道，体量（体模量 K）走纯弹性。
- 采用小应变，黏性只作用偏应变分量。
- 时间步长 $\Delta t$ 内假定偏应变变化近似线性，使用指数积分得到闭式递推。

## 关键符号
- $ \boldsymbol{\epsilon} $: 总应变张量；`strain`
- $ \boldsymbol{\epsilon}^{\text{tot}}_n $: 上一步(t)的总偏应变；`devTotalStrain`
- $ \boldsymbol{\epsilon}^v $: 黏性应变张量；`viscousStrain`
- $ \boldsymbol{\epsilon}^v_n $: 上一步(t)的黏性应变；`viscousStrainPrev`
- $ \tau_M $: Maxwell 松弛时间；`maxwellTime`
- $ G $: 剪切模量；`shearModulus`
- $ K $: 体积模量；`bulkModulus`
- $ dt $: 时间步长；`dt`
- $ dq = \tau_M(1-e^{-dt/\tau_M})/dt $
- $ e^{\text{fac}} = e^{-dt/\tau_M} $

## 偏应变演化 ODE（Maxwell 串联）
$$
\dot{\boldsymbol{\epsilon}}^{v} + \frac{1}{\tau_M}\,\boldsymbol{\epsilon}^{v} = \frac{1}{\tau_M}\,\boldsymbol{\epsilon}_{\text{dev}}
$$
其中 $\boldsymbol{\epsilon}_{\text{dev}}$ 为偏应变（总应变去除平均体积应变）。

## 指数积分后的闭式递推（代码对应 `viscousStrain()`）
逐分量（xx, yy, zz, xy, yz, xz）更新公式：
$$
\boldsymbol{\epsilon}^v_{n+1} = e^{\text{fac}}\,\boldsymbol{\epsilon}^v_{n} + dq\,\big(\boldsymbol{\epsilon}_{\text{dev}}^{n+1} - \boldsymbol{\epsilon}_{\text{dev}}^{\text{tot},\,n}\big)
$$
- 第一项：上一时刻黏性应变的指数衰减。
- 第二项：本步偏应变增量对黏性应变的“加载”贡献。
- 代码行对应（示例 xx 分量）：
  $$
  	exttt{viscousStrain->xx = expFac * viscousStrainPrev.xx + dq * (devStrain.xx - devTotalStrain.xx);}
  $$

## 应力计算（代码 `cauchyStress*`）
- 体积部分：
  $$
  p = K\, \text{trace}(\boldsymbol{\epsilon}) \quad\Rightarrow\quad \text{meanStress}(K, \epsilon)
  $$
- 偏量部分：
  $$
  \boldsymbol{\sigma}_{\text{dev}} = 2G\,\boldsymbol{\epsilon}^v
  $$
- 总应力（无参考态）：
  $$
  \boldsymbol{\sigma} = p\,\mathbf{I} + \boldsymbol{\sigma}_{\text{dev}}
  $$
- 含参考态时，偏量按 $\boldsymbol{\sigma}_{\text{dev}} = \boldsymbol{\sigma}^{\text{ref}}_{\text{dev}} + 2G(\boldsymbol{\epsilon}^v - \boldsymbol{\epsilon}^{\text{ref}}_{\text{dev}})$，体量部分用参考态修正（见代码 `meanStress_refState`）。

## 与代码对应的关键函数
- `viscousStrainCoeff(dt, maxwellTime)`: 返回 $dq$。
- `viscousStrain(...)`: 实现上式的分量递推，使用 `expFac` 与 `dq`。
- `cauchyStress*`: 先体量（K），再偏量（G 与黏性应变），生成 Cauchy 应力。
- `viscousStrain_asVector(...)`: 先用 `strainFn` 得到本步应变，再调用 `viscousStrain(...)`，最后向量化输出。

## 数值稳定性与物理含义
- $e^{-dt/\tau_M}$ 确保历史黏性应变按松弛时间指数衰减。
- $dq$ 在 $dt \ll \tau_M$ 时趋近 1，保持显式积分的合理性；在 $dt \gg \tau_M$ 时趋近 $\tau_M/dt$，抑制过大增量。
- 体积应变不参与黏性更新（Maxwell 串联作用于剪切通道），体模量通道纯弹性。

## 参考
- 经典 Maxwell 黏弹一阶 ODE 的指数时间积分（closed-form update）。
- 本文件公式对应实现：`lib/pylith-4.2.1/libsrc/pylith/fekernels/IsotropicLinearMaxwell.hh` 中 `viscousStrain()`、`cauchyStress*` 系列。
