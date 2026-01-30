# 弹性核函数公式概要

## 模型假设
- 小应变线性理论，几何非线性忽略。
- 张量分量顺序（向量化）
  - 2D: xx, yy, zz, xy
  - 3D: xx, yy, zz, xy, yz, xz
- 平面应变假设：\(\epsilon_{zz}=0\)，但 zz 分量保留以便与 3D 兼容。

## 关键符号
- 位移梯度：\(\nabla \mathbf{u} = \partial u_i/\partial x_j\)
- 小应变张量：\(\boldsymbol{\epsilon} = \tfrac{1}{2}\left(\nabla \mathbf{u} + (\nabla \mathbf{u})^T\right)\)
- 偏应变：\(\boldsymbol{\epsilon}_{\text{dev}} = \boldsymbol{\epsilon} - \tfrac{1}{3}\operatorname{tr}(\boldsymbol{\epsilon})\,\mathbf{I}\)
- 牵引：\(\mathbf{t} = \boldsymbol{\sigma}\,\mathbf{n}\)

## 平面应变小应变分量（2D）
$$
\begin{aligned}
\epsilon_{xx} &= \partial u_x/\partial x,\\
\epsilon_{yy} &= \partial u_y/\partial y,\\
\epsilon_{zz} &= 0,\\
\epsilon_{xy} &= \tfrac{1}{2}\left(\partial u_x/\partial y + \partial u_y/\partial x\right).
\end{aligned}
$$

## 3D 小应变分量
$$
\begin{aligned}
\epsilon_{xx} &= \partial u_x/\partial x,\qquad \epsilon_{yy} = \partial u_y/\partial y,\qquad \epsilon_{zz} = \partial u_z/\partial z,\\
\epsilon_{xy} &= \tfrac{1}{2}\left(\partial u_x/\partial y + \partial u_y/\partial x\right),\\
\epsilon_{yz} &= \tfrac{1}{2}\left(\partial u_y/\partial z + \partial u_z/\partial y\right),\\
\epsilon_{xz} &= \tfrac{1}{2}\left(\partial u_x/\partial z + \partial u_z/\partial x\right).
\end{aligned}
$$

## 偏应变
$$
\epsilon_{ij}^{\text{dev}} = \epsilon_{ij} - \tfrac{1}{3}\,\text{tr}(\boldsymbol{\epsilon})\,\delta_{ij}
$$

## 牵引（2D/3D 通用）
给定法向 \(\mathbf{n}=(n_x,n_y,n_z)\) 与 Cauchy 应力 \(\boldsymbol{\sigma}\)：
$$
\mathbf{t} = \boldsymbol{\sigma}\,\mathbf{n}
$$
在 2D 平面应变中：\(t_x = n_x\sigma_{xx} + n_y\sigma_{xy},\; t_y = n_x\sigma_{xy} + n_y\sigma_{yy}\)。

## 与代码的对应关系
- 小应变计算：`ElasticityPlaneStrain::infinitesimalStrain`（2D），`Elasticity3D::infinitesimalStrain`（3D）。
- 偏应变：`Elasticity::deviatoric`。
- 向量化：`strain_asVector` / `stress_asVector`；使用 `Tensor::ops2D` 与 `Tensor::ops3D` 完成张量与向量互转。
- 牵引：`ElasticityPlaneStrain::traction`，`Elasticity3D::traction`。

## 参考
- 经典线性小应变理论；张量分解与牵引公式见任意连续介质力学教材。
- 具体实现位置：`lib/pylith-4.2.1/libsrc/pylith/fekernels/Elasticity.hh`。
