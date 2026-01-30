// =================================================================================================
// This code is part of PyLith, developed through the Computational Infrastructure
// for Geodynamics (https://github.com/geodynamics/pylith).
//
// Copyright (c) 2010-2025, University of California, Davis and the PyLith Development Team.
// All rights reserved.
//
// See https://mit-license.org/ and LICENSE.md and for license information.
// =================================================================================================
#pragma once

#include "petsc.h"

// 说明：以下类型别名与 PETSc 配置保持一致，用于在 PyLith 中统一数值类型。
// - PylithScalar：标量类型（可能是 double，或在复数构建下为 complex），用于场值/向量条目。
// - PylithReal：实数类型（通常为 double），用于坐标、时间等实值量。
// - PylithInt：整数类型（由 PETSc 决定 32/64 位），用于维度、长度、索引。
typedef PetscScalar PylithScalar;
typedef PetscReal PylithReal;
typedef PetscInt PylithInt;

// PETSc 用户字段函数指针类型：用于在点上评估一个场（如初始条件、边界条件或解析解）。
// 返回：PetscErrorCode（0 表示成功，非 0 表示错误）。
// 参数含义：
// - PetscInt dim：空间维度（2 或 3 等）。
// - PetscReal t：当前时间。
// - const PetscReal x[]：评估点坐标，长度为 dim。
// - PetscInt Nc：字段的分量数（例如位移在 2D 为 2，3D 为 3）。
// - PetscScalar *u：输出缓冲区，写入 Nc 个分量的场值（或相应量）。
// - void *ctx：用户上下文指针（携带参数、材料属性等）。
typedef PetscErrorCode (*PetscUserFieldFunc)(PetscInt,
                                             PetscReal,
                                             const PetscReal x[],
                                             PetscInt,
                                             PetscScalar *u,
                                             void *ctx);

// End of file
