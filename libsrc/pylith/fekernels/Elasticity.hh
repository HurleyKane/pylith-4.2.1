/*
 * ================================================================================================
 * This code is part of PyLith, developed through the Computational Infrastructure
 * for Geodynamics (https://github.com/geodynamics/pylith).
 *
 * Copyright (c) 2010-2025, University of California, Davis and the PyLith Development Team.
 * All rights reserved.
 *
 * See https://mit-license.org/ and LICENSE.md and for license information.
 * =================================================================================================
 */
#pragma once

/*
 * 解场： [disp(dim), vel(dim，可选)]
 *
 * 动力学弱式：
 * \int_V \vec{\phi}_u \cdot \left( \rho \frac{\partial \vec{v}(t)}{\partial t} \right) \, dV =
 *   \int_V \vec{\phi}_u \cdot \vec{f}(t) - \nabla \vec{\phi}_u : \tensor{\sigma}(\vec{u}) \, dV +
 *   \int_{S_\tau} \vec{\phi}_u \cdot \vec{\tau}(t) \, dS.
 *
 * 核函数接口参数：
 * @param[in] dim         空间维度
 * @param[in] numS        解场已注册子场数
 * @param[in] numA        辅助场已注册子场数
 * @param[in] sOff        解场各子场偏移 [numS]
 * @param[in] sOff_x      解场梯度各子场偏移 [numS]
 * @param[in] s           解场所有子场的值
 * @param[in] s_t         解场时间导数
 * @param[in] s_x         解场梯度
 * @param[in] aOff        辅助场各子场偏移 [numA]
 * @param[in] aOff_x      辅助场梯度各子场偏移 [numA]
 * @param[in] a           辅助场所有子场的值
 * @param[in] a_t         辅助场时间导数
 * @param[in] a_x         辅助场梯度
 * @param[in] t           残差评估时间
 * @param[in] x           积分点坐标
 * @param[in] numConstants 已注册常量数量
 * @param[in] constants    常量数组
 * @param[out] f0         体力项，长度 dim
 */

#include "pylith/fekernels/fekernelsfwd.hh" // forward declarations

#include "pylith/fekernels/Tensor.hh"

#include "pylith/utils/types.hh"

#include <cassert> // USES assert()

class pylith::fekernels::Elasticity {
public:

    struct StrainContext {
        PylithInt dim;
        const PylithReal* disp;
        const PylithReal* disp_t;
        const PylithReal* disp_x;
        const PylithReal* x;

        StrainContext(void) :
            dim(0),
            disp(nullptr),
            disp_t(nullptr),
            disp_x(nullptr),
            x(nullptr) {}


    };

    // 计算应变的函数指针接口。
    typedef void (*strainfn_type) (const StrainContext& context,
                                   pylith::fekernels::Tensor*);
    // 计算应力的函数指针接口。
    typedef void (*stressfn_type) (void*,
                                   const pylith::fekernels::Tensor&,
                                   const pylith::fekernels::TensorOps&,
                                   pylith::fekernels::Tensor*);

    // 从应力计算牵引的函数指针接口。
    typedef void (*tractionfn_type) (const pylith::fekernels::Tensor& stress,
                                     const PylithReal n[],
                                     PylithReal traction[]);

    // PUBLIC MEMBERS /////////////////////////////////////////////////////////////////////////////
public:

    // --------------------------------------------------------------------------------------------
    /** 设置应变计算所需上下文。*/
    static inline
    void setStrainContext(StrainContext* context,
                          const PylithInt dim,
                          const PylithInt numS,
                          const PylithInt sOff[],
                          const PylithInt sOff_x[],
                          const PylithScalar s[],
                          const PylithScalar s_t[],
                          const PylithScalar s_x[],
                          const PylithScalar x[]) {
        assert(context);  // 检查 context 指针非空, debug 模式下有效
        assert(numS >= 1);

        const PylithInt i_disp = 0;

        assert(sOff[i_disp] >= 0);

        context->dim = dim;
        context->disp = &s[sOff[i_disp]];
        context->disp_t = &s_t[sOff[i_disp]];
        context->disp_x = &s_x[sOff_x[i_disp]];
        context->x = x;
    }

    // --------------------------------------------------------------------------------------------
    /** f0：速度场的动量方程项（密度 * 加速度）。
     *
     * ISA PetscPointFn*
     * 解场： [disp(dim), vel(dim)]
     * 辅助场： [density(1), ...]
     */
    static inline
    void f0v(const PylithInt dim,
             const PylithInt numS,
             const PylithInt numA,
             const PylithInt sOff[],
             const PylithInt sOff_x[],
             const PylithScalar s[],
             const PylithScalar s_t[],
             const PylithScalar s_x[],
             const PylithInt aOff[],
             const PylithInt aOff_x[],
             const PylithScalar a[],
             const PylithScalar a_t[],
             const PylithScalar a_x[],
             const PylithReal t,
             const PylithScalar x[],
             const PylithInt numConstants,
             const PylithScalar constants[],
             PylithScalar f0[]) {
        const PylithInt _numS = 2;
        const PylithInt _numA = 1;

        // Incoming solution fields.
        const PylithInt i_vel = 1;

        // Incoming auxiliary fields.
        const PylithInt i_density = 0;

        assert(_numS == numS);
        assert(_numA <= numA);
        assert(sOff);
        assert(sOff[i_vel] >= 0);
        assert(s_t);
        assert(aOff);
        assert(aOff[i_density] >= 0);
        assert(a);

        const PylithScalar* vel_t = &s_t[sOff[i_vel]]; // acceleration
        const PylithScalar density = a[aOff[i_density]];

        for (PylithInt i = 0; i < dim; ++i) {
            f0[i] += vel_t[i] * density;
        } // for
    } // f0v

    // --------------------------------------------------------------------------------------------
    // f1：弹性方程中的应力梯度项（动态速度场或准静态位移场）。
    static inline
    void f1v(const StrainContext& strainContext,
             void* rheologyContext,
             strainfn_type strainFn,
             stressfn_type stressFn,
             const TensorOps& tensorOps,
             PylithScalar f1[]) {
        Tensor strain;
        strainFn(strainContext, &strain);

        Tensor stress;
        stressFn(rheologyContext, strain, tensorOps, &stress);

        PylithScalar stressTensor[9] = {0.0, 0.0, 0.0,  0.0, 0.0, 0.0,  0.0, 0.0, 0.0 };
        tensorOps.toTensor(stress, stressTensor);

        const PylithInt dim = strainContext.dim;
        for (PylithInt i = 0; i < dim*dim; ++i) {
            f1[i] -= stressTensor[i];
        } // for
    } // f1v

    // --------------------------------------------------------------------------------------------
    /** Jf0：速度-速度块的质量矩阵项（Jacobian）。
     *
     * ISA PetscJacobianFunc
     * 解场： [...]
     * 辅助场： [density(1), ...]
     */
    static inline
    void Jf0vv(const PylithInt dim,              // 空间维度
               const PylithInt numS,              // 解场已注册子场数
               const PylithInt numA,              // 辅助场已注册子场数
               const PylithInt sOff[],            // 解场各子场偏移 [numS]
               const PylithInt sOff_x[],          // 解场梯度各子场偏移 [numS]
               const PylithScalar s[],            // 解场所有子场的值
               const PylithScalar s_t[],          // 解场时间导数
               const PylithScalar s_x[],          // 解场梯度
               const PylithInt aOff[],            // 辅助场各子场偏移 [numA]
               const PylithInt aOff_x[],          // 辅助场梯度各子场偏移 [numA]
               const PylithScalar a[],            // 辅助场所有子场的值
               const PylithScalar a_t[],          // 辅助场时间导数
               const PylithScalar a_x[],          // 辅助场梯度
               const PylithReal t,                // 残差评估时间
               const PylithReal s_tshift,         // 时间积分移位系数（用于隐式积分的 Jacobian）
               const PylithScalar x[],            // 积分点坐标
               const PylithInt numConstants,      // 已注册常量数量
               const PylithScalar constants[],    // 常量数组
               PylithScalar Jf0[]) {              // 输出：Jacobian 矩阵贡献 [dim×dim]
        const PylithInt _numA = 1;

        // Incoming auxiliary fields.
        const PylithInt i_density = 0;

        assert(_numA <= numA);
        assert(aOff);
        assert(aOff[i_density] >= 0);
        assert(a);

        const PylithScalar density = a[aOff[i_density]];

        for (PetscInt i = 0; i < dim; ++i) {
            Jf0[i*dim+i] += s_tshift * density;
        } // for
    } // Jf0vv

    // --------------------------------------------------------------------------------------------
    /** g0：仅重力体力项。
     *
     * ISA PetscPointFn*
     * 解场： []
     * 辅助场： [density, gravity_field(dim)]
     */
    static inline
    void g0v_grav(const PylithInt dim,
                  const PylithInt numS,
                  const PylithInt numA,
                  const PylithInt sOff[],
                  const PylithInt sOff_x[],
                  const PylithScalar s[],
                  const PylithScalar s_t[],
                  const PylithScalar s_x[],
                  const PylithInt aOff[],
                  const PylithInt aOff_x[],
                  const PylithScalar a[],
                  const PylithScalar a_t[],
                  const PylithScalar a_x[],
                  const PylithReal t,
                  const PylithScalar x[],
                  const PylithInt numConstants,
                  const PylithScalar constants[],
                  PylithScalar g0[]) {
        const PylithInt _numA = 2;

        // Incoming solution fields.
        const PylithInt i_density = 0;

        // Incoming auxiliary fields.
        const PylithInt i_gravityField = 1;

        assert(_numA <= numA);
        assert(aOff);
        assert(aOff[i_density] >= 0);
        assert(aOff[i_gravityField] >= 0);
        assert(a);

        const PylithScalar density = a[aOff[i_density]];
        const PylithScalar* gravityField = &a[aOff[i_gravityField]];

        for (PylithInt i = 0; i < dim; ++i) {
            g0[i] += density*gravityField[i];
        } // for
    } // g0v_grav

    // --------------------------------------------------------------------------------------------
    /** g0：仅外部体力项（动态速度或准静态位移）。
     *
     * ISA PetscPointFn*
     * 辅助场： [body_force(dim)]
     */
    static inline
    void g0v_bodyforce(const PylithInt dim,
                       const PylithInt numS,
                       const PylithInt numA,
                       const PylithInt sOff[],
                       const PylithInt sOff_x[],
                       const PylithScalar s[],
                       const PylithScalar s_t[],
                       const PylithScalar s_x[],
                       const PylithInt aOff[],
                       const PylithInt aOff_x[],
                       const PylithScalar a[],
                       const PylithScalar a_t[],
                       const PylithScalar a_x[],
                       const PylithReal t,
                       const PylithScalar x[],
                       const PylithInt numConstants,
                       const PylithScalar constants[],
                       PylithScalar g0[]) {
        const PylithInt _numA = 2;

        // Incoming auxiliary fields.
        const PylithInt i_bodyForce = 1;

        assert(_numA <= numA);
        assert(aOff);
        assert(aOff[i_bodyForce] >= 0);
        assert(a);
        assert(g0);

        const PylithScalar* bodyForce = &a[aOff[i_bodyForce]];

        for (PylithInt i = 0; i < dim; ++i) {
            g0[i] += bodyForce[i];
        } // for
    } // g0v_bodyforce

    // --------------------------------------------------------------------------------------------
    /** g0：重力 + 外部体力的组合项。动态/准静态复用。 
     *
     * ISA PetscPointFn*
     * 解场： [...]
     * 辅助场： [density(1), body_force(dim), gravity_field(dim), ...]
     */
    static inline
    void g0v_gravbodyforce(const PylithInt dim,
                           const PylithInt numS,
                           const PylithInt numA,
                           const PylithInt sOff[],
                           const PylithInt sOff_x[],
                           const PylithScalar s[],
                           const PylithScalar s_t[],
                           const PylithScalar s_x[],
                           const PylithInt aOff[],
                           const PylithInt aOff_x[],
                           const PylithScalar a[],
                           const PylithScalar a_t[],
                           const PylithScalar a_x[],
                           const PylithReal t,
                           const PylithScalar x[],
                           const PylithInt numConstants,
                           const PylithScalar constants[],
                           PylithScalar g0[]) {
        const PylithInt _numA = 3;

        // Incoming auxiliary fields.
        const PylithInt i_density = 0;
        const PylithInt i_bodyForce = 1;
        const PylithInt i_gravityField = 2;

        assert(_numA <= numA);
        assert(aOff);

        const PylithInt numSGrav = 0; // Number passed on to g0_grav.
        const PylithInt numAGrav = 2; // Number passed on to g0_grav.
        const PylithInt aOffGrav[2] = { aOff[i_density], aOff[i_gravityField] };
        g0v_grav(dim, numSGrav, numAGrav, NULL, NULL, NULL, NULL, NULL, aOffGrav, NULL, a, a_t, NULL,
                 t, x, numConstants, constants, g0);

        const PylithInt numSBody = 0; // Number passed on to g0_bodyforce.
        const PylithInt numABody = 2; // Number passed on to g0_bodyforce.
        const PylithInt aOffBody[2] = { aOff[i_density], aOff[i_bodyForce] };
        g0v_bodyforce(dim, numSBody, numABody, NULL, NULL, NULL, NULL, NULL, aOffBody, NULL, a, a_t, NULL,
                      t, x, numConstants, constants, g0);
    } // g0v_gravbodyforce

    // --------------------------------------------------------------------------------------------
    /** 计算偏应变（或偏应力）：先取平均主应变再做去均值。
     * 输出分量顺序：
     *   2D: xx, yy, zz, xy
     *   3D: xx, yy, zz, xy, yz, xz
     */
    static inline
    void deviatoric(const pylith::fekernels::Tensor& tensor,
                    pylith::fekernels::Tensor* deviatoricTensor) {
        assert(deviatoricTensor);

        const PylithReal mean = (tensor.xx + tensor.yy + tensor.zz) / 3.0;
        deviatoricTensor->xx = tensor.xx - mean;
        deviatoricTensor->yy = tensor.yy - mean;
        deviatoricTensor->zz = tensor.zz - mean;
        deviatoricTensor->xy = tensor.xy;
        deviatoricTensor->yz = tensor.yz;
        deviatoricTensor->xz = tensor.xz;
    } // deviatoricStain

    // --------------------------------------------------------------------------------------------
    /** 计算应变向量化结果。
     * 输出分量顺序：
     *   2D: xx, yy, zz, xy
     *   3D: xx, yy, zz, xy, yz, xz
     */
    static inline
    void strain_asVector(const StrainContext& context,
                         strainfn_type strainFn,
                         const TensorOps& tensorOps,
                         PylithScalar strainVector[]) {
        assert(strainVector);

        Tensor strain;
        strainFn(context, &strain);
        tensorOps.toVector(strain, strainVector);
    } // infinitesimalStrain_asVector

    // --------------------------------------------------------------------------------------------
    /** 计算应力向量化结果（调用应变 + 本构）。
     * 输出分量顺序：
     *   2D: xx, yy, zz, xy
     *   3D: xx, yy, zz, xy, yz, xz
     */
    static inline
    void stress_asVector(const StrainContext& strainContext,
                         void* rheologyContext,
                         strainfn_type strainFn,
                         stressfn_type stressFn,
                         const TensorOps& tensorOps,
                         PylithScalar stressVector[]) {
        assert(stressVector);

        Tensor strain;
        strainFn(strainContext, &strain);

        Tensor stress;
        stressFn(rheologyContext, strain, tensorOps, &stress);

        tensorOps.toVector(stress, stressVector);
    } // cauchyStress_asVector

}; // Elasticity

// ------------------------------------------------------------------------------------------------
/// Kernels specific to elasticity plane strain.
class pylith::fekernels::ElasticityPlaneStrain {
    // PUBLIC MEMBERS /////////////////////////////////////////////////////////////////////////////
public:

    // --------------------------------------------------------------------------------------------
    /** 2D 平面应变的小应变张量。输出分量顺序：xx, xy, yx, yy（存储在 Tensor 顺序为 xx,yy,zz,xy,...）。*/
    static inline
    void infinitesimalStrain(const pylith::fekernels::Elasticity::StrainContext& context,
                             pylith::fekernels::Tensor* strain) {
        const PylithInt _dim = 2;

        assert(_dim == context.dim);
        assert(strain);

        // Incoming solution field.
        const PylithScalar* disp_x = context.disp_x;

        strain->xx = disp_x[0*_dim+0];
        strain->yy = disp_x[1*_dim+1];
        strain->zz = 0.0;
        strain->xy = 0.5*(disp_x[0*_dim+1] + disp_x[1*_dim+0]);
        strain->yz = 0.0;
        strain->xz = 0.0;
    } // infinitesimalStrain

    // --------------------------------------------------------------------------------------------
    /** 2D 平面应变：小应变向量（xx, yy, zz, xy），ISA PetscPointFn*。*/
    static inline
    void infinitesimalStrain_asVector(const PylithInt dim,
                                      const PylithInt numS,
                                      const PylithInt numA,
                                      const PylithInt sOff[],
                                      const PylithInt sOff_x[],
                                      const PylithScalar s[],
                                      const PylithScalar s_t[],
                                      const PylithScalar s_x[],
                                      const PylithInt aOff[],
                                      const PylithInt aOff_x[],
                                      const PylithScalar a[],
                                      const PylithScalar a_t[],
                                      const PylithScalar a_x[],
                                      const PylithReal t,
                                      const PylithScalar x[],
                                      const PylithInt numConstants,
                                      const PylithScalar constants[],
                                      PylithScalar strainVector[]) {
        const PylithInt _dim = 2;
        assert(_dim == dim);

        pylith::fekernels::Elasticity::StrainContext context;
        pylith::fekernels::Elasticity::setStrainContext(&context, _dim, numS, sOff, sOff_x, s, s_t, s_x, x);

        Elasticity::strain_asVector(context, infinitesimalStrain, Tensor::ops2D, strainVector);
    } // infinitesimalStrain_asVector3D

    // --------------------------------------------------------------------------------------------
    /** 由应力与法向量计算牵引（2D 平面应变）。
     * @param[in] stress 应力张量
     * @param[in] n 法向
     * @param[out] traction 牵引
     */
    static inline
    void traction(const pylith::fekernels::Tensor& stress,
                  const PylithReal n[],
                  PylithReal traction[]) {
        assert(traction);

        traction[0] = n[0]*stress.xx + n[1]*stress.xy;
        traction[1] = n[0]*stress.xy + n[1]*stress.yy;
    } // traction

}; // ElasticityPlaneStrain

// ------------------------------------------------------------------------------------------------
/// Kernels specific to elasticity in 3D.
class pylith::fekernels::Elasticity3D {
    // PUBLIC MEMBERS /////////////////////////////////////////////////////////////////////////////
public:

    // --------------------------------------------------------------------------------------------
    /** 3D 小应变张量，输出分量顺序 xx, yy, zz, xy, yz, xz。*/
    static inline
    void infinitesimalStrain(const pylith::fekernels::Elasticity::StrainContext& context,
                             pylith::fekernels::Tensor* strain) {
        const PylithInt _dim = 3;

        assert(_dim == context.dim);
        assert(strain);

        const PylithScalar* disp_x = context.disp_x;

        strain->xx = disp_x[0*_dim+0];
        strain->yy = disp_x[1*_dim+1];
        strain->zz = disp_x[2*_dim+2];
        strain->xy = 0.5*(disp_x[0*_dim+1] + disp_x[1*_dim+0]);
        strain->yz = 0.5*(disp_x[1*_dim+2] + disp_x[2*_dim+1]);
        strain->xz = 0.5*(disp_x[0*_dim+2] + disp_x[2*_dim+0]);
    } // infinitesimalStrain

    // --------------------------------------------------------------------------------------------
    /** 3D 小应变向量（xx, yy, zz, xy, yz, xz），ISA PetscPointFn*。*/
    static inline
    void infinitesimalStrain_asVector(const PylithInt dim,
                                      const PylithInt numS,
                                      const PylithInt numA,
                                      const PylithInt sOff[],
                                      const PylithInt sOff_x[],
                                      const PylithScalar s[],
                                      const PylithScalar s_t[],
                                      const PylithScalar s_x[],
                                      const PylithInt aOff[],
                                      const PylithInt aOff_x[],
                                      const PylithScalar a[],
                                      const PylithScalar a_t[],
                                      const PylithScalar a_x[],
                                      const PylithReal t,
                                      const PylithScalar x[],
                                      const PylithInt numConstants,
                                      const PylithScalar constants[],
                                      PylithScalar strainVector[]) {
        const PylithInt _dim = 3;
        assert(_dim == dim);

        pylith::fekernels::Elasticity::StrainContext context;
        pylith::fekernels::Elasticity::setStrainContext(&context, _dim, numS, sOff, sOff_x, s, s_t, s_x, x);

        Elasticity::strain_asVector(context, infinitesimalStrain, Tensor::ops3D, strainVector);
    } // infinitesimalStrain_asVector

    // --------------------------------------------------------------------------------------------
    /** 由应力与法向量计算牵引（3D）。
     * @param[in] stress 应力张量
     * @param[in] n 法向
     * @param[out] traction 牵引
     */
    static inline
    void traction(const pylith::fekernels::Tensor& stress,
                  const PylithReal n[],
                  PylithReal traction[]) {
        assert(traction);

        traction[0] = n[0]*stress.xx + n[1]*stress.xy + n[2]*stress.xz;
        traction[1] = n[0]*stress.xy + n[1]*stress.yy + n[2]*stress.yz;
        traction[2] = n[0]*stress.xz + n[1]*stress.yz + n[2]*stress.zz;
    } // traction

}; // Elasticity3D

// End of file
