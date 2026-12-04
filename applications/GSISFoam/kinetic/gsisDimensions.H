#ifndef gsisDimensions_H
#define gsisDimensions_H

#include "dimensionSet.H"

namespace Foam
{
namespace gsisDimensions
{
    static const dimensionSet dimGasConstant(0, 2, -2, -1, 0, 0, 0);           // 气体常数R
    static const dimensionSet dimDynamicViscosity(1, -1, -1, 0, 0, 0, 0);      // 动态粘度μ
    static const dimensionSet dimThermalConductivity(1, 1, -3, -1, 0, 0, 0);   // 热导率λ
    static const dimensionSet dimHeatFlux(1, 0, -3, 0, 0, 0, 0);              // 热通量q
    static const dimensionSet dimEnergyDensity(1, -1, -2, 0, 0, 0, 0);        // 能量密度ρE
    static const dimensionSet dimMomentumDensity(1, -2, -1, 0, 0, 0, 0);      // 动量密度ρU
    static const dimensionSet dimMomentumSource(1, -2, -2, 0, 0, 0, 0);       // 动量源ρU
    static const dimensionSet dimVelocityWeight(0, 3, -3, 0, 0, 0, 0);        // 速度空间体积d^3xi
    static const dimensionSet dimDistribution(1, -6, 3, 0, 0, 0, 0);          // 分布函数f, 使int f d^3xi = rho
}
}

#endif
