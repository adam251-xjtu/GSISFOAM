# GSISOpenFOAM 接口参考

**GSISOpenFOAM Interface Reference · 中文 / English**

适用版本：`GSISOpenFOAM`（OpenFOAM `v2506` 独立发布包，求解器可执行文件 `GSISFoam`）。本文档所有字典键名与枚举值均**区分大小写**；顶层配置启用正表校验（`gsisCheckKeywords.H`），未注册的关键字或拼写错误会立即报错退出，不会静默回退。

Release covered: `GSISOpenFOAM` standalone distribution for OpenFOAM `v2506` (`GSISFoam` executable). All dictionary keys and enum values listed below are **case-sensitive**. Top-level dictionaries enforce a positive keyword whitelist (`gsisCheckKeywords.H`), so unsupported or misspelled entries fail fast rather than silently falling back.

| 中文 | English |
| --- | --- |
| [1. 算例字典总览](#dictionaries) | [1. Case Dictionaries](#dictionaries) |
| [2. 动理学与碰撞算子接口](#kinetic-collision) | [2. Kinetic & Collision Interfaces](#kinetic-collision) |
| [3. 宏观合成求解器与 HoT 耦合接口](#macro-coupling) | [3. Macroscopic Solver & HoT Coupling](#macro-coupling) |
| [4. 边界条件与壁面散射接口](#boundary-interface) | [4. Boundary & Gas-Surface Interfaces](#boundary-interface) |
| [5. 积木式组合切换示例](#composition-examples) | [5. Building-Block Composition Examples](#composition-examples) |
| [6. 命名策略与严格校验规则](#naming-policy) | [6. Naming Policy & Strict Validation](#naming-policy) |

---

<a id="dictionaries"></a>
## 1. 算例字典总览 / Case Dictionaries

GSISOpenFOAM 将算例配置清晰拆分为 5 个独立字典文件，修改某一模块的参数无需触碰其他模块：

GSISOpenFOAM factors case configuration into five focused dictionaries so modifying one building block never affects unrelated modules:

| 字典文件 / Dictionary | 职责 / Responsibility | 必需性 / Required |
| --- | --- | --- |
| `constant/GSISProperties` | 动理学分支选择、外层 GSIS 耦合控制、气体物性、宏观求解器选择 | 必需 / Required |
| `constant/DVMProperties` | 非线性 `DVM` 分布函数、速度网格、松弛/全碰撞算子、投影与输出控制 | `DVM` 分支必需 / Required for `DVM` |
| `constant/LBEProperties` | 线性化 `LBE` 扰动分布、参考态 $`M_0`$ 、线性化碰撞算子与缓存控制 | `LBE` 分支必需 / Required for `LBE` |
| `constant/DensityProperties` | 守恒密度基宏观求解器（Roe 通量与迭代方法选择） | 启用 `densityBased` 时必需 / Required |
| `constant/boundaryProperty` | 共享动理学壁面、远场、出口状态与宏观边界更新策略 | 必需 / Required |

最小核心接口配置（`constant/GSISProperties`）：

Minimal core selection (`constant/GSISProperties`):

```foam
GSIS
{
    type                    GSISII;
    mode                    steady;     // steady | transient
    macroSolve              true;       // true: GSIS 加速 | false: 纯动理学 CIS
    maxOuterIter            60;
    tolerance               1e-6;
    macroMaxIter            1000;
    macroTolerance          1e-7;
    alphaHoT                1;          // HoT 修正权重 (0..1]
    omegaProjection         1;          // 宏观向微观反馈权重 (0..1]
}

gasModel
{
    R       1;
    Pr      0.666666666666667;          // 单原子气体 Pr = 2/3
    TRef    1;
    muRef   0.07978845608028655;        // Kn = (muRef / (pRef * L)) * sqrt(pi * R * TRef / 2)
    omega   0.5;                        // 黏性温度指数 mu = muRef * (T/TRef)^omega
}

kineticSolver { type DVM; }             // DVM | LBE
projection    { type maxwellianResidual; }
macroSolver
{
    formulation         densityBased;
    densityProperties   DensityProperties;
}
```

---

<a id="kinetic-collision"></a>
## 2. 动理学与碰撞算子接口 / Kinetic & Collision Interfaces

### 2.1 离散速度空间 / Discrete Velocity Space

`DVMProperties` 与 `LBEProperties` 共用同一套三维笛卡尔中点求积速度网格定义（即使物理网格为 1D 或 2D）：

Both `DVMProperties` and `LBEProperties` share the same 3D Cartesian midpoint velocity-space specification (including for 1D and 2D physical meshes):

```foam
velocitySpace
{
    xiMin       (-4.8 -4.8 -4.8);
    xiMax       ( 4.8  4.8  4.8);
    nXiPerDim   8;                      // 总速度点数 N_v = nXiPerDim^3
}
```

- `fastSpectral` 要求以原点为中心的均匀立方速度网格（`xiMin = -xiMax`）。
- `relaxation` 支持非对称速度盒（如超音速绕流中沿来流方向平移 `xiMin = (-5.5 -7 -7)`、`xiMax = (8.5 7 7)`）。
- `tcheremissine` 内置内存保护参数 `tcheremissine.maxPairCount`，防止粗心设置过大 `nXiPerDim` 导致速度对内存溢出。

### 2.2 碰撞算子与模型参数 / Collision Operators & Models

`DVM` 与 `LBE` 均支持 3 种隐式松弛模型与 2 种全 Boltzmann 碰撞核：

Both `DVM` and `LBE` support three implicit relaxation models and two full Boltzmann collision kernels:

```foam
collisionOperator   relaxation;         // relaxation | fastSpectral | tcheremissine
collisionModel      Shakhov;            // BGK | Shakhov | ESBGK (当 collisionOperator = relaxation 时生效)
collisionScale      0.01;               // fastSpectral / tcheremissine 的碰撞速率标定系数
```

| 参数组 / Group | 关键字 / Keywords | 说明 / Notes |
| --- | --- | --- |
| 通用碰撞 / Shared | `collisionOperator`, `collisionModel` (`BGK` / `Shakhov` / `ESBGK`), `collisionScale`, `collisionExponent` | `collisionModel` 仅在 `relaxation` 模式下生效；`collisionExponent` 用于 `tcheremissine` |
| 松弛平衡态守恒 (`DVM`) | `boundCollisionEquilibrium`, `conservativeCollisionCorrection` | 有限速度盒上的正性与五矩守恒修正，保证精确守恒 |
| 快速谱法 `fastSpectral` | `angularResolution`, `radialResolution`, `cutoffRadius`, `KnPrime`, `alpha`, `gamma`, `zeroPadding`, `paddingFactor`, `conservationCorrection` | 建议 `cutoffRadius ≈ 0.72 * L_v`、`zeroPadding true`、`paddingFactor 2` 以抑制周期混叠；开启 `conservationCorrection` 将五不变量误差降至机器精度 |
| 速度对法 `tcheremissine` | `angularSamples`, `pairStride`, `maxPairCount`, `minimumProduct` | 离散速度对动量/能量精确守恒；在 `LBE` 中支持预计算 CSR 雅可比缓存 |
| `LBE` 线性化缓存 | `cacheLinearizedCollision` | 为 `true` 时，启动阶段缓存 `fastSpectral` 参考谱/卷积或 `tcheremissine` 精确 CSR 雅可比矩阵 |

> **物理标定提示 / Calibration Note**：使用 `fastSpectral` 或 `tcheremissine` 全碰撞核时，需显式标定 `collisionScale`（及 `fastSpectral.KnPrime`），使均匀应力松弛时间与宏观黏性 $`\tau_\sigma = \mu_{\mathrm{ref}}/p_0`$ 保持一致。

### 2.3 分支专属控制项 / Branch-Specific Controls

- **`DVMProperties`**：
  - 投影与正性：`conservativeProjectionCorrection`、`projectionSafetyFactor`、`projectionMomentTolerance`（默认 `1e-10`）、`collisionPositivityCorrection`、`minDistribution`、`minTemperature`。
  - 性能、并行与输出：`batchEquilibrium`（默认 `true`）、`fusedMoments`（默认 `true`）、`batchedTransport`（默认 `true`）、`batchedTransportTolerance`（默认 `1e-10`）、`batchedTransportMaxSweeps`（默认 `64`）、`velocityThreads`（进程内速度空间/单元块动态线程数，默认 `1`，`0` 表示自动检测；环境变量 `GSIS_THREADS` 优先）、`writeDistributions`（设为 `true` 写出全部 `f_0..f_{N_v-1}` 用于完整续算）、`profileTimings`。
- **`LBEProperties`**：
  - 参考态 `referenceState`：`useInitialAverages`、`p0`、`U0`、`T0`（续算时写入 `uniform/LBEReferenceState`）。
  - 扰动控制与输出：`writePerturbations`、`profileTimings`、`minTemperature`、`maxRecommendedCourant`、`limitPerturbations`（保持 `false` 以确保严格线性演化）、`minDistributionFraction`、`perturbationLimiter`。

---

<a id="macro-coupling"></a>
## 3. 宏观合成求解器与 HoT 耦合接口 / Macroscopic Solver & HoT Coupling

### 3.1 外层耦合控制 / Outer GSIS Coupling (`GSISProperties`)

- `GSIS.type`：固定为 `GSISII`。
- `GSIS.mode`：`steady`（需配合 `system/fvSchemes` 中 `ddtSchemes { default steadyState; }`）或 `transient`。稳态模式下 `controlDict` 中的非零 `deltaT` 仍作为迭代响应时间尺度。
- 收敛判定：`maxOuterIter`、`tolerance`、`outerRequireConvergence`、`convergenceCheckSteps`、`macroMaxIter`、`macroTolerance`、`macroRequireConvergence`、`macroReportSteps`、`macroBalanceCheckInterval`、`macroWarmStart`。
- **HoT 与反馈开关**：
  - `alphaHoT`：高阶本构项 $`(\mathbf{H}_\sigma, \mathbf{H}_q)`$ 的松弛权重（标准值为 `1`）。
  - `omegaProjection`：宏观状态向微观分布反馈的权重（标准值为 `1`）。
  - 设 `macroSolve false` 且 `omegaProjection 0` 即无缝切换为配对的纯动理学常规迭代（CIS）基准。

### 3.2 密度基宏观求解器 / Density-Based Macro Solver (`DensityProperties`)

公共开关：`solveMass`、`solveMomentum`、`solveEnergy`、`densityFluxScheme Roe`、`roeEntropyFixCoefficient`、`roeMinDensity`、`roeMinTemperature`、`bodyForce`（必须为 `(0 0 0)`，因动理学方程未含体积力输运）。

支持 3 种可插拔宏观迭代积木（通过 `iterationMethod` 切换）：

Three pluggable macroscopic iteration blocks are selectable via `iterationMethod`:

| `iterationMethod` | 适用特点 / Characteristics | 专属子字典与参数 / Dedicated Controls |
| --- | --- | --- |
| `luSgs`（推荐 / Recommended） | 无矩阵守恒耦合下-上对称高斯-赛德尔扫描，稳态/超音速均高效 | `luSgs { CFL; sweeps; relaxation; minDensity; minTemperature; }` |
| `legacy` | 原始显式通量缺陷修正迭代 | 使用顶层通用参数 |
| `implicitDefectCorrection` | 分离式隐式对流-扩散-声学预处理 | `acousticImplicitCoefficient` |

- 可选近壁增强：`GSIS.macroWallLayers` 仅在 `iterationMethod luSgs` 时启用。

---

<a id="boundary-interface"></a>
## 4. 边界条件与壁面散射接口 / Boundary & Gas-Surface Interfaces

### 4.1 运行时边界类型 / Runtime Patch Field Types

加载 `libGSISKineticBoundaryConditions.so`（macOS 为 `.dylib`）后提供 3 类边界场：

Loaded via `libs ("libGSISKineticBoundaryConditions.so");` (`.dylib` on macOS):

| 边界场类型 / Patch Type | 作用字段 / Applied To | 功能 / Role |
| --- | --- | --- |
| `gsisKineticValue` | `0/{rho, U, T, p}` | 由动理学边界矩场（`kineticBoundaryRho`/`U`/`T`/`P`）驱动的宏观边界值 |
| `gsisDVMDistribution` | 内部自动分配给 `f_<dv>` / `lbe_g_<dv>` | 漫反射/镜面反射/CLL 壁面、远场来流、出口的半空间分子分布边界 |
| `gsisDVMPeriodic` | 旋转/平移周期边界 | 保持速度索引映射一致的周期分布边界 |

### 4.2 共享边界字典 / Shared `constant/boundaryProperty`

```foam
macroUpdate     maxwellianIncrement;    // frozen | maxwellianIncrement | grad13Increment (仅 DVM)
wallPatches     (movingWall fixedWalls);
farFieldPatches ();                     // 外流算例可填 (farField)
outletPatches   ();

wallStates
{
    movingWall
    {
        reflection  diffuse;            // diffuse | specular | CLL
        thermalType isothermal;         // isothermal | adiabatic | heatFlux
        U           (0.15 0 0);
        T           1;
    }
}
```

- **宏观壁面更新模式（`macroUpdate`）**：`DVM` 与 `LBE` 均支持 `frozen` 与 `maxwellianIncrement`；`DVM` 额外支持 Grad-13 半空间增量 `grad13Increment`。
- **CLL 散射参数**：当 `reflection CLL` 时，在对应壁面状态中设置 `normalEnergyAccommodation`（ $`\alpha_n`$ ）与 `tangentialMomentumAccommodation`（ $`\sigma_t`$ ），全局离散核控制项为 `maxKernelEntries`、`cachedKernels`、`balanceTolerance`、`balanceIterations`。
- **外流远场状态（`farFieldStates`）**：为每个 `farFieldPatches` 条目指定独立的 `rho`、`U`、`T`（须满足 `rho > 0`、`T > 0`）。

---

<a id="composition-examples"></a>
## 5. 积木式组合切换示例 / Building-Block Composition Examples

在 `tutorials/cavity2D/` 中，无需修改任何 C++ 代码或耦合循环，仅修改 2–3 个字典关键字即可自由拼装不同动理学求解器与宏观求解器：

Inside `tutorials/cavity2D/`, switching between kinetic branches, collision kernels, and macroscopic iterators requires editing only 2–3 dictionary keywords:

| 目标组合 / Target Solver | `GSISProperties` | `DVMProperties` / `LBEProperties` | `DensityProperties` |
| --- | --- | --- | --- |
| 非线性 `DVM` + `Shakhov` + `LU-SGS`（默认） | `kineticSolver.type DVM` | `collisionOperator relaxation; collisionModel Shakhov;` | `iterationMethod luSgs` |
| 非线性 `DVM` + `ESBGK` + `LU-SGS` | `kineticSolver.type DVM` | `collisionOperator relaxation; collisionModel ESBGK;` | `iterationMethod luSgs` |
| 线性化 `LBE` + `BGK` + `LU-SGS` | `kineticSolver.type LBE` | `collisionOperator relaxation; collisionModel BGK;` | `iterationMethod luSgs` |
| 线性化 `LBE` + 全碰撞快速谱 `FSM` | `kineticSolver.type LBE` | `collisionOperator fastSpectral; cacheLinearizedCollision true;` | `iterationMethod luSgs` |
| 线性化 `LBE` + 缓存 CSR 速度对法 | `kineticSolver.type LBE` | `collisionOperator tcheremissine; cacheLinearizedCollision true;` | `iterationMethod luSgs` |
| 纯动理学基准（关闭宏观合成加速） | `GSIS.macroSolve false; omegaProjection 0;` | 任意碰撞配置 / Any collision block | 不执行 / Bypassed |

---

<a id="naming-policy"></a>
## 6. 命名策略与严格校验规则 / Naming Policy & Strict Validation

- 仅注册 `DVM` 与 `LBE` 两个动理学后端名称，**不接受任何旧版别名**。
- 非法后端、碰撞算子、松弛模型或宏观形式均会在启动阶段抛出 `FatalError`。
- `p` 与 `kineticBoundaryP` 在密度基公式中严格作为热力学状态量（ $`p = \rho R T`$ ）和动理学边界压力场使用。

进一步阅读：[用户手册](../README.md) · [代码导读](CODE_GUIDE.md)

Further reading: [User guide](../README.md) · [Code guide](CODE_GUIDE.md)
