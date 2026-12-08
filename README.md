# GSISOpenFOAM 用户手册

**GSISOpenFOAM User Guide · 中文 / English**

适用版本：`GSISOpenFOAM-source.tar.gz`，基于 OpenFOAM `v2506`。讨论的是独立发布包，程序名为 `GSISFoam`。

Release covered: `GSISOpenFOAM-source.tar.gz` for OpenFOAM `v2506`. This guide covers the standalone distribution and its `GSISFoam` executable.

| 中文 | English |
| --- | --- |
| [1. 支持范围](#scope) | [1. Supported configurations](#scope) |
| [2. 解包、编译和加载环境](#build) | [2. Extract, build and load the environment](#build) |
| [3. 第一个算例](#first-case) | [3. Run your first case](#first-case) |
| [4. 配置自己的算例](#configuration) | [4. Configure your own case](#configuration) |
| [5. 求解模式、收敛与输出](#running) | [5. Run modes, convergence and results](#running) |
| [6. 并行与续算](#parallel-restart) | [6. Parallel runs and restarts](#parallel-restart) |
| [7. 排错](#troubleshooting) | [7. Troubleshooting](#troubleshooting) |

<a id="scope"></a>
## 1. 支持范围 / Supported configurations

GSISOpenFOAM 求解单原子气体的 Boltzmann 方程。微观推进为宏观方程提供应力和热流的非平衡修正，密度基合成方程更新宏观守恒量，随后将修正反馈给分布函数。下表中的选项区分大小写。

GSISOpenFOAM solves the Boltzmann equation for a monatomic gas. The kinetic update supplies nonequilibrium corrections to stress and heat flux; the density-based synthetic equations update the macroscopic conserved quantities and feed the correction back to the distribution. The selections below are case-sensitive.

| 层级 / Layer | 可选项 / Options | 配置位置 / Where to set it |
| --- | --- | --- |
| 动理学方程 / Kinetic equation | `DVM`：非线性全分布 / nonlinear full distribution；`LBE`：固定参考态附近的小扰动 / perturbations about a fixed reference state | `GSISProperties`: `kineticSolver.type` |
| 碰撞算子 / Collision operator | `relaxation`（`BGK` / `Shakhov` / `ESBGK` 隐式松弛模型）；`fastSpectral`（快速谱法）；`tcheremissine`（守恒速度对投影） | `DVMProperties` or `LBEProperties`: `collisionOperator`, `collisionModel` |
| 宏观形式 / Macro formulation | `densityBased`，通量 / flux `Roe` | `GSISProperties`: `macroSolver`；`DensityProperties`: `densityFluxScheme` |
| 宏观迭代 / Macro iteration | `legacy`, `luSgs`, `implicitDefectCorrection` | `DensityProperties`: `iterationMethod` |
| 时间模式 / Run mode | `transient`, `steady` | `GSISProperties`: `GSIS.mode`；`fvSchemes`: `ddtSchemes` |

两种碰撞算子都可用于 `DVM` 和 `LBE`。全碰撞源显式计算，有限体积输运隐式求解，因此仍需检查碰撞时间尺度、时间步和分辨率。当前发布包不含压力基宏观分支、粒子方法或非零体积力推进。

Both collision operators are available with `DVM` and `LBE`. The full collision source is evaluated explicitly and finite-volume transport is solved implicitly, so the collision time scale, time step and resolution still require checks. This release does not include a pressure-based macro branch, particle methods or transport with a nonzero body force.

<a id="build"></a>
## 2. 解包与编译 / Extract and build

准备 OpenFOAM `v2506`（含 `wmake` 和可用的 C++17 工具链）及双精度 FFTW3 开发头文件和库。并行运行还需与该 OpenFOAM 构建匹配的 MPI。下面使用 Bash；在压缩包所在目录执行，并将 `/path/to/OpenFOAM-v2506` 换成安装路径。若已解包，直接进入 `GSISOpenFOAM` 目录后从 `source` 开始。

Install OpenFOAM `v2506` with `wmake` and a working C++17 toolchain, plus the double-precision FFTW3 development headers and library. Parallel runs also require MPI compatible with that OpenFOAM build. Use Bash and run the following from the archive directory, replacing `/path/to/OpenFOAM-v2506` with your installation path. If already extracted, enter `GSISOpenFOAM` and start at `source`.

```bash
tar -xzf GSISOpenFOAM-source.tar.gz
cd GSISOpenFOAM
source /path/to/OpenFOAM-v2506/etc/bashrc
export GSIS_PROJECT_DIR="$PWD"
./Allwmake
source "$GSIS_PROJECT_DIR/etc/environment"
command -v GSISFoam
GSISFoam -help
```

若有随包提供的 `.sha256` 文件，可在解包前用 `shasum -a 256 -c GSISOpenFOAM-source.tar.gz.sha256` 校验。默认产物在 `platforms/$WM_OPTIONS/bin` 和 `platforms/$WM_OPTIONS/lib`。每开一个终端，先加载 OpenFOAM，再设定 `GSIS_PROJECT_DIR` 并加载 `etc/environment`；仅执行 `./Allwmake` 不会改变调用它的终端环境。

If a `.sha256` file accompanies the archive, verify it before extraction with `shasum -a 256 -c GSISOpenFOAM-source.tar.gz.sha256`. The default output directories are `platforms/$WM_OPTIONS/bin` and `platforms/$WM_OPTIONS/lib`. In each new terminal, load OpenFOAM, set `GSIS_PROJECT_DIR` and source `etc/environment`; running `./Allwmake` alone does not change the calling shell's environment.

如果编译报找不到 `fftw3.h` 或 `-lfftw3`，将以下路径指向同一套、同架构的 FFTW3。`WM_NCOMPPROCS` 设置编译并行度，默认 `4`；`GSIS_INSTALL_DIR` 可在构建及运行前设置为同一自定义安装路径。更换工具链或 FFTW 后，可在包根目录执行 `./Allclean` 再编译；该命令针对构建产物。

If compilation cannot find `fftw3.h` or `-lfftw3`, point both paths below to the same architecture-compatible FFTW3 installation. `WM_NCOMPPROCS` controls build concurrency and defaults to `4`; set `GSIS_INSTALL_DIR` to the same custom prefix before building and running. After changing the toolchain or FFTW installation, use `./Allclean` in the package root before rebuilding. It cleans build outputs.

```bash
export FFTW_INC_DIR=/path/to/fftw/include
export FFTW_LIB_DIR=/path/to/fftw/lib
./Allwmake
source "$GSIS_PROJECT_DIR/etc/environment"
```

<a id="first-case"></a>
## 3. 第一个算例 / Run your first case

发布包只含源码和文档。下列命令在临时目录创建一个 `4 × 4 × 1` 方腔，启用密度基 GSIS，默认使用 `DVM` 和 `fastSpectral`。算例用一组缩放后的演示输入检查工作流，不是物性标定或精度基准。请在已加载编译与运行环境的 Bash 中，依次执行本节的两个命令块。

The archive contains source and documentation only. These commands create a `4 × 4 × 1` cavity in a temporary directory with density-based GSIS enabled, using `DVM` and `fastSpectral` by default. The case uses scaled demonstration inputs to check the workflow; it is not a material calibration or an accuracy benchmark. Run both blocks in order in Bash after loading the build and runtime environment.

```bash
export CASE="$(mktemp -d "${TMPDIR:-/tmp}/gsis-first.XXXXXX")"
export KINETIC=DVM
export COLLISION=fastSpectral

(
set -eu
cd "$CASE"
mkdir 0 constant system

foam_file() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' \
        "$2" "${1##*/}"
    cat
}

foam_file system/blockMeshDict dictionary > system/blockMeshDict <<'EOF'
scale 1;
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0)
    (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)
);
blocks (hex (0 1 2 3 4 5 6 7) (4 4 1) simpleGrading (1 1 1));
edges ();
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF

BOUNDARY_LIB=libGSISKineticBoundaryConditions.so
if [ -f "$FOAM_USER_LIBBIN/libGSISKineticBoundaryConditions.dylib" ]; then
    BOUNDARY_LIB=libGSISKineticBoundaryConditions.dylib
fi
foam_file system/controlDict dictionary > system/controlDict <<EOF
application GSISFoam;
libs ("$BOUNDARY_LIB");
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 0.0002;
deltaT 0.0001;
writeControl timeStep;
writeInterval 1;
purgeWrite 0;
writeFormat ascii;
writePrecision 12;
writeCompression off;
timeFormat general;
timePrecision 8;
runTimeModifiable false;
EOF

foam_file system/fvSchemes dictionary > system/fvSchemes <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default Gauss linear;
    "div\(xiPhi,(f_|lbe_g_).*\)" Gauss upwind;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF

foam_file system/fvSolution dictionary > system/fvSolution <<'EOF'
solvers
{
    "(f_|lbe_g_).*"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-12;
        relTol 0;
    }
    "(rho|U|rhoE)"
    {
        solver PBiCGStab;
        preconditioner DILU;
        tolerance 1e-12;
        relTol 0;
    }
}
relaxationFactors { fields {} equations {} }
EOF

for spec in 'U|volVectorField|0 1 -1 0 0 0 0|(0 0 0)|kineticBoundaryU' \
    'T|volScalarField|0 0 0 1 0 0 0|1|kineticBoundaryT' \
    'p|volScalarField|1 -1 -2 0 0 0 0|1|kineticBoundaryP' \
    'rho|volScalarField|1 -3 0 0 0 0 0|1|kineticBoundaryRho'; do
    IFS='|' read -r name class dims initial sourceField <<< "$spec"
    foam_file "0/$name" "$class" > "0/$name" <<EOF
dimensions [$dims];
internalField uniform $initial;
boundaryField
{
    movingWall
    {
        type gsisKineticValue;
        field $sourceField;
        value uniform $initial;
    }
    fixedWalls
    {
        type gsisKineticValue;
        field $sourceField;
        value uniform $initial;
    }
    frontAndBack { type empty; }
}
EOF
done

foam_file constant/GSISProperties dictionary > constant/GSISProperties <<EOF
gasModel { R 1; Pr 0.6666666667; TRef 1; muRef 0.05; omega 0.5; }
kineticSolver { type $KINETIC; }
macroSolver { formulation densityBased; densityProperties DensityProperties; }
projection { type maxwellianResidual; }
GSIS
{
    type GSISII;
    mode transient;
    macroSolve true;
    maxOuterIter 150;
    tolerance 1e-7;
    macroMaxIter 500;
    macroTolerance 1e-8;
    outerRequireConvergence true;
    macroRequireConvergence true;
}
EOF

foam_file constant/DensityProperties dictionary > constant/DensityProperties <<'EOF'
densityFluxScheme Roe;
iterationMethod luSgs;
EOF

for branch in DVM LBE; do
    file="constant/${branch}Properties"
    foam_file "$file" dictionary > "$file" <<EOF
collisionOperator $COLLISION;
collisionScale 0.01;
velocitySpace { xiMin (-6 -6 -6); xiMax (6 6 6); nXiPerDim 7; }
fastSpectral
{
    angularResolution 3; radialResolution 16; cutoffRadius 4;
    KnPrime 1; alpha 1; gamma 0; zeroPadding true; paddingFactor 2;
    conservationCorrection true;
}
tcheremissine { angularSamples 2; pairStride 1; }
EOF
    case "$branch" in
        DVM) printf 'writeDistributions true;\n' >> "$file" ;;
        LBE) cat >> "$file" <<'EOF'
writePerturbations true;
limitPerturbations false;
referenceState { useInitialAverages false; p0 1; U0 (0 0 0); T0 1; }
EOF
        ;;
    esac
done

foam_file constant/boundaryProperty dictionary \
    > constant/boundaryProperty <<'EOF'
macroUpdate maxwellianIncrement;
wallPatches (movingWall fixedWalls);
farFieldPatches ();
outletPatches ();
wallStates
{
    movingWall { U (0.001 0 0); T 1; reflection diffuse; }
    fixedWalls { U (0 0 0); T 1; reflection diffuse; }
}
EOF
)
printf 'Case: %s\n' "$CASE"
```

```bash
(
set -e
blockMesh -case "$CASE" > "$CASE/log.blockMesh" 2>&1
checkMesh -case "$CASE" > "$CASE/log.checkMesh" 2>&1
GSISFoam -case "$CASE" > "$CASE/log.GSISFoam" 2>&1
tail -n 25 "$CASE/log.GSISFoam"
)
```

检查日志中的 `Selecting GSIS kinetic backend`、`Macro formulation: densityBased`、`GSIS converged` 和 `End`，并确认 `0.0002/` 中有输出。若命令失败，先读相应日志。若要试 `LBE` 或 `tcheremissine`，在创建算例前修改第一个命令块顶部的 `KINETIC` 或 `COLLISION`，使用新算例目录重跑。

In the log, check `Selecting GSIS kinetic backend`, `Macro formulation: densityBased`, `GSIS converged` and `End`, then confirm that `0.0002/` contains output. If a command fails, read its log first. To try `LBE` or `tcheremissine`, change `KINETIC` or `COLLISION` at the top of the first block before creating a fresh case.

<a id="configuration"></a>
## 4. 配置算例 / Configure a case

### 4.1 算例文件 / Case files

从新目录开始。保证网格 patch 名称与 `0/` 和边界字典一致。新算例必须提供 `U`、`T`、`p`；若未提供 `rho`，程序按 `p/(R*T)` 初始化。初始 `p` 是热力学压力，量纲为 `[1 -1 -2 0 0 0 0]`。若另给 `rho`，应与 `p`、`T` 和 `R` 相容。

Start in a fresh directory and match the mesh patch names to `0/` and the boundary dictionaries. A fresh case requires `U`, `T` and `p`; if `rho` is absent, the solver initializes it as `p/(R*T)`. The initial `p` is thermodynamic pressure with dimensions `[1 -1 -2 0 0 0 0]`. When supplying `rho`, make it consistent with `p`, `T` and `R`.

| 文件 / File | 用途 / Purpose |
| --- | --- |
| `0/U`, `0/T`, `0/p`, optional `0/rho` | 起始宏观场及各 patch 的场类型 / Initial macro fields and field types on each patch |
| `constant/polyMesh/` | 物理网格，可由 `system/blockMeshDict` 生成或由其他网格导入 / Physical mesh, generated from `system/blockMeshDict` or imported |
| `constant/GSISProperties` | 气体物性、动理学分支、合成迭代及反馈开关 / Gas properties, kinetic branch, synthetic iteration and feedback |
| `constant/DVMProperties` or `LBEProperties` | 速度空间、碰撞核、分布输出及分支专用控制 / Velocity space, collision kernel, distribution output and branch-specific controls |
| `constant/DensityProperties` | 宏观通量与迭代设置；关闭宏观求解时也读取 / Macro flux and iteration settings; read even when the macro solve is off |
| `constant/boundaryProperty` | 共用物理边界数据 / Shared physical boundary data |
| `system/controlDict`, `fvSchemes`, `fvSolution` | 时间、写出、边界库、离散与线性求解 / Time, output, boundary library, discretization and linear solvers |

`gasModel` 用 `R`、`Pr`、`TRef`、`muRef`、`omega` 定义气体。采用 SI 时，`R` 单位为 J/(kg·K)，`TRef` 为 K，`muRef` 为 Pa·s，`Pr` 和 `omega` 无量纲。宏观本构使用 `mu = muRef*(T/TRef)^omega` 和 `kappa = Cp*mu/Pr`，其中 `Cv = 1.5*R`，`Cp = 2.5*R`。程序不会从碰撞配置自动反算输运系数；比较不同碰撞核前须统一分子模型、速度单位及物理标定。

`gasModel` defines `R`, `Pr`, `TRef`, `muRef` and `omega`. In SI, `R` is in J/(kg·K), `TRef` in K, and `muRef` in Pa·s; `Pr` and `omega` are dimensionless. The macro constitutive model uses `mu = muRef*(T/TRef)^omega` and `kappa = Cp*mu/Pr`, with `Cv = 1.5*R` and `Cp = 2.5*R`. The solver does not derive these transport coefficients from the collision configuration. Match the molecular model, velocity units and physical calibration before comparing collision kernels.

### 4.2 速度空间与碰撞 / Velocity space and collisions

物理空间的二维 `empty` 网格不减少速度空间维数。`velocitySpace` 中的 `xiMin`、`xiMax` 是三方向边界，`nXiPerDim` 指每方向中点数，总速度点数为 `nXiPerDim^3`。建议从 `nXiPerDim >= 3` 开始，分别检查速度范围截断和速度网格分辨率，监测应力、热流及壁面通量。

A two-dimensional physical mesh with `empty` patches still uses three-dimensional velocity space. In `velocitySpace`, `xiMin` and `xiMax` bound the three axes and `nXiPerDim` counts midpoint nodes per axis, for `nXiPerDim^3` velocities overall. Start with `nXiPerDim >= 3`, vary the velocity extent and grid resolution separately, and monitor stress, heat flux and wall fluxes.

| 参数 / Control | 含义 / Meaning |
| --- | --- |
| `collisionScale` | 两种碰撞核的总倍率，必须非负；`0` 关闭碰撞，可用于诊断 / Nonnegative scale for either kernel; `0` disables collisions for diagnostics |
| `fastSpectral` | 需要以零为中心、三向等宽等距的立方速度网格 / Requires a zero-centered cubic velocity grid with equal spacing on all axes |
| `angularResolution`, `radialResolution`, `cutoffRadius` | 谱积分的角向、径向分辨率（均至少 `2`）与正截断半径；半径单位与速度相同 / Spectral quadrature resolution (both at least `2`) and positive cutoff radius in velocity units |
| `KnPrime`, `alpha`, `gamma` | 谱核的尺度和指数 / Spectral scaling and exponents: `KnPrime > 0`, `alpha + gamma > -1`, `gamma < 2` |
| `zeroPadding`, `paddingFactor`, `conservationCorrection` | 补零开启时 `paddingFactor >= 2`；默认开启碰撞源五矩修正 / With padding enabled, `paddingFactor >= 2`; five-moment source correction is on by default |
| `tcheremissine` | `angularSamples >= 1`，`pairStride >= 1`；`collisionExponent` 为此核的相对速度指数 / `angularSamples >= 1` and `pairStride >= 1`; `collisionExponent` is the relative-speed exponent for this kernel |
| `maxPairCount`, `minimumProduct` | `tcheremissine` 的速度对数量上限（默认 `2000000`）及正的分布乘积下限；加大网格前先估算内存 / Pair-count guard (default `2000000`) and positive floor for distribution products in `tcheremissine`; estimate memory before enlarging the grid |

`tcheremissine` 会为 `N` 个速度分配 `N(N+1)/2` 个速度对；增大 `pairStride` 不能绕过建表内存上限。谱法的预计算和补零也耗内存；在质量、动量和能量误差可接受的前提下再调整分辨率。

`tcheremissine` allocates `N(N+1)/2` pairs for `N` velocities. Increasing `pairStride` does not reduce the allocated pair table. Spectral precomputation and padding also consume memory; check mass, momentum and energy errors when adjusting resolution.

在 `DVM` 中，`collisionPositivityCorrection` 修复碰撞或推进造成的负分布，`conservativeProjectionCorrection` 修正宏观反馈后的离散矩，两者默认开启。`minDistribution`、`minTemperature`、`projectionSafetyFactor`、`projectionMomentTolerance` 控制非负性与反馈误差；`batchEquilibrium` 和 `fusedMoments` 分别控制初始化及矩计算的实现路径。出现不可实现的矩目标时，应先检查速度域、时间步和宏观反馈幅度。

For `DVM`, `collisionPositivityCorrection` repairs negative distributions from collision or advancement and `conservativeProjectionCorrection` corrects the discrete moments after macro feedback. Both are on by default. `minDistribution`, `minTemperature`, `projectionSafetyFactor` and `projectionMomentTolerance` govern positivity and projection error. `batchEquilibrium` and `fusedMoments` control the initialization and moment-computation paths. If a moment target is not realizable, first check the velocity domain, time step and strength of macro feedback.

在 `LBE` 中，`referenceState` 可用 `useInitialAverages true`（默认）从初始场确定参考态，或用 `false` 和 `p0`、`U0`、`T0` 显式指定。有已保存的参考态时优先读取。`cacheLinearizedCollision` 默认开启；内存受限时可关闭后重新启动。`limitPerturbations` 默认关闭；开启会引入非线性限幅，不能将其结果当作未限幅的线性响应。

For `LBE`, select the reference state from the initial fields with `referenceState.useInitialAverages true` (default), or set it explicitly with `false` and `p0`, `U0` and `T0`. A saved reference state takes precedence. `cacheLinearizedCollision` is on by default; turn it off before restarting if memory is limited. `limitPerturbations` is off by default; enabling it adds nonlinear limiting, so the result is no longer the unlimited linear response.

### 4.3 边界 / Boundaries

在 `boundaryProperty` 中列出 `wallPatches`、`farFieldPatches`、`outletPatches`，用 `wallStates` 给出每个固壁的 `U` 和 `T`，用 `farFieldStates` 给出远场 `rho`、`U`、`T`（`LBE` 也可用 `p` 替代 `rho`）。同名数据集中写在这一处，避免与 `DVMProperties` 或 `LBEProperties` 内的 `boundaries` 重复。启动宏观耦合时，参与合成更新的普通固壁和远场 patch 应在 `rho/U/T/p` 中使用 `gsisKineticValue`，各字段的 `field` 映射见第 3 节。`value` 是初值，不是固壁物理速度或温度的替代输入。

List `wallPatches`, `farFieldPatches` and `outletPatches` in `boundaryProperty`. Set wall `U` and `T` in `wallStates`, and far-field `rho`, `U` and `T` in `farFieldStates` (`LBE` also accepts `p` in place of `rho`). Keep these settings in one location to avoid duplicating them under `boundaries` in `DVMProperties` or `LBEProperties`. With macro coupling enabled, use `gsisKineticValue` in `rho/U/T/p` for ordinary walls and far-field patches participating in the synthetic update, with the `field` mappings in Section 3. `value` initializes the field; it does not specify the physical wall velocity or temperature.

| 方式 / Setting | 使用要点 / Notes |
| --- | --- |
| `reflection diffuse`, `specular`, `CLL` | 默认漫反射 / Diffuse by default. CLL: `normalEnergyAccommodation [0,1]`; `tangentialMomentumAccommodation [0,2]` |
| `thermalType isothermal`, `adiabatic`, `heatFlux` | 默认等温；后两者要求静止壁面。`heatFlux` 必须给定热流值，正号表示热量进入气体；镜面反射不能施加非零热流 / Isothermal by default; the latter two require stationary walls. Supply `heatFlux`, positive into the gas; specular walls cannot impose nonzero heat flux |
| `macroUpdate frozen`, `maxwellianIncrement`, `grad13Increment` | 默认 `maxwellianIncrement`；`grad13Increment` 仅用于 DVM，固壁使用漫反射 / `maxwellianIncrement` by default; `grad13Increment` is DVM-only and uses diffuse walls |
| `empty`, 对称与周期 / symmetry and cyclic | `empty` 网格面上的场也设 `empty`；镜面对称需速度节点一一对应。平移共形周期优先；DVM 旋转周期需保权重置换且分子 Courant 数不超过 `1`，LBE 不支持旋转重映射 / Use `empty` fields on empty mesh patches; specular symmetry needs matching reflected velocities. Prefer conformal translational cyclic patches. Rotated DVM cyclic patches require a weight-preserving permutation and molecular Courant number at most `1`; LBE does not provide rotated mapping |

使用 CLL 时可在 `boundaryProperty` 的 `CLL` 子字典中设置 `maxKernelEntries`、`cachedKernels`、`balanceTolerance`、`balanceIterations`。独立版不应使用 AMI 作为速度重映射接口。`controlDict.libs` 使用实际安装的边界库文件名，便于 OpenFOAM 工具读取自定义 patch 字段。

For CLL, set `maxKernelEntries`, `cachedKernels`, `balanceTolerance` and `balanceIterations` in the `CLL` subdictionary of `boundaryProperty` as needed. Do not use AMI for velocity remapping in this release. Set `controlDict.libs` to the installed boundary-library filename so OpenFOAM tools can read custom patch fields.

<a id="running"></a>
## 5. 模式与输出 / Run modes and results

### 5.1 时间模式 / Time mode

`transient` 配合 `ddtSchemes { default Euler; }` 是入门配置。每次物理时间步内，最多做 `maxOuterIter` 次微宏观外迭代，每个微观状态最多做 `macroMaxIter` 次宏观校正。`steady` 需将时间格式改为 `steadyState`，并让 `endTime` 允许至少一次 `runTime.loop()`；程序在第一个时间循环的合成迭代后退出。稳态的 `deltaT` 仍须为正，输出时间标签不是物理演化时间。建议稳态使用 `writeControl timeStep; writeInterval 1;`；开放稳态算例需要允许总质量调整时设 `steadyMassNormalization false;`。

Use `transient` with `ddtSchemes { default Euler; }` to start. Each physical time step runs at most `maxOuterIter` kinetic–macro iterations, each with at most `macroMaxIter` macro corrections. For `steady`, set the time scheme to `steadyState` and allow at least one `runTime.loop()` via `endTime`. The solver stops after the synthetic iterations in that first time loop. Keep `deltaT` positive; the resulting directory label is not a physical evolution time. Use `writeControl timeStep; writeInterval 1;` for steady output. Set `steadyMassNormalization false;` for an open steady case when total mass must be free to change.

第 3 节的速度网格用于瞬态示例。改做稳态时，检查离散速度在有效物理方向上的分量；若某个速度在这些方向上全为零，纯稳态输运方程可能没有有效对角项，因为碰撞源为显式项。对称中点速度网格可用偶数 `nXiPerDim` 避免零速度节点；仍须检查各速度的边界条件和残差。

Section 3 uses a velocity grid for transient stepping. For a steady run, check the discrete velocity components along the active physical directions. If they all vanish for a velocity, its steady streaming equation may have no effective diagonal because the collision source is explicit. Use an even `nXiPerDim` on a symmetric midpoint grid to avoid zero velocity nodes, and still check boundary conditions and residuals for the discrete-velocity systems.

要做纯动理学对照，使用瞬态格式并设 `macroSolve false; omegaProjection 0; maxOuterIter 1; outerRequireConvergence false;`。此时一次物理推进不要求外迭代收敛；不要用这组配置判断加速稳态是否已经收敛。物理 `deltaT` 与宏观内部 CFL 参数不是一回事。

For a kinetic-only baseline, use transient time discretization with `macroSolve false; omegaProjection 0; maxOuterIter 1; outerRequireConvergence false;`. One physical advance then does not require outer-iteration convergence. Do not use these settings as evidence that an accelerated steady run has converged. Physical `deltaT` is distinct from the macro solver's internal CFL parameter.

### 5.2 宏观迭代 / Macro iteration

| 选项 / Option | 建议 / Guidance |
| --- | --- |
| `luSgs` | 可从第 3 节配置开始。`luSgs` 子字典有 `CFL`、`sweeps`、`relaxation`、`minDensity`、`minTemperature`，先用默认值 / Start from Section 3. Use defaults for these controls initially |
| `legacy`, `implicitDefectCorrection` | 可作原始宏观迭代与隐式缺陷校正对照；保留 `rho/U/rhoE` 的线性求解器配置 / Reference macro iterations, with or without implicit defect correction; retain linear solver settings for `rho/U/rhoE` |

`solveMass`、`solveMomentum`、`solveEnergy` 通常都保留 `true`。`alphaHoT` 控制高阶项松弛，`omegaProjection` 控制反馈幅度，均为 `[0,1]`；`omegaProjection 0` 会跳过宏观求解。`macroWallLayers > 0` 只与 `luSgs` 组合且必须保留内部单元。其他高级项见 [接口参考 / Interface reference](docs/INTERFACES.md)。

Normally keep `solveMass`, `solveMomentum` and `solveEnergy` all `true`. `alphaHoT` relaxes the higher-order terms and `omegaProjection` weights feedback, both in `[0,1]`; `omegaProjection 0` bypasses the macro solve. `macroWallLayers > 0` requires `luSgs` and must leave interior cells. The interface reference gives other advanced controls.

### 5.3 判断结果 / Assess results

`tolerance` 同时约束外迭代宏观场变化和动理学变化；启用宏观求解时，内迭代残差还须达到 `macroTolerance`。`macroRequireConvergence` 和 `outerRequireConvergence` 决定未达标时是否报错退出；单看 `End` 不能判断收敛。`GSIS.profileTimings` 或对应分支的 `profileTimings` 可输出计时。对科学结果，应另外检查守恒平衡、关键量以及物理网格、速度域和时间步敏感性。

`tolerance` applies to both macro-field and kinetic changes in the outer iteration. With the macro solve enabled, the inner residual must also meet `macroTolerance`. `macroRequireConvergence` and `outerRequireConvergence` control whether unmet criteria terminate the run; `End` alone does not indicate convergence. Use `GSIS.profileTimings` or the branch's `profileTimings` for timing output. For scientific results, also inspect conservation balances, quantities of interest and sensitivity to the physical mesh, velocity domain and time step.

| 输出 / Output | 诊断 / What to inspect |
| --- | --- |
| `rho`, `U`, `T`, `p`, `rhoE` | 流场和总能量密度 / Flow fields and total energy density |
| `sigmaKinetic`, `qKinetic`, `sigmaTotal`, `qTotal`, `HoTSigma`, `HoTq` | 动理学应力、热流与合成闭合项 / Kinetic stress, heat flux and synthetic closure terms |
| `microResidual`, `macroResidual`, `macroInnerResidual` | 动理学及宏观迭代诊断；与日志结合判断 / Kinetic and macro iteration diagnostics; read alongside the log |
| `momentErrorRho`, `momentErrorMomentum`, `momentErrorEnergy` | 反馈后目标离散矩的偏差诊断；不是空间收敛指标 / Diagnostics for deviation from the target moments after feedback; not spatial-convergence metrics |

在 ParaView 中可使用 `paraFoam -case "$CASE"`（若安装提供），或在算例根目录创建空的 `case.foam` 后以 OpenFOAM Reader 打开。对于并行结果，可先重构再读取。

In ParaView, use `paraFoam -case "$CASE"` if your installation provides it, or create an empty `case.foam` in the case root and open it with the OpenFOAM Reader. For parallel output, reconstruct before reading if needed.

<a id="parallel-restart"></a>
## 6. 并行与续算 / Parallel runs and restarts

### 6.1 物理空间 MPI 与速度空间多线程混合并行 / Hybrid physical-space MPI & velocity-space threading

GSISOpenFOAM 支持二维混合并行：物理空间通过 OpenFOAM 原生 MPI 区域分解（ $`P_x`$ 进程），进程内通过持久 C++17 动态工作窃取线程池对离散速度空间、上风输运模板、矩规约、宏观 LU-SGS 残差/通量与全 Boltzmann 碰撞（线程安全 FFTW3）并行（ $`N_t`$ 线程，总核数 $`N_c = P_x \times N_t`$ ）。可通过环境变量 `GSIS_THREADS`（正整数或 `auto`/`0`）或在 `constant/DVMProperties` 中设置 `velocityThreads` 控制线程数（默认 `1`，环境变量优先）。所有 MPI 通信均严格在主线程完成（`MPI_THREAD_FUNNELED` 安全）。

GSISOpenFOAM supports hybrid 2D parallelism: physical-space MPI domain decomposition across $`P_x`$ ranks combined with an intra-rank persistent C++17 dynamic work-stealing thread pool ($`N_t`$ threads; total cores $`N_c = P_x \times N_t`$) over discrete velocities, upwind stencils, moment reductions, macroscopic LU-SGS fluxes/residuals, and full-Boltzmann collisions (thread-safe FFTW3). Set the thread count via `GSIS_THREADS` (positive integer or `auto`/`0`) or `velocityThreads` in `constant/DVMProperties` (default `1`; `GSIS_THREADS` takes precedence). All MPI calls remain strictly on the main thread (`MPI_THREAD_FUNNELED`-safe).

```bash
# Pure velocity-space dynamic threading (1 MPI rank x 4 threads, zero domain decomposition needed)
GSIS_THREADS=4 GSISFoam -case "$CASE" > "$CASE/log.threads" 2>&1

# Hybrid 2D parallelism (e.g. 2 physical-space MPI ranks x 4 velocity threads = 8 cores)
GSIS_THREADS=4 mpirun -np 2 GSISFoam -case "$CASE" -parallel > "$CASE/log.hybrid" 2>&1
```

以下是对第 3 节新算例的物理空间 MPI 启动方法。先生成网格，使用没有旧 `processor*` 的目录。`numberOfSubdomains`、`coeffs.n` 的乘积及 `mpirun -np` 必须一致；`empty` 方向不拆分。每个进程仍保存相应碰撞表和完整速度网格。

The following runs a fresh case from Section 3 with physical-space MPI. Generate the mesh first and use a directory without old `processor*` data. Match `numberOfSubdomains`, the product of `coeffs.n` and `mpirun -np`. Do not partition the `empty` direction. Each rank still holds its collision tables and the full velocity grid.

```bash
(
set -eu
cat > "$CASE/system/decomposeParDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
coeffs { n (2 1 1); }
EOF
decomposePar -case "$CASE" -time 0 -copyUniform \
    > "$CASE/log.decomposePar" 2>&1
mpirun -np 2 GSISFoam -case "$CASE" -parallel \
    > "$CASE/log.parallel" 2>&1
reconstructPar -case "$CASE" -latestTime \
    > "$CASE/log.reconstructPar" 2>&1
)
```

不同机器的 MPI 启动器、网络和调度设置可能不同；应使用 OpenFOAM 对应的 MPI 环境。

MPI launchers, network settings and schedulers vary between systems. Use the MPI environment associated with your OpenFOAM build.

若在 macOS 的 Open MPI／PRRTE 环境中遇到 `MPI_Init_thread` 失败，可用 `ifconfig -l` 确认可用网卡。对已经分区的本机单节点算例，可试以下命令，将 `en0` 换成实际活动网卡；其它平台或 MPI 启动器不要照搬这些参数。

If `MPI_Init_thread` fails on macOS with Open MPI and PRRTE, use `ifconfig -l` to identify available interfaces. For an already decomposed single-node case, try the following, replacing `en0` with the active interface. These options are specific to the launcher and platform.

```bash
PMIX_MCA_ptl_tcp_if_include=en0 \
    mpirun --mca prte_if_include en0 -np 2 \
    GSISFoam -case "$CASE" -parallel > "$CASE/log.parallel" 2>&1
```

### 6.2 续算检查 / Restart checklist

| 后端 / Backend | 必须保留的状态 / State to retain |
| --- | --- |
| `DVM` | 同一写出时刻的宏观场和全部 `f_<index>`；首次运行前设 `writeDistributions true;` / Macro fields and all `f_<index>` at the same saved time; set `writeDistributions true;` before the original run |
| `LBE` | 同一写出时刻的宏观场、全部 `lbe_g_<index>` 及 `<time>/uniform/LBEReferenceState`；首次运行前设 `writePerturbations true;` / Macro fields, all `lbe_g_<index>` and `<time>/uniform/LBEReferenceState` at the same saved time; set `writePerturbations true;` before the original run |

保持后端、速度网格、参考态和物理定义不变。在 `controlDict` 设置 `startFrom latestTime;`（或显式指定 `startFrom startTime; startTime <已保存时间>;`），并把 `endTime` 设到续算时刻以后。串行读取根目录时间场；原分区上直接并行续算则读取 `processor*/<time>/`，进程数保持不变。重新分区前应重构全部字段，保留对应的 `uniform/` 状态；检查 LBE 参考态是否已重构，缺失时从同一时间、同一次运行的分区输出中恢复，再在新目录以 `decomposePar -time <time> -copyUniform` 分区。

Keep the backend, velocity grid, reference state and physical inputs unchanged. In `controlDict`, set `startFrom latestTime;` (or use `startFrom startTime; startTime <saved time>;`) and set `endTime` beyond the restart time. Serial runs read the root time directories; parallel continuation on the original decomposition reads `processor*/<time>/` with the same rank count. Before repartitioning, reconstruct all fields and retain the matching `uniform/` state. Check that the LBE reference state was reconstructed. If absent, recover it from the matching time and run in the processor output before using `decomposePar -time <time> -copyUniform` in a new directory.

只有宏观场不能恢复完整动理学状态。若 LBE 日志显示 `LBE perturbations restored: 0/N`（`N` 为速度点数），这是重新初始化扰动，不是完整续算。改变分支、速度网格或碰撞物理时，另起新算例。

Macro fields alone cannot restore the kinetic state. `LBE perturbations restored: 0/N` in the log (`N` is the velocity count) indicates reinitialized perturbations, not a complete restart. Start a fresh case when changing the backend, velocity grid or collision physics.

<a id="troubleshooting"></a>
## 7. 排错 / Troubleshooting

| 现象 / Symptom | 第一项检查 / First check |
| --- | --- |
| `wmake` 或 `GSISFoam` 找不到 / Not found | 先加载 OpenFOAM，再按第 2 节加载包环境；确认 `command -v GSISFoam` 指向本包 / Load OpenFOAM and then the package environment; check that `command -v GSISFoam` resolves to this package |
| 边界库或 `gsisKineticValue` 找不到 / Library or patch type not found | 检查库是否已编译、`libs` 后缀与实际一致，以及工具是否继承包的库路径 / Check the built library, its suffix in `libs` and the tool's library search path |
| `Unsupported keyword` 或 `Unsupported ...` | 核对独立版的字典名称、大小写及所选分支；旧主工程字典需按第 4 节迁移 / Check the standalone dictionary names, case-sensitive values and selected branch; migrate older dictionaries using Section 4 |
| `solver ... not found` / Missing linear solver | `fvSolution.solvers` 要覆盖 `f_.*` 或 `lbe_g_.*`，以及所选宏观方法求解的字段 / Cover `f_.*` or `lbe_g_.*` and the fields solved by the selected macro method |
| 谱网格错误或速度对超限 / Spectral-grid or pair-count error | 核对速度域中心和三向宽度；直接法先减小速度点数或改用谱法确认流程 / Check the velocity-grid center and widths; for the direct method, reduce the node count or try the spectral kernel to check the workflow |
| `Unrealizable`、负温度或负分布 / Nonphysical state | 先核对物性、边界和初态，然后降低 `deltaT`、检查速度域和反馈幅度 / Check material properties, boundaries and initial conditions, then reduce `deltaT` and review velocity coverage and feedback strength |
| 宏观或外层残差不达标 / Convergence limit reached | 区分宏观平衡残差与分布变化，检查离散和耦合，然后再调整迭代上限；不要用关闭报错代替收敛 / Separate macro balance from distribution change, check discretization and coupling, then revisit iteration limits; suppressing errors does not establish convergence |
| 并行正常但重构不能续算 / Reconstructed case cannot restart | 核对时间、所有分布字段与 LBE 参考态，避免只重构 `U/T/p` / Check the time, complete distribution fields and LBE reference state; do not reconstruct only `U/T/p` |

进一步阅读：[接口参考](docs/INTERFACES.md)、[代码导读](docs/CODE_GUIDE.md)。报告问题时附上包版本、`WM_OPTIONS`、碰撞及宏观配置、首条错误及最小复现输入。

Further reading: [Interface reference](docs/INTERFACES.md), [Code guide](docs/CODE_GUIDE.md). When reporting an issue, include the package version, `WM_OPTIONS`, collision and macro configuration, the first error and the smallest input that reproduces it.
