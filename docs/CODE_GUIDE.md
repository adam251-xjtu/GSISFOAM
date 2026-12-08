# GSISOpenFOAM 代码导读

**GSISOpenFOAM Code Guide · 中文 / English**

本文面向希望阅读、调试或扩展 GSISOpenFOAM 源码的开发者，系统介绍其「**动理学求解模块 ↔ HoT + `kineticSolverBase` 通用桥梁 ↔ 宏观连续求解模块**」的积木式软件架构、二维混合并行引擎、核心物理不变量以及新增模块的二次开发流程。

This guide is intended for developers who want to read, debug, or extend GSISOpenFOAM. It documents the building-block architecture (**Kinetic Blocks ↔ HoT + `kineticSolverBase` Bridge ↔ Macroscopic Blocks**), the hybrid 2D parallel execution engine, the numerical invariants that must be preserved, and the step-by-step workflow for plugging in new components.

| 中文 | English |
| --- | --- |
| [1. 源码阅读顺序与模块地图](#reading-order) | [1. Reading Order & Module Map](#reading-order) |
| [2. 外层与内层 GSIS 耦合流程](#coupling-sequence) | [2. Outer & Inner GSIS Coupling Sequence](#coupling-sequence) |
| [3. 分布函数、松弛与全碰撞算子契约](#distribution-collision) | [3. Distribution, Relaxation & Full-Collision Contracts](#distribution-collision) |
| [4. 密度基宏观方程与边界通量无重复计数契约](#macro-boundary) | [4. Density Macro Equations & Boundary-Flux Contract](#macro-boundary) |
| [5. 物理空间 MPI × 速度空间动态线程池混合并行](#hybrid-parallelism) | [5. Hybrid 2D Parallelism (Physical MPI × Velocity Threads)](#hybrid-parallelism) |
| [6. 积木式二次开发指南](#extension-cookbook) | [6. Building-Block Extension Cookbook](#extension-cookbook) |
| [7. 编译顺序与目录归属](#build-ownership) | [7. Build Order & Ownership](#build-ownership) |

---

<a id="reading-order"></a>
## 1. 源码阅读顺序与模块地图 / Reading Order & Module Map

建议从顶层驱动程序 `applications/GSISFoam/GSISFoam.C` 开始阅读。驱动程序持有全部宏观 OpenFOAM 场（`rho`, `U`, `T`, `p`, `rhoE`, `mu`, `kappa`, `sigmaKinetic`, `qKinetic`, `HoTSigma`, `HoTq` 及动理学边界矩场）；动理学与宏观对象仅通过非拥有引用读写这些场。`main()` 中 `#include` 的 `.H` 文件属于驱动程序的逻辑分段，而非独立编译单元。

Start at `applications/GSISFoam/GSISFoam.C`. The driver owns all macroscopic OpenFOAM fields; kinetic and macroscopic objects operate on those fields through non-owning references. The `.H` fragments included inside `main()` are structural driver stages rather than standalone translation units.

```text
GSISFoam.C (Driver & HoT Coupling Bridge)
 ├── Kinetic Building Blocks (polymorphic via kineticSolverBase)
 │    ├── dvmKineticSolver.H       (Nonlinear f_0..f_{Nv-1}, 1D-factored Maxwellian, velocity-outer moments, active-set 5-moment projection)
 │    ├── batchedDvmTransport.H    (Matrix-free batched upwind sweeps, coalesced half-space MPI halos, stencil-level multithreading)
 │    ├── lbeKineticSolver.H       (Linearized lbe_g_0.., persistent M0, cached L(g))
 │    └── discreteBoltzmannCollision.H + dvmFft.H
 │         ├── relaxation: BGK | Shakhov | ESBGK (implicit FV diagonal)
 │         ├── fastSpectral (thread-safe FFTW3 Carleman convolution + 5-invariant fix)
 │         └── tcheremissine (momentum-grouped pairs + LBE CSR Jacobian)
 ├── HoT & Moment Bridge
 │    ├── constructHoT.H           (H_sigma = sigma_kin - sigma_NSF, H_q = q_kin - q_NSF)
 │    ├── projectMicroState.H      (Macro -> Micro conservative feedback)
 │    └── convergenceCheck.H / macroBalanceResidual.H
 ├── Macroscopic Building Blocks (macro/)
 │    ├── roeMacroFluxScheme.H     (Entropy-fixed Roe Riemann flux, multithreaded interior faces)
 │    ├── densityLuSgsIteration.H  (Matrix-free coupled LU-SGS with static CSR adjacency, zero-alloc fused FV residuals & Gauss-linear gradients)
 │    ├── compactDiffusiveFlux.H   (Zero-alloc face-normal NSF diffusive correction)
 │    ├── densityBasedMacroEquations.H / implicitMacroCorrection.H
 │    └── updateDensityMacroFlux.H / macroWallLayer.H
 └── Runtime Boundary & Threading Library (src/GSISKineticBoundaryConditions/)
      ├── gsisThreadPool.H         (Persistent C++17 work-stealing thread pool with selective per-worker wakeup)
      ├── gsisDVMDistributionFvPatchScalarField.{H,C}
      ├── gsisKineticValueFvPatchFields.{H,C}
      ├── gsisDVMPeriodicFvPatchScalarField.{H,C}
      ├── dvmBoundaryCache.{H,C}   (Mesh-scoped thread-safe outgoing/incoming flux & thread-local Maxwellian shape cache)
      └── cllDiscreteOperator.H / cllScattering.H / velocityReflection.H
```

| 文件或目录 / File or Directory | 核心职责 / Responsibility |
| --- | --- |
| `applications/GSISFoam/GSISFoam.C` | 顶层时间循环与外层/内层 GSIS 耦合主控流程 |
| `createFields.H`, `createControls.H` | 创建全部宏观场与诊断场；读取并正表校验字典控制项 |
| `kinetic/kineticSolverFactory.H` | 根据 `kineticSolver.type` 工厂构造 `DVM` 或 `LBE` 实例 |
| `kinetic/kineticSolverBase.H` | 定义窄虚接口（`advance`、`extractMoments`、`projectFromMacro`、`correctMacroConvectiveFluxes` 等） |
| `kinetic/dvmKineticSolver.H` | 非线性全分布输运、松弛/全碰撞推进、速度外循环融合矩提取与主动集五矩保守投影 |
| `kinetic/batchedDvmTransport.H` | 无矩阵批处理离散速度上风扫描、合并半空间非阻塞 MPI 通信与按速度模板动态并行 |
| `kinetic/lbeKineticSolver.H` | 线性化扰动分布、固定参考态 $`M_0`$ 、线性松弛与缓存全碰撞推进 |
| `kinetic/discreteBoltzmannCollision.H` | 共享 `fastSpectral`、`tcheremissine` 与五不变量守恒修正 `correctCollisionMoments()` |
| `kinetic/dvmFft.H` | 线程安全双精度 FFTW3 计划与 `thread_local` 对齐缓冲管理（`fftw_execute_dft`） |
| `constructHoT.H` | 计算高阶本构修正项 `HoTSigma` 与 `HoTq` |
| `macroEquations.H` 与 `macro/` | 守恒密度基宏观方程、Roe 通量及 3 种可插拔宏观迭代器（静态 CSR 融合 `luSgs` / `legacy` / `implicitDefectCorrection`） |
| `projectMicroState.H` | 将宏观目标态保守反馈至微观分布函数 |
| `convergenceCheck.H`, `macroBalanceResidual.H` | 外层宏观/微观残差与未松弛宏观守恒平衡残差检查 |
| `src/GSISKineticBoundaryConditions/` | C++17 线程池、分布边界、宏观矩驱动边界、周期速度映射、漫反射/镜面/CLL 散射核及正表校验 |

---

<a id="coupling-sequence"></a>
## 2. 外层与内层 GSIS 耦合流程 / Outer & Inner GSIS Coupling Sequence

每个外层耦合步（`gsisIter`）严格按照以下顺序执行：

Each outer coupling iteration (`gsisIter`) executes in the following fixed order:

1. **动理学推进** `kineticSolverPtr->advance()`：执行**一次**碰撞算子评估（隐式松弛或显式全碰撞）以及全部 $`N_v`$ 个离散速度的隐式有限体积对流输运。
2. **矩提取与边界同步** `extractMoments()` + `updateKineticBoundaryFields()`：用同一套速度求积权重计算 $`(\rho, \mathbf{u}, T, \rho E, \boldsymbol{\sigma}_{\mathrm{kin}}, \mathbf{q}_{\mathrm{kin}})`$ 并更新壁面/远场动理学矩场。
3. **构造 HoT 桥梁** `constructHoT.H`：计算 $`\mathbf{H}_\sigma = \boldsymbol{\sigma}_{\mathrm{kin}} - \boldsymbol{\sigma}_{\mathrm{NSF}}\vert_{\mathrm{kin}}`$ 与 $`\mathbf{H}_q = \mathbf{q}_{\mathrm{kin}} - \mathbf{q}_{\mathrm{NSF}}\vert_{\mathrm{kin}}`$ （可乘 `alphaHoT`）。
4. **冻结宏观边界基准** `beginMacroBoundaryUpdate()`：快照当前动理学分子边界通量基准。
5. **宏观内循环** `macroEquations.H`（最多 `macroMaxIter` 步）：保持 $`(\mathbf{H}_\sigma, \mathbf{H}_q)`$ 不变，但每步用演化中的宏观场重新计算对流通量 $`\mathbf{F}_c(\mathbf{W})`$ 与 $`\boldsymbol{\sigma}_{\mathrm{NSF}}, \mathbf{q}_{\mathrm{NSF}}`$ ，直至 `macroBalanceResidual.H` 满足 `macroTolerance`。
6. **保守反馈** `projectMicroState.H` → `projectFromMacro()`：将目标宏观状态 $`\mathbf{W}^{\mathrm{target}}`$ 投影回 $`f_j`$ （`DVM`）或 $`g_j`$ （`LBE`）。
7. **外层收敛判定** `convergenceCheck.H`：同时检查宏观迭代变化量、宏观守恒残差与分布变化量。

> **关键不变量 / Critical Invariants**：
> - 切勿将 `extractMoments()` 移过 `constructHoT.H`，也切勿跨动理学步复用旧的壁面通量增量。
> - 物理时间历史（`oldTime()`）在进入耦合循环前分配完毕；宏观内循环只求解合成方程，**不得推进物理时间**。

---

<a id="distribution-collision"></a>
## 3. 分布函数、松弛与全碰撞算子契约 / Distribution, Relaxation & Full-Collision Contracts

- **存储与矩一致**：`DVM` 为每个离散速度维护一个质量分布场 `f_<dv>`，`LBE` 维护扰动场 `lbe_g_<dv>` 与持久参考态 `M0`。二者私有继承同一 `discreteBoltzmannCollision` 基类，确保速度排序 `xi_` 与求积权重 `weights_` 完全一致。
- **隐式松弛模型（`BGK` / `Shakhov` / `ESBGK`）**：
  - `DVM` 在 `advance()` 中将碰撞损失频率以 `fvm::Sp(1.0/tau, f_[dv])`（或 `batchedDvmTransport` 的等价无矩阵对角项）隐式装入有限体积方程（`ESBGK` 使用 $`\tau = \mu / (p\,\mathrm{Pr})`$ 并在各向异性协方差矩阵 $`\mathbf{A}`$ 失正定时逐单元安全回退至 `BGK`），因此无需显式碰撞时间步限制，可直接运行于 `steady` 模式。
  - `LBE` 在参考态 $`M_0`$ 处构造完全一致的线性化 Fréchet 导数（含 `Shakhov` 热流项与 `ESBGK` 应力项）。
- **全碰撞核（`fastSpectral` / `tcheremissine`）**：
  - `fastSpectral` 通过 `dvmFft.H` 的线程安全可复用 FFTW3 计划（`fftw_execute_dft` + `thread_local` 缓冲）计算增益-损失谱卷积，并可选调用 `correctCollisionMoments()`（5×5 主元消去 `solveMomentSystem5`）消除有限网格上的离散质量、动量与能量生成误差。修改谱网格时须保持傅里叶排序、零填充与归一化与 `dvmFft.H` 一致。
  - `tcheremissine` 按总动量对速度对分组并投影到能量兼容速度对，天然满足离散五不变量守恒与 $`Q(M,M) = 0`$ ；在 `LBE` 中启动时可装配精确 CSR 雅可比矩阵，大幅加速单步评估。
- **碰撞修正 vs. 宏观反馈投影**：
  - `correctCollisionMoments()` 作用于有符号的碰撞源项 $`Q_j`$ ，不施加正性约束；
  - `projectCellMoments()` 作用于 `DVM` 分布函数 $`f_j \ge f_{\min}`$ ，采用带缩放中心基的加权最小二乘主动集投影（active-set five-moment projection）；若目标矩落出有限速度盒可实现锥，会显式报错而非破坏守恒性。
- **`LBE` 参考态持久性**：修改参考态（`p0`, `U0`, `T0`）或速度网格后，必须重建参考平衡响应与线性化缓存；`DVM`（`f_*`）与 `LBE`（`lbe_g_*` + `uniform/LBEReferenceState`）续算格式互相独立。

---

<a id="macro-boundary"></a>
## 4. 密度基宏观方程与边界通量无重复计数契约 / Density Macro Equations & Boundary-Flux Contract

- **宏观变量与本构符号约定**：
  - 守恒增量为质量、动量与总能 $`(\rho, \rho\mathbf{u}, \rho E)`$ ，压力由 $`p = \rho R T`$ 恢复。
  - NSF 应力与热流符号约定为：
    ```cpp
    sigmaNSF = -2.0 * mu * dev(symm(grad(U)));
    qNSF     = -kappa * grad(T);
    ```
  - 宏观方程装配与 `macroBalanceResidual.H` 残差评估必须严格保持同一符号约定。
- **分子边界通量无重复计数（`correctMacroConvectiveFluxes()`）**：
  - 在动理学边界上，分子质量、动量、能量通量 $`(\Phi_\rho, \boldsymbol{\Phi}_m, \Phi_E)`$ 替代宏观边界面通量。
  - 由于宏观方程会在包含边界面在内的所有面上统一累加 $`\nabla \cdot \boldsymbol{\sigma}_{\mathrm{tot}}`$ 与 $`\nabla \cdot (\boldsymbol{\sigma}_{\mathrm{tot}} \cdot \mathbf{u} + \mathbf{q}_{\mathrm{tot}})`$ ，`correctMacroConvectiveFluxes()` 在写入边界对流通量时必须减去边界面上的扩散应力与热流贡献：

    ```math
    F_\rho^{\mathrm{conv}} = \Phi_\rho, \qquad
    \mathbf{F}_m^{\mathrm{conv}} = \boldsymbol{\Phi}_m - \boldsymbol{\sigma}_{\mathrm{tot}} \cdot \mathbf{S}_f, \qquad
    F_E^{\mathrm{conv}} = \Phi_E - (\boldsymbol{\sigma}_{\mathrm{tot}} \cdot \mathbf{S}_f) \cdot \mathbf{u} - \mathbf{q}_{\mathrm{tot}} \cdot \mathbf{S}_f
    ```

  - 遗漏该减法会导致边界扩散输运被重复计数。
- **网格级边界缓存（`dvmBoundaryCache`）**：同一网格上的全部 $`N_v`$ 个分布场共享一个线程安全边界缓存（配合 `thread_local` 反射 Maxwellian 形状缓存与冻结壁面态快速读路径）；每次分布更新（`advance()` 或 `projectFromMacro()`）后必须先同步缓存，再计算壁面分子通量。

---

<a id="hybrid-parallelism"></a>
## 5. 物理空间 MPI × 速度空间动态线程池混合并行 / Hybrid 2D Parallelism

GSISOpenFOAM 采用**二维混合并行架构**，将物理空间分解与速度空间并行解耦：

GSISOpenFOAM uses a **hybrid 2D parallel architecture** decoupling physical-space and velocity-space concurrency:

- **物理空间 MPI（ $`P_x`$ 进程）**：通过 OpenFOAM 原生 `decomposePar` 与 `mpirun` 划分物理网格；`batchedDvmTransport.H` 将全部 $`N_v`$ 个速度场的处理器边界交换合并为仅针对外向半空间的非阻塞批量通信，并按速度模板收敛剪枝。
- **速度空间与单元块动态线程池（进程内 $`N_t`$ 线程）**：`gsisThreadPool.H` 提供无 OpenMP 依赖的持久 C++17 动态工作窃取线程池（通过 `GSIS_THREADS` 或 `DVMProperties.velocityThreads` 控制），采用按需唤醒（仅唤醒有任务块的线程）与短自旋-休眠屏障，天然适应异构多核（如性能核+能效核）负载均衡。
  - **速度空间并行**：批处理上风输运（按速度模板 `stencils_` 分配）、壁面边界同步与评估（`dvmBoundaryCache`）、速度外循环融合矩规约（`extractMomentsFused()`，连续流式访问每个 `f_[dv]` 消除 TLB 抖动）以及正性检查（`checkTransportPositivity()`）。
  - **单元块与全碰撞并行**：1D 因式分解 Maxwellian 与 Shakhov 平衡态构造、宏观向微观投影反馈（16 单元块无伪共享写回），以及 `fastSpectral`（FFTW3 `fftw_execute_dft` 线程安全）/ `tcheremissine` 全 Boltzmann 碰撞源评估（无需跨进程 3D FFT 转置）。
  - **宏观 LU-SGS 优化与并行**：`densityLuSgsIteration.H` 在静态网格上预计算面几何与下/上三角 CSR 邻接表，在 `Gauss linear` 格式下提供零临时场分配的并行梯度与融合 FV 残差装配，配合并行 Roe 通量与紧致扩散修正。
- **MPI 线程安全契约**：所有 `Pstream` / MPI 调用严格限定在主线程（`tid == 0`），仅需标准 `MPI_THREAD_FUNNELED` 支持。

---

<a id="extension-cookbook"></a>
## 6. 积木式二次开发指南 / Building-Block Extension Cookbook

得益于窄虚接口与 HoT 解耦，扩展任意模块均只需触碰单一目录：

Because kinetic and macroscopic blocks communicate strictly through `kineticSolverBase` and $`(\mathbf{H}_\sigma, \mathbf{H}_q)`$, extensions stay localized to a single directory:

1. **新增碰撞算子 / Add a Collision Kernel**：
   - 仅修改 `applications/GSISFoam/kinetic/discreteBoltzmannCollision.H` 与 `src/GSISKineticBoundaryConditions/gsisCheckKeywords.H` 白名单；
   - 遵守 `xi_` 排序与 `weights_` 权重，调用或内生满足五不变量守恒，并实现 `linearizedCollision()`（及可选 `prepareLinearization()`）即可让 `DVM` 与 `LBE` 同时自动继承。
2. **接入全新的 Boltzmann 求解器 / Plug in a New Kinetic Solver**：
   - 继承 `kinetic/kineticSolverBase.H`，实现 `advance()`、`extractMoments()`、`projectFromMacro()`、`beginMacroBoundaryUpdate()`、`macroBoundaryFlux()`、`updateKineticBoundaryFields()`；
   - 在 `kinetic/kineticSolverFactory.H` 中注册新类型名称——无需修改 `GSISFoam.C`、`constructHoT.H` 或 `macro/` 即可直接享受全部宏观合成加速。
3. **新增宏观连续求解器或迭代器 / Plug in a New Macroscopic Iterator**：
   - 在 `applications/GSISFoam/macro/` 中新增迭代器头文件，通过驱动持有的 `HoTSigma`、`HoTq` 与 `kineticSolverPtr->correctMacroConvectiveFluxes()` 读取动理学信息；
   - 在 `createControls.H` 与 `macroEquations.H` 中注册新 `iterationMethod`，并确保与 `macroBalanceResidual.H` 使用完全一致的守恒残差口径（参考 `densityLuSgsIteration.H` 的实现模式）。

---

<a id="build-ownership"></a>
## 7. 编译顺序与目录归属 / Build Order & Ownership

- 根目录 `./Allwmake` 按固定顺序构建：先编译 `src/GSISKineticBoundaryConditions/` 生成动态库，再编译 `applications/GSISFoam/` 生成 `GSISFoam` 可执行文件。
- 每个目标拥有独立的 `Make/files` 与 `Make/options`；`etc/environment` 配置包内 `platforms/$WM_OPTIONS/{bin,lib}` 路径并定位 FFTW3，不依赖外部兄弟源码目录。
- 修改边界库头文件后须先重编边界库再重编求解器，或直接在包根目录运行 `./Allwmake`。

进一步阅读：[用户手册](../README.md) · [接口参考](INTERFACES.md)

Further reading: [User guide](../README.md) · [Interface reference](INTERFACES.md)
