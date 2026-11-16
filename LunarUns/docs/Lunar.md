# LunarUns：非结构网格上的月球单流体 Hall-MHD（含电阻性月球内部）

把结构网格程序 `MPCNS_Mercury` 的 `Z3_Lunar`（LunarZ3，只算外部等离子体）移植到非结构胞腔复形上，并像水星分支一样加入**月球内部的电阻**（径向电导率剖面）。
代码分块与火星分支相同：`Common/`（模型无关，命名空间 `mhd`）、`LunarUns/`（月球专有，命名空间 `lunar`）；可执行文件 `LunarUns`，与水星/火星互不依赖。

## 文件
| 内容 | 位置 |
|---|---|
| 求解器 | `LunarUns/driver/LunarSolver.{h,cpp}`，入口 `LunarUns/main.cpp` |
| 电导率剖面（表格 → σ(r) → η(r)） | `LunarUns/physics/Conductivity.{h,cpp}` |
| 参数模板 | `case_template/Lunar/`：`01_Meshgen/{config.yml,mesh.txt}`、`02_LunarRun/{config.yml,physics,numerics,run}.txt`、`03_LunarRefine/{config.yml,refine.txt}`、`04_LunarRunFine/{config.yml,run.txt}`，分区用 `case_template/common/partition.txt` |
| 测试 | `LunarUns/tests/test_lunar.cpp`（`test_lunar_np1/np4`） |
| 结果速查（无需 ParaView） | `LunarUns/tools/lunar_profile.py <geometry_dir> <fields_final.unsb>`：日-月连线上的 ρ、\|u\|、B，以及月内各半径段的感应场 |
| 共享部分的改动 | `CubedSphereSpec::core_cube`（立方球 + 实心核心立方体，`mpcns_pre` 键 `cs_core_cube`、`cs_core_shape`）；`ImplicitInduction::set_edge_resistivity`（逐边电阻率）。两者默认关闭，水星/火星路径不变 |

运行：`./install.sh <work> Lunar`，然后依次进入 `CASE/01_Meshgen`（`./mpcns_pre`）、`02_LunarRun`（`./LunarUns`）、`03_LunarRefine`（`./mpcns_pre`）、`04_LunarRunFine`（`./LunarUns`）。参数分布见 `case_template/README.md`。

## 与 LunarZ3 的对应
| | LunarZ3（结构网格） | 本分支 |
|---|---|---|
| 流体 | 单 H⁺ 五方程 Euler，Rusanov，一阶 | 同；`second_order=1` 可选（限制器 MUSCL + `recon_rel_limit`） |
| 源项 | `w_H J×B`，`−w_H ∇p_e`（p_e = p_H），`w = n/n_e,eff`，`n_e,eff=√(n²+0.01²)` | 同（能量用中点速度做功，同水星） |
| 理想 EMF | UCT | `Common/induction/IdealEMF`（任意价态边，无极点/奇异边特殊处理） |
| 双极 EMF | `−pressure_coef ∇p_e/n_e,eff`（节点压强） | 同 |
| Hall | 显式 + whistler Rusanov 耗散，径向 taper r_min=1.1、r_max=1.2 | **半隐式**（E 为未知量，GMRES，`ImplicitInduction`），同一 taper |
| 月面 | 吸收：流向月面复制（吸收），离开月面反射法向速度 | 同（`GhostFn`） |
| 月球内部 | Solid 块，B 不推进 | **电阻性内部**：`∂B/∂t = −∇×(η∇×B)`，η(r) 来自电导率表，与等离子体中的感应方程在同一个隐式系统中求解 |
| 月面 EMF | 由流体单侧状态得到 | 表面边 = 固体与流体共享的边：显式部分为 0，由电阻层的隐式解 `E = ηJ` 决定（见下） |
| 密度下限 | 来流密度 × 1e-3，保速度与热压 | 同（`lunar_rho_floor_frac`） |
| 人工电阻 | `arti_eta_max=0`（关），另有一个固定位置的局部人工电阻斑 | **未移植**（参考算例中全局人工电阻为 0；局部斑是针对那套网格的补丁） |
| 网格 | 立方球，Solid 块 | 立方球 + 实心核心立方体（月心以内全部是网格，无内边界） |

## 参考量与来流
无量纲化用来流本身：`U_ref=400 km/s`、`n_ref=5 cm⁻³`、`T_ref=1.5e5 K`、`B_ref=1 nT`、`L_ref=1737.4 km`（时间单位 L/U = 4.34 s）。
来流（`physics.txt`，单位与原表相同）：`sw_n_cc 5`、`sw_T_K 150000`、`sw_u_kms -400 0 0`、`sw_B_nT 0 0 2`。
由此（程序启动时打印）：ρ=1，p=7.79e-3，声速 0.114（M_s=8.8），Alfvén 速度 0.049（M_A=20.4），**β=6.5**；hall_coef=1.43e-3，pressure_coef=2.39。

## 月球内部电导率
表（`lunar_sigma_r` / `lunar_sigma_S_m`，单位 R_L 与 S/m，原样来自给定的数据）：

| r [R_L] | 0.02 | 0.10 | 0.20 | 0.30 | 0.40 | 0.50 | 0.60 | 0.70 | 0.80 | 0.85 | 0.97 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| σ [S/m] | 5.13e-1 | 3.28e-1 | 1.81e-1 | 8.46e-2 | 3.05e-2 | 1.15e-2 | 4.28e-3 | 1.12e-3 | 7.95e-5 | 7.96e-8 | **0** |

- **插值**：r ≤ 0.85（`lunar_sigma_log_r_max`）的各段在 log σ 中线性插值；0.85 → 0.97 在 σ 中线性插值；r < 0.02 取 σ(0.02)；r ≥ 0.97 取 0（绝缘月壳）。
- **关于 0.97 处的 "inf"**：原数据中 0.97 R 一栏写的是 inf。按"对数插值会出错、改用线性插值"的说法，以及电导率随深度增大的趋势，这里把它理解为**电阻率无穷大 = 电导率 0（绝缘体）**，在 txt 里写成 0。若原意不同，只需改这一个数。
- **磁扩散率**：`η_nd = 1/(μ0 σ U_ref L_ref)`（μ0 U L = 8.73e5），即 σ=0.513 → 2.2e-6（近似理想导体），σ=7.95e-5（0.8 R）→ 1.4e-2，σ=7.96e-8（0.85 R）→ 14。
- **上限 `lunar_eta_cap`**（σ=0 时也取它）：绝缘体在这种形式里是 η→∞，隐式系统的刚度 ∝ η dt/h²，所以必须截断。截断值等价于一个"漏电"电导率 σ_floor = 1/(μ0 U L η_cap)。它会让太阳风对流电场 E0=−u×B 在月壳中驱动 J=E0/η 的电流，产生虚假的感应场（单极感应），所以不能取太小。粗网格（36288 单元，12 rank，t=20）试验：

| η_cap | σ_floor [S/m] | 月壳 0.8–1 R 内 \|B−B_imf\|/B_imf | 向阳面第一层流体单元 B_z（B_imf=2） | 尾迹 x=−1.04 处 B_z | 墙钟时间 |
|---|---|---|---|---|---|
| 10 | 1.1e-7 | 0.39 | 2.68 | 3.95 | 25 s |
| 100 | 1.1e-8 | 0.21 | 2.22 | 4.00 | 31 s |
| **1000（默认）** | 1.1e-9 | 0.18 | 2.12 | 4.01 | 50 s |
| 1e4 | 1.1e-10 | 0.18 | — | 4.01 | 87 s |
| 理想导体（`lunar_resistive 0`） | ∞ | 0 | **60**（磁场堆积） | 0.48 | 46 s |

  η_cap=1000 与 1e4 的差别约 3 %，所以取 1000 为默认。剩下约 18 % 的月内场偏离不是截断造成的：这组来流 β=6.5，空腔尾迹的压力平衡要求 B ≈ B_imf√(1+β)（尾迹实测 B_z≈4 = 2 B_imf），而绝缘月球内部是与外部衔接的势场，向夜侧增强的尾迹场就延伸到月内。理想导体月球则完全不同（向阳面磁场堆积到 30 倍），说明内部电导率确实决定了月面附近的磁场。
- **哪些边带电阻**：凡是与固体单元相邻的边（包括月面上的边），η 取边中点半径处的值；纯流体边 η=0。月面边的显式 EMF 置 0，再由隐式系统 `E = ηJ` 给出，因此月面不是理想导体；η 很大时 J≈0，月面电场由周围（等离子体侧）决定，接近绝缘体的极限。

## 网格：为什么用"实心核心立方体"，不在 0.02 R 开孔
- `cs_core_cube 1`：r < `cs_r_in`（默认 0.4）的区域是一个 `cs_ncube³` 的结构块，节点映射 `x = r_in[(1−ρ²)·0.65·s + ρ³·d(s/ρ)]`（s∈[−1,1]³，ρ=max|s_i|，d = 等角方向），月心附近是笛卡尔网格，ρ=1 时恰好是六个面板第 0 层的节点（同一个节点键，严格共形）。整个月球没有内边界、没有极点和奇点，也不需要对 0.02 R 做任何放大。
- 在 0.02 R 开孔的问题：(1) 孔附近立方球单元切向尺寸 ~0.003、径向 ~0.05，极端各向异性；(2) 更重要的是，本程序的电阻算子（边上的 curl-curl）在**固体区域的外边界**上自然满足"切向 B = 0"（测试 D 中验证），开孔就等于在 0.02 R 处放了一个人为的磁边界条件。用核心立方体时固体被流体完全包住，不存在这样的边界。
- 用户提出的"面板只用 1 个网格放在球心，再加密"的方案：本框架的加密是每个粗六面体内的各向同性八叉树（2:1 平衡），从 1 个网格出发要加密 4 级才得到每面板 16 个单元，且外部流体区也必须一起加密，径向拉伸也无法通过加密得到。核心立方体在一次生成中就得到同样的拓扑（中心块 + 6 面板），代价只有 `ncube³` 个固体单元（默认 1728 个）。
- 默认粗网格（`mesh.txt`）：`cs_ncube 12`，核心 r<0.4，固体层 0.4→1.0 共 12 层（dr=0.05，0.80/0.85/0.97 都落在层节点上），流体 28 层（增长率 1.08，向阳面首层 ~0.03），外边界椭球 x∈[−10,4]、y,z∈[−6,6]；36288 单元（固体 12096），拓扑 Euler 数 1，全部体积与 Hodge 星为正。

## 数值方法要点
- 时间推进：前向 Euler 流体 + 半隐式感应（`time_order=1`，与水星/火星相同），GMRES 中同时含 Hall（等离子体，taper 1.1–1.2）与内部电阻；入流边 E=−u×B_imf 为 Dirichlet。
- 预条件：块 Jacobi ILU(0)，`induction_ilu_shift 0.3`（取 0 时不稳定：GMRES 不收敛），粗网格 cap=1000 时 3–5 次/步（不用 ILU 时 5–8 次，墙钟相同，但 divB 从 3e-15 变成 1e-12）。
- divB：只通过 `B −= dt d₁E` 更新，任何 GMRES 精度下都保持在圆整误差（粗网格 ≤ 7e-15，细网格 5e-14）。

## 验证
`ctest`（`test_lunar_np1/np4`）：
- A 电导率剖面：表格点精确，0.5–0.6 中点等于几何平均（对数插值），0.85–0.97 中点等于算术平均（线性），r<0.02 为常数，r>0.97 为 0 → η=cap；
- B 球形网格：Euler 数 1，无内边界面，固体体积与 4π/3 相差 −3 %（6 单元/面板的多面体近似）；
- C 远离月球的均匀来流（Hall + 双极开）：6 步后 U、感应通量变化 1e-17 量级；
- D 实心立方体中的电阻衰减：`B_x = sin(ky) sin(kz)` 按 `exp(−2ηk²t)` 衰减，误差 0.3 %（逐边电阻率设定）；divB 9e-16；
- E 粗球网格上 40 步月球算例：divB 1e-16，质量经向阳面吸收而减少；np=1 与 np=4 一致（质量相同到 10 位）。

粗网格整算例（12 rank，t=0→20，一阶）：1957 步、50 s；尾迹 x=−1.04 处 ρ=0.013、B_z=4.0；向阳面来流不受扰动（x≥1.04 处 ρ=1、B_z=2.0）。二阶（`second_order=1`）同样稳定，3207 步、69 s，尾迹更深（x=−1.04 处 ρ=2.5e-3）。
加密（`03_LunarRefine` 默认）：36288 → 398335 单元，B 转移 divB 1.4e-10；细网格续算（48 rank）稳定，加密后约 200 步的过渡期 GMRES 接近 100 次/步（约 1.1 s/步），之后降到 ~24 次/步；不加密月壳（`refine_solid_max_level 0`）不减少迭代次数（刚度来自与最细流体单元共享的月面边）。

## 未做 / 注意
- 与结构网格 LunarZ3 没有逐点对比（参考算例的来流参数不同，旧程序没有内部电阻）。
- 细网格只跑了几百步，长时间细网格结果和稳态尾迹的定量分析没做；过渡期 GMRES 达到 `induction_max_it=100` 的步里 E 不完全收敛（divB 不受影响，只影响这些步的精度）。
- η_cap 是绝缘体的替代；若需要更接近理想绝缘体（例如研究月内感应场的细节），可增大 `lunar_eta_cap`，代价是 GMRES 次数（1e4 时粗网格约 10–15 次/步）。
- 内部只有电阻扩散，没有月球内禀磁场或剩磁（`num_of_dipole 0`，与参考设置相同）；来流是稳态的，所以良导体核心（r<0.4，η~1e-6）内的场保持初始的 IMF。

## 复现命令
```sh
export PATH=/workspace/software/openmpi-5.0.11/bin:$PATH
cmake -S . -B build -DUNS_BUILD_TESTS=ON && cmake --build build -j && (cd build && ctest -R lunar)
./install.sh <work> Lunar                                  # 或 cmake -S . -B build -DUNS_CASE_MODEL=Lunar && cmake --install build --prefix <work>
cd <work>/CASE/01_Meshgen && ./mpcns_pre                   # 36288 单元，12 个分区
cd ../02_LunarRun && ./LunarUns                            # t = 0 -> 20，约 50 s
./LunarUns lunar_eta_cap=10 output_dir=DATA_cap10 write_vtk=0      # 上限试验（另见 100 / 1e4，lunar_resistive=0 为理想导体）
./LunarUns second_order=1 output_dir=DATA_o2 write_vtk=0           # 二阶
python3 <repo>/LunarUns/tools/lunar_profile.py ../01_Meshgen/geometry DATA/fields_final.unsb 0.15
cd ../03_LunarRefine && ./mpcns_pre                        # 398335 单元，48 个分区
cd ../04_LunarRunFine && ./LunarUns max_Time=20.5          # 细网格续算（过渡期约 1.1 s/步）
```

## 开发记录（2026-11-16）
1. 需求：把 `tmp/Lunar/MPCNS_Mercury/Z3_Lunar`（旧框架、只算外部流体）用 MPCNS_Uns 新框架实现为 Lunar 分支，像水星一样包含内部电阻；单流体；配齐 config / txt / case 模板；参数不写死但也不过度通用。给定：太阳风参数表、11 点电导率表（0–0.85 R 对数插值，0.85–0.97 R 线性插值，从 0.02 R 起）；可以放大 0.02 R，或考虑"球心 1 个网格 + 加密"。
2. 阅读旧 LunarZ3：单 H⁺、吸收月面（`BC_UH_Absorbing_`）、Hall 显式 + taper 1.1–1.2、双极 p_e=p_H、密度下限 1e-3 来流、Solid 块不推进、无内部电阻；局部人工电阻斑（未移植）。
3. 设计：独立分支 `LunarUns`（仿 MarsUns），复用 Common 的通量、UCT、CT、隐式感应；内部电阻经新增的 `ImplicitInduction::set_edge_resistivity` 逐边给出（水星的 tanh 窗不动）。网格选"核心立方体"而非开孔或从 1 个网格加密（理由见上文"网格"一节）。
4. 测试第一版：电阻衰减测试用薄板中的 `B_y = sin(πx)`，衰减快了 4 个量级。原因不是代码：边上 curl-curl 的自然边界条件是固体外边界上切向 B = 0，薄板的 z 边界把 B_y 杀掉了。改用满足该条件的 `B_x = sin(ky) sin(kz)`，与精确衰减率差 0.3 %。这一结论也是不开孔的又一理由。球网格体积测试容差由 2 % 放宽到 5 %（6 单元/面板的多面体近似为 −3 %）。
5. 粗网格首次整算例（η_cap=10）：稳定，但月壳内场偏离 IMF 39 %、向阳面第一层 B_z=2.68。做 η_cap 扫描（10 / 100 / 1000 / 1e4）与理想导体对比（表见上），1000 与 1e4 相差 3 %，默认改为 1000；剩余偏离来自高 β（6.5）尾迹压缩的势场延伸。
6. 预条件：cap=1000 时 ILU(0)（shift 0.3）4.9 次/步，Jacobi 7.8 次/步，墙钟相同，ILU 的 divB 更小（3e-15 对 1e-12），保留 ILU；细网格上 shift 0 使 ILU 不稳定（GMRES 不收敛），restart 20 与 60 差别很小。
7. 加密与细网格：默认 `refine.txt` 得到 398335 单元，续算稳定；`refine_solid_max_level 0` 不减少 GMRES 次数，模板保留 1。二阶粗网格稳定。
8. 全部 25 个 ctest 通过（原有 23 个 + `test_lunar_np1/np4`），水星/火星结果不受影响（两处共享改动默认关闭）。
