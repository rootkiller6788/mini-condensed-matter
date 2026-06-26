# mini-quantum-hall — 量子霍尔效应

> 参考 MIT 8.511 / Prange & Girvin / Jain

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Partial+ (3 applications: metrology, interferometry, resistance standard)
- **L8**: Partial+ (Ising + Fibonacci anyon categories fully implemented)
- **L9**: Partial (documented)

**include/ + src/ total**: 5181 lines ✅ (threshold: 3000)

---

## 九层知识覆盖摘要

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| L1 | Definitions | COMPLETE | Landau levels, filling factor, conductivity tensor, von Klitzing constant, flux quantum |
| L2 | Core Concepts | COMPLETE | IQHE plateaus, FQHE Laughlin/Jain states, chiral edge states, anyon types |
| L3 | Math Structures | COMPLETE | Berry curvature, Chern number, Hofstadter spectrum, Laguerre/Hermite polynomials |
| L4 | Fundamental Laws | COMPLETE | TKNN formula, Kubo formula, Laughlin gauge argument, Streda formula, edge-bulk correspondence |
| L5 | Computational Methods | COMPLETE | FHS Chern number, Pfaffian computation, Kubo evaluation, Hofstadter generation |
| L6 | Canonical Systems | COMPLETE | Laughlin wavefunction (m=3,5,7), Moore-Read Pfaffian, Jain CF, Halperin bilayer |
| L7 | Applications | Partial | Resistance standard, anyon interferometry, shot noise measurement |
| L8 | Advanced Topics | Partial | Ising anyons, Fibonacci anyons, modular S/T matrices, topological entanglement entropy |
| L9 | Research Frontiers | Partial | Fractional Chern insulators, twisted bilayer graphene FQHE (documented) |

## 核心定义 (L1)

| 结构体 | 描述 |
|--------|------|
| `landau_level_t` | Landau 能级: E_n = ℏω_c(n+1/2), 简并度 N_Φ = eB/(2πℏ) |
| `filling_factor_t` | 填充因子 ν = n_e·h/(eB) |
| `conductivity_tensor_t` | 二维电导张量 σ = [[σ_xx, σ_xy], [-σ_xy, σ_xx]] |
| `resistivity_tensor_t` | 二维电阻张量 ρ = σ⁻¹ |
| `flux_quantum_t` | 磁通量子 Φ₀ = h/e |
| `iqhe_state_t` | IQHE 态: ν ∈ ℤ, σ_xy = ν·e²/h |
| `fqhe_state_t` | FQHE 态: ν = p/q, 准粒子电荷 e* = e/q |
| `anyon_t` | 任意子: 交换相位 θ = πν |
| `berry_curvature_t` | Berry 曲率 Ω(k) = ∂ₓA_y - ∂_yA_x |
| `chern_number_t` | Chern 数 C ∈ ℤ, σ_xy = C·e²/h |

## 核心定理 (L4)

| 定理 | 公式 | 证明思路 |
|------|------|----------|
| **TKNN** | σ_xy = (e²/h)·C | Kubo公式 → Bloch波函数 → Berry曲率积分 = 2π·C |
| **Laughlin规范论证** | σ_xy = ν·e²/h | 绝热插入磁通量子Φ₀ → 输运ν个电子 |
| **边界-体对应** | N_edge = |C| | 体拓扑不变量决定边界手征模数目 |
| **Streda公式** | σ_xy = e·(∂n/∂B)_μ | 热力学导数与输运系数的关系 |
| **TKNN不变量** | σ_H = (e²/h)·Σ_n C_n | 占据能带Chern数求和 |
| **Diophantine方程** | r = p·s_r + q·t_r | Hofstadter能隙的Hall电导标号 |

## 核心算法 (L5)

| 算法 | 复杂度 | 描述 |
|------|--------|------|
| FHS Chern数计算 | O(Nx·Ny·N_bands) | 离散格点上的Fukui-Hatsugai-Suzuki方法 |
| Pfaffian计算 | O(N³) | 反对称矩阵的Pfaffian (递归+分块) |
| Kubo公式求值 | O(N²_states) | Hall电导的线性响应计算 |
| Hofstadter谱生成 | O(q³·N_kx) | Harper方程的q×q对角化 |
| Buttiker方程求解 | O(N³_contacts) | 多端Hall bar的Gauss消元 |

## 经典系统 (L6)

| 系统 | 波函数 | ν |
|------|--------|-----|
| Laughlin态 | Ψ = Π_{i<j}(z_i-z_j)^m·e^{-Σ|z|²/4} | 1/m |
| Moore-Read Pfaffian | Ψ = Pf(1/(z_i-z_j))·Π(z_i-z_j)²·e^{-Σ|z|²/4} | 5/2 |
| Jain CF态 | Ψ = P_LLL[Φ_p·Π(z_i-z_j)²] | p/(2p+1) |
| Halperin (m,m,n) | Ψ = Π(z1_i-z1_j)^m·Π(z2_i-z2_j)^m·Π(z1_i-z2_j)^n·高斯 | 2/(m+n) |
| Read-Rezayi Z_k | SU(2)_k WZW 关联函数 | k/(kM+2) |

## 九校课程映射

| 学校 | 课程 | 覆盖主题 |
|------|------|----------|
| MIT | 8.511/8.512 Theory of Solids | Landau, IQHE, FQHE, TKNN, CF |
| Stanford | PHYSICS 370 CM | Chern数, Berry曲率, 拓扑序 |
| Berkeley | PHYS 242 Solid State | QHE平台, 边界态, 任意子 |
| Caltech | Ph 205/230 CM+QFT | FQHE, 非阿贝尔统计, TQC |
| Princeton | PHY 525 CM | 边界-体对应, K-矩阵分类 |
| Cambridge | Part III QFT in CM | Chern-Simons, Laughlin, 手征Luttinger |
| Oxford | CMT Topological Phases | Berry相, Chern绝缘体, QHE |
| ETH | 402-0844 Quantum Hall | IQHE+FQHE全面覆盖 |
| 东京大学 | 物性理论 | Hofstadter蝴蝶, 量子输运 |

## API Reference

### Landau Levels & IQHE (quantum_hall_models.h)
| 函数 | 描述 |
|------|------|
| `landau_level_init()` | Initialize Landau level struct |
| `landau_level_energy()` | E_n = ℏω_c(n+1/2) |
| `landau_level_degeneracy()` | N_Φ = eB/(2πℏ) per unit area |
| `landau_magnetic_length()` | ℓ_B = √(ℏ/eB) |
| `filling_factor_compute()` | ν = n_e·h/(eB) |
| `iqhe_hall_conductance()` | σ_xy = ν·e²/h for integer ν |
| `iqhe_resistivity()` | Resistivity tensor at IQHE plateau |
| `laughlin_flux_threading()` | Laughlin's gauge argument simulation |

### FQHE (quantum_hall_models.h)
| 函数 | 描述 |
|------|------|
| `fqhe_state_init()` | Initialize FQHE state at ν=p/q |
| `fqhe_gap_energy()` | Coulomb energy gap ~ e²/(εℓ_B) |
| `fqhe_quasiparticle_charge()` | Quasiparticle charge e* = νe |
| `composite_fermion_filling()` | Jain sequence ν = p/(2mp+1) |
| `composite_fermion_effective_field()` | CF effective B-field |

### Topological Invariants (quantum_hall_topology.h)
| 函数 | 描述 |
|------|------|
| `berry_curvature_haldane()` | Berry curvature in Haldane model |
| `chern_number_compute_fhs()` | Chern number via FHS method |
| `tknn_hall_conductance()` | σ_xy = C·e²/h |
| `kubo_hall_conductance()` | Kubo formula evaluation |
| `hofstadter_spectrum_generate()` | Hofstadter butterfly spectrum |
| `streda_formula()` | σ_xy = e·(∂n/∂B) |

### Wavefunctions (quantum_hall_wavefunctions.h)
| 函数 | 描述 |
|------|------|
| `laughlin_wavefunction_value()` | Laughlin Ψ for N electrons |
| `moore_read_wavefunction_value()` | Moore-Read Pfaffian Ψ |
| `jain_cf_wavefunction()` | Jain composite fermion Ψ |
| `halperin_mmn_wavefunction()` | Halperin bilayer Ψ |
| `pfaffian_compute()` | Pfaffian of antisymmetric matrix |
| `associated_laguerre()` | Associated Laguerre polynomials |
| `hermite_polynomial()` | Hermite polynomials |

### Edge States (quantum_hall_edges.h)
| 函数 | 描述 |
|------|------|
| `edge_conductance_landauer()` | G = N·e²/h |
| `edge_resistance_buttiker()` | Multi-terminal Buttiker |
| `luttinger_parameter_fqhe()` | g = ν for FQHE edge |
| `edge_tunneling_dos()` | Tunneling exponent α = 1/ν-1 |
| `hierarchical_edge_spectrum()` | K-matrix edge modes |

### Anyons (quantum_hall_anyons.h)
| 函数 | 描述 |
|------|------|
| `anyon_statistical_phase()` | θ = πν |
| `anyon_braid_phase_abelian()` | γ = 2πν·winding |
| `ising_fusion_rules()` | Ising anyon fusion: σ×σ = I+ψ |
| `ising_braiding_matrix_R()` | Ising R-matrix |
| `ising_F_matrix()` | Ising F-matrix |
| `fibonacci_fusion_rules()` | Fibonacci fusion: τ×τ = 1+τ |
| `topological_entanglement_entropy()` | γ = log(D) |
| `anyon_interferometer_signal()` | FP interferometer for anyons |

## 目录结构

```
mini-quantum-hall/
├── README.md              # 本文件
├── Makefile                # make test 一键通过
├── include/
│   ├── quantum_hall_types.h        # L1-L3 核心数据类型 (156行)
│   ├── quantum_hall_models.h       # L1-L4 IQHE/FQHE API (324行)
│   ├── quantum_hall_topology.h     # L3-L4 拓扑不变量 (310行)
│   ├── quantum_hall_wavefunctions.h # L3-L6 波函数 (358行)
│   ├── quantum_hall_edges.h        # L2-L4 边界态 (341行)
│   └── quantum_hall_anyons.h       # L2-L8 任意子 (335行)
├── src/
│   ├── landau_levels.c             # Landau能级 + IQHE (349行)
│   ├── fractional_qhe.c            # FQHE + CF理论 (405行)
│   ├── topological_invariants.c    # Chern数, Berry, Kubo (586行)
│   ├── wavefunctions.c             # Laughlin/MR/Jain Ψ (710行)
│   ├── edge_states.c               # 边界态输运 (576行)
│   ├── anyons.c                    # 任意子统计 (628行)
│   └── quantum_hall.lean           # Lean 4 形式化 (290行)
├── tests/
│   └── test_quantum_hall.c         # assert测试 (306行)
├── examples/
│   ├── example_landau.c            # Landau能级示例 (81行)
│   ├── example_fqhe.c              # FQHE示例 (89行)
│   └── example_anyon.c             # 任意子示例 (119行)
├── demos/
│   └── hofstadter_demo.c           # Hofstadter蝴蝶演示
├── benches/
│   └── bench_quantum_hall.c        # 性能基准
└── docs/
    ├── knowledge-graph.md          # 九层知识覆盖表
    ├── coverage-report.md          # 每层评估
    ├── gap-report.md               # 缺失项列表
    ├── course-alignment.md         # 九校课程映射
    └── course-tree.md              # 前置依赖树
```

## 参考教材

| 教材 | 作者 | 章节 |
|------|------|------|
| The Quantum Hall Effect | Prange & Girvin (1990) | Ch.1-10 |
| Composite Fermions | Jain (2007) | Ch.1-6 |
| QFT of Many-Body Systems | Wen (2004) | Ch.7-9 |
| Field Theories of CMP | Fradkin (2013) | Ch.12-14 |
| Non-Abelian Anyons... | Nayak et al. (RMP 2008) | Full review |
| Introduction to Solid State Physics | Kittel (2004) | Ch.9 |

