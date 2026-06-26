# Mini Condensed Matter Physics（迷你凝聚态物理）

**从零开始、零依赖的 C 语言实现**，涵盖大学级凝聚态物理与材料科学理论。每个模块对应 MIT、Stanford、Princeton 等顶尖大学的研究生课程，将教科书中的公式转化为可运行、自包含的 C 代码。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-2d-materials](mini-2d-materials/) | Berry 曲率、Dirac 费米子、石墨烯晶格、摩尔超晶格、谷电子学、紧束缚模型、DOS/输运 | MIT 6.730, MIT 6.732, Stanford PHYSICS 270 |
| [mini-quantum-computing-hardware](mini-quantum-computing-hardware/) | Josephson 结（RCSJ 模型）、超导量子比特色散读出、表面码、量子纠错 | MIT 6.443, Yale PHYS 479, 苏黎世联邦理工量子工程 |
| [mini-quantum-hall](mini-quantum-hall/) | Landau 能级量子化、整数量子霍尔效应平台、分数量子霍尔效应（Laughlin 态）、复合费米子、TKNN 不变量 | MIT 8.511, Princeton PHY 525, 剑桥 Part III QFT |
| [mini-quantum-many-body](mini-quantum-many-body/) | 二次量子化、格林函数、精确对角化（Lanczos）、线性响应（Lindhard/RPA）、自能方法（Dyson/GW/Hartree-Fock） | MIT 8.514, Stanford PHYSICS 370, Berkeley PHYS 242 |
| [mini-soft-matter](mini-soft-matter/) | 液晶（有序参数、弹性理论）、高分子（单链统计）、胶体（DLVO、Brownian）、膜（Helfrich）、凝胶（逾渗） | MIT 8.231, Stanford PHYSICS 372, 哈佛 Applied Physics 225 |
| [mini-spintronics](mini-spintronics/) | LLG 磁化动力学、交换/DMI/RKKY 相互作用、微磁学模拟、斯格明子、GMR/TMR、自旋霍尔效应、自旋转移矩 | MIT 6.731, Stanford PHYSICS 373, 剑桥 Part III 磁性 |
| [mini-strong-correlation](mini-strong-correlation/) | Hubbard 模型、DMFT（动力学平均场论）、Heisenberg 超交换作用、Mott 相变、强耦合展开（t-J 模型） | MIT 8.511, MIT 8.514, 牛津 CMT, Berkeley PHYS 242 |
| [mini-topological-phase](mini-topological-phase/) | Chern 数、Z2 不变量、Berry 相位/曲率、边缘态（体-边对应）、Majorana 零模、Altland-Zirnbauer 分类 | MIT 8.511, Princeton PHY 525, Stanford PHYSICS 370 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `include/`、`src/`、`tests/`，含独立 Makefile
- **理论到代码的映射** — 每个头文件标注物理教科书引用与课程对齐说明
- **研究生级严谨性** — 实现遵循原始文献（Prange & Girvin, Jain, Hubbard, Bernevig & Hughes 等），代码中标注定理与证明

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-2d-materials
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-condensed-matter/
├── mini-2d-materials/              # 二维材料与 Dirac 费米子物理
├── mini-quantum-computing-hardware/ # 超导量子比特与表面码
├── mini-quantum-hall/              # 整数与分数量子霍尔效应
├── mini-quantum-many-body/         # 量子多体理论与格林函数
├── mini-soft-matter/               # 液晶、高分子、胶体、膜物理
├── mini-spintronics/               # 微磁学、斯格明子、自旋输运
├── mini-strong-correlation/        # Hubbard 模型、DMFT、Mott 相变
└── mini-topological-phase/         # Chern 数、Z2 不变量、Majorana 费米子

```

## 许可证

MIT
