# Mini Interdisciplinary Physics（迷你交叉学科物理）

一套**从零开始、零依赖的 C 语言实现**，涵盖大学级交叉学科物理。每个模块对应 MIT（及其他顶尖大学）课程，将教科书中的公式转化为可运行的 C 代码，在气候科学、复杂系统、经济物理学、地球物理学、医学物理、超材料、多物理场工程、物理学史与方法论、量子信息等领域实现理论与实践的桥接。

## 子模块

| 子模块 | 主题 | 参考课程 |
|-----------|--------|-------------|
| [mini-climate-physics](mini-climate-physics/) | 辐射强迫、能量平衡、温室效应、辐射-对流平衡、Stefan-Boltzmann 定律、Clausius-Clapeyron 方程、Beer-Lambert 定律 | MIT 12.003, MIT 12.340 |
| [mini-complex-systems](mini-complex-systems/) | 非线性动力学、混沌、网络科学、自组织临界性、元胞自动机、基于主体的建模、渗流、同步现象 | MIT 8.334, Stanford PHYSICS 370 |
| [mini-econophysics](mini-econophysics/) | 几何布朗运动、Black-Scholes 偏微分方程、Pareto 分布、随机矩阵理论、波动率聚集、GARCH、VaR、市场微观结构、系统性风险 | MIT 14.44, Stanford MS&E 245G |
| [mini-geophysics](mini-geophysics/) | PREM 地球参考模型、地震学、地磁学、重力异常、地热流、板块运动学、地幔对流 | MIT 12.002, Caltech Ge 110 |
| [mini-medical-physics](mini-medical-physics/) | 放射物理、辐射剂量学、MRI 物理、核医学、超声成像、AAPM TG 协议 | Harvard-MIT HST.584, Duke MP |
| [mini-metamaterial](mini-metamaterial/) | 负折射率、有效介质理论、超表面、Kramers-Kronig 关系、色散工程、隐身 | Stanford EE 236C, Caltech EE 152 |
| [mini-multiphysics-engineering](mini-multiphysics-engineering/) | 电-热耦合、流固耦合、热电 Seebeck-Peltier 效应、压电效应、Picard/Newton 耦合框架 | MIT 2.092, ETH 151-0360 |
| [mini-physics-history-methodology](mini-physics-history-methodology/) | Kuhn 范式、Lakatos 研究纲领、Fermi 估算、贝叶斯确认、科学方法论、物理学分期 | Stanford PHYSICS 240, Cambridge HPS |
| [mini-quantum-information](mini-quantum-information/) | Deutsch-Jozsa 算法、Grover 搜索、Shor 分解、量子傅里叶变换、相位估计、量子纠错、量子信道、量子测量 | MIT 8.371/8.372, Caltech Ph 219/CS 219 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明与参考教材
- **实用演示程序** — 气候模拟、网络可视化、期权定价、地震波传播、MRI 重建、超材料色散等

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-climate-physics
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-interdisciplinary-physics/
├── mini-climate-physics/              # 气候与行星物理
├── mini-complex-systems/              # 非线性动力学与网络
├── mini-econophysics/                 # 金融物理与风险
├── mini-geophysics/                   # 固体地球物理学
├── mini-medical-physics/              # 医学影像与剂量学
├── mini-metamaterial/                 # 超材料与超表面
├── mini-multiphysics-engineering/     # 耦合多物理场求解器
├── mini-physics-history-methodology/  # 物理学史与科学哲学
└── mini-quantum-information/          # 量子计算与量子信息

```

## 许可证

MIT
