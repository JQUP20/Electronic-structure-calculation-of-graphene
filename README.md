# 石墨烯电子结构计算 / Graphene Electronic Structure Calculation

使用密度泛函理论(DFT)分析石墨烯的电子结构及其导电性质

Using Density Functional Theory (DFT) to analyze the electronic structure and conductive properties of graphene

## 项目简介 / Project Overview

本项目提供了完整的石墨烯电子结构计算工具集，包括：
- 石墨烯晶体结构构建
- DFT计算（支持多种计算器）
- 能带结构分析
- 态密度(DOS)计算
- 导电性质分析
- 丰富的可视化工具

This project provides a complete toolkit for graphene electronic structure calculations, including:
- Graphene crystal structure builder
- DFT calculations (supporting multiple calculators)
- Band structure analysis
- Density of States (DOS) calculations
- Conductivity property analysis
- Rich visualization tools

## 主要特性 / Key Features

### 1. 石墨烯独特的电子结构 / Unique Electronic Structure of Graphene
- **零带隙半导体** / Zero-bandgap semiconductor
- **狄拉克锥** / Dirac cones at K and K' points
- **线性色散关系** / Linear dispersion near Fermi level
- **高电子迁移率** / High electron mobility
- **双极电场效应** / Ambipolar electric field effect

### 2. 计算方法 / Calculation Methods
- 紧束缚模型 (Tight-Binding Model)
- GPAW (实空间/LCAO模式)
- Siesta DFT计算器支持
- 自定义简化计算器（用于测试）

### 3. 分析功能 / Analysis Features
- 能带结构计算（Band structure calculation）
- 态密度分析（DOS analysis）
- 分波态密度（Projected DOS）
- 费米速度计算（Fermi velocity）
- 导电性质分析（Conductivity properties）

### 4. 可视化 / Visualization
- 2D/3D能带结构图
- 态密度图
- 费米面图
- 狄拉克锥可视化
- 综合分析报告

## 安装 / Installation

### 依赖要求 / Requirements

```bash
# 克隆仓库 / Clone repository
git clone <repository-url>
cd Electronic-structure-calculation-of-graphene

# 创建虚拟环境 (推荐) / Create virtual environment (recommended)
python -m venv venv
source venv/bin/activate  # Linux/Mac
# 或 / or
venv\Scripts\activate  # Windows

# 安装依赖 / Install dependencies
pip install -r requirements.txt
```

### 核心依赖包 / Core Dependencies

- `ase>=3.22.1` - Atomic Simulation Environment
- `numpy>=1.24.0` - 数值计算
- `matplotlib>=3.7.0` - 可视化
- `scipy>=1.10.0` - 科学计算
- `gpaw>=23.9.0` - DFT计算器（可选）/ DFT calculator (optional)

## 快速开始 / Quick Start

### 1. 基本使用示例 / Basic Usage Example

```python
import sys
sys.path.append('src')

from graphene_structure import build_graphene_cell
from band_structure import GrapheneBandStructure, plot_band_structure
from dos_analysis import GrapheneDOS, plot_dos

# 构建石墨烯结构
graphene = build_graphene_cell(size=(4, 4), vacuum=10.0)

# 计算能带结构
bs_calc = GrapheneBandStructure(t=2.7, a=1.42)
kpath, labels = bs_calc.generate_kpath(n_points=100)
energies = bs_calc.calculate_band_energies(kpath)
plot_band_structure(kpath, energies, labels)

# 计算态密度
dos_calc = GrapheneDOS(t=2.7, a=1.42)
energies_dos, dos = dos_calc.calculate_dos(n_k=50)
plot_dos(energies_dos, dos)
```

### 2. 运行示例脚本 / Run Example Scripts

```bash
# 完整的电子结构分析
python examples/complete_analysis.py

# 能带结构计算
python src/band_structure.py

# 态密度计算
python src/dos_analysis.py

# 可视化示例
python src/visualization.py
```

## 项目结构 / Project Structure

```
Electronic-structure-calculation-of-graphene/
├── src/                          # 源代码目录
│   ├── __init__.py
│   ├── graphene_structure.py     # 石墨烯结构构建
│   ├── dft_calculator.py         # DFT计算器
│   ├── band_structure.py         # 能带结构分析
│   ├── dos_analysis.py           # 态密度计算
│   └── visualization.py          # 可视化工具
├── examples/                     # 示例脚本
│   ├── complete_analysis.py      # 完整分析示例
│   ├── basic_calculation.py      # 基础计算示例
│   └── advanced_visualization.py # 高级可视化
├── requirements.txt              # 依赖包列表
├── .gitignore
└── README.md                     # 本文件
```

## 详细使用说明 / Detailed Usage

### 构建石墨烯结构 / Building Graphene Structure

```python
from graphene_structure import build_graphene_cell, build_graphene_nanoribbon

# 构建周期性石墨烯单层
graphene = build_graphene_cell(size=(5, 5), vacuum=10.0)

# 构建石墨烯纳米带
nanoribbon = build_graphene_nanoribbon(
    width=10,
    length=20,
    edge='zigzag',
    vacuum=10.0
)
```

### 能带结构计算 / Band Structure Calculation

```python
from band_structure import GrapheneBandStructure

bs_calc = GrapheneBandStructure(t=2.7, a=1.42)

# 生成k点路径 (Γ -> K -> M -> Γ)
kpath, labels = bs_calc.generate_kpath(n_points=100)

# 计算能带能量
energies = bs_calc.calculate_band_energies(kpath)

# 计算费米速度
v_F = bs_calc.find_dirac_point_velocity()
print(f"Fermi velocity: {v_F:.2e} m/s")
```

### 态密度计算 / DOS Calculation

```python
from dos_analysis import GrapheneDOS, analyze_conductivity

dos_calc = GrapheneDOS(t=2.7, a=1.42)

# 计算总态密度
energies, dos = dos_calc.calculate_dos(
    energy_range=(-10, 10),
    n_energy=500,
    n_k=50,
    sigma=0.1
)

# 计算分波态密度
energies, pdos = dos_calc.calculate_pdos(n_k=50)

# 分析导电性质
conductivity = analyze_conductivity(energies, dos, temperature=300)
```

### 可视化 / Visualization

```python
from visualization import (
    plot_3d_band_structure,
    plot_fermi_surface,
    plot_dirac_cone,
    create_comprehensive_report
)

# 3D能带结构
plot_3d_band_structure((-5, 5), (-5, 5))

# 费米面
plot_fermi_surface()

# 狄拉克锥
plot_dirac_cone()

# 综合报告
create_comprehensive_report(
    band_kpath, band_energies, band_labels,
    dos_energies, dos_values
)
```

## 物理背景 / Physical Background

### 石墨烯的电子结构特性 / Electronic Structure Properties

1. **狄拉克点 (Dirac Points)**
   - 位于布里渊区的K和K'点
   - 价带和导带在此相遇
   - 能量-动量关系呈线性

2. **费米速度 (Fermi Velocity)**
   - v_F ≈ 10^6 m/s (约为光速的1/300)
   - 电子表现为无质量的狄拉克费米子

3. **导电特性 (Conductive Properties)**
   - 零带隙半导体
   - 室温下电子迁移率 > 15,000 cm²/(V·s)
   - 可通过电场调控载流子类型和浓度

4. **紧束缚哈密顿量 (Tight-Binding Hamiltonian)**
   ```
   E(k) = ±t|f(k)|
   f(k) = e^(ik_x·a) + e^(ik_y·a√3) + e^(-i(k_x+k_y√3)·a)
   ```
   其中 t ≈ 2.7 eV 是最近邻跃迁积分

## 结果示例 / Example Results

### 能带结构 / Band Structure
- 显示π和π*能带
- K点处的线性色散
- 零带隙特征

### 态密度 / Density of States
- 狄拉克点处DOS为零
- 远离狄拉克点DOS增加
- 价带和导带对称分布

### 费米速度 / Fermi Velocity
- 理论值: v_F ≈ 1.0 × 10^6 m/s
- 对应能量线性色散的斜率

## 参考文献 / References

1. Castro Neto, A. H., et al. "The electronic properties of graphene." Reviews of Modern Physics 81.1 (2009): 109.

2. Wallace, P. R. "The band theory of graphite." Physical Review 71.9 (1947): 622.

3. Reich, S., et al. "Tight-binding description of graphene." Physical Review B 66.3 (2002): 035412.

4. Saito, R., Dresselhaus, G., & Dresselhaus, M. S. "Physical properties of carbon nanotubes." Imperial College Press (1998).

## 常见问题 / FAQ

### Q1: GPAW安装失败怎么办？
A: GPAW是可选的。如果安装失败，程序会自动回退到紧束缚模型，仍然可以获得准确的定性结果。

### Q2: 如何提高计算精度？
A: 增加k点采样数量(`n_k`)和能量点数量(`n_energy`)。注意这会增加计算时间。

### Q3: 可以计算其他2D材料吗？
A: 代码框架可以扩展到其他2D材料，但需要修改哈密顿量参数。

## 贡献 / Contributing

欢迎提交问题报告和改进建议！

Welcome to submit issue reports and improvement suggestions!

## 许可证 / License

MIT License

## 联系方式 / Contact

如有问题或建议，请提交Issue。

For questions or suggestions, please submit an Issue.

---

**注意 / Note**: 本项目主要用于教育和研究目的。紧束缚模型提供了良好的定性描述，但对于高精度的定量计算，建议使用完整的DFT方法（如GPAW或VASP）。

This project is mainly for educational and research purposes. The tight-binding model provides good qualitative description, but for high-precision quantitative calculations, full DFT methods (such as GPAW or VASP) are recommended.
