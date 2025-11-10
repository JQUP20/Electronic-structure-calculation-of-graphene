"""
完整的石墨烯电子结构分析示例
Complete Graphene Electronic Structure Analysis Example

本脚本展示了如何进行完整的石墨烯电子结构分析，包括：
1. 构建石墨烯结构
2. 计算能带结构
3. 计算态密度
4. 分析导电性质
5. 生成可视化报告

This script demonstrates how to perform complete graphene electronic structure analysis, including:
1. Building graphene structure
2. Calculating band structure
3. Calculating density of states
4. Analyzing conductivity properties
5. Generating visualization reports
"""

import sys
import os
sys.path.append(os.path.join(os.path.dirname(__file__), '..', 'src'))

import numpy as np
from graphene_structure import build_graphene_cell, get_structure_info
from band_structure import GrapheneBandStructure, plot_band_structure
from dos_analysis import GrapheneDOS, plot_dos, analyze_conductivity
from visualization import (plot_3d_band_structure, plot_fermi_surface,
                          plot_dirac_cone, create_comprehensive_report)


def main():
    """主函数 / Main function"""

    print("=" * 70)
    print("石墨烯电子结构完整分析")
    print("Complete Graphene Electronic Structure Analysis")
    print("=" * 70)

    # ========== 1. 构建石墨烯结构 ==========
    print("\n[1/5] 构建石墨烯结构...")
    print("[1/5] Building graphene structure...")

    graphene = build_graphene_cell(size=(4, 4), vacuum=10.0)
    info = get_structure_info(graphene)

    print(f"✓ 原子数量 / Number of atoms: {info['n_atoms']}")
    print(f"✓ 化学式 / Chemical formula: {graphene.get_chemical_formula()}")
    print(f"✓ 晶胞体积 / Cell volume: {info['volume']:.2f} Å³")

    # ========== 2. 计算能带结构 ==========
    print("\n[2/5] 计算能带结构...")
    print("[2/5] Calculating band structure...")

    # 紧束缚模型参数
    t = 2.7  # 跃迁积分 (eV)
    a = 1.42  # 碳-碳键长 (Å)

    bs_calc = GrapheneBandStructure(t=t, a=a)

    # 生成k点路径
    kpath, labels = bs_calc.generate_kpath(n_points=100)
    print(f"✓ 生成了 {len(kpath)} 个k点")

    # 计算能带
    band_energies = bs_calc.calculate_band_energies(kpath)
    print(f"✓ 计算了 {band_energies.shape[0]} 条能带")

    # 计算费米速度
    v_F = bs_calc.find_dirac_point_velocity()
    print(f"✓ 费米速度 / Fermi velocity: {v_F:.3e} m/s")
    print(f"  (v_F/c = {v_F/3e8:.4f}, 约为光速的1/300)")

    # 绘制能带结构
    plot_band_structure(kpath, band_energies, labels,
                       filename='results_band_structure.png')

    # ========== 3. 计算态密度 ==========
    print("\n[3/5] 计算态密度...")
    print("[3/5] Calculating density of states...")

    dos_calc = GrapheneDOS(t=t, a=a)

    # 计算总态密度
    energies_dos, dos = dos_calc.calculate_dos(
        energy_range=(-10, 10),
        n_energy=500,
        n_k=50,
        sigma=0.1
    )
    print(f"✓ 计算了 {len(energies_dos)} 个能量点的态密度")

    # 计算分波态密度
    energies_pdos, pdos = dos_calc.calculate_pdos(
        energy_range=(-10, 10),
        n_energy=500,
        n_k=50,
        sigma=0.1
    )
    print(f"✓ 计算了分波态密度 (π带和π*带)")

    # 绘制态密度
    plot_dos(energies_pdos, pdos, filename='results_dos.png')

    # ========== 4. 分析导电性质 ==========
    print("\n[4/5] 分析导电性质...")
    print("[4/5] Analyzing conductivity properties...")

    conductivity = analyze_conductivity(energies_dos, dos, temperature=300)

    print(f"\n导电性分析结果 / Conductivity Analysis Results:")
    print(f"  温度 / Temperature: {conductivity['temperature']} K")
    print(f"  费米能级 / Fermi energy: {conductivity['fermi_energy']:.4f} eV")
    print(f"  费米面态密度 / DOS at Fermi: {conductivity['dos_at_fermi']:.6f} states/eV")
    print(f"  电子密度 / Electron density: {conductivity['electron_density']:.4f}")
    print(f"  空穴密度 / Hole density: {conductivity['hole_density']:.4f}")
    print(f"  是否为半金属 / Is semimetal: {conductivity['is_semimetal']}")

    # ========== 5. 生成高级可视化 ==========
    print("\n[5/5] 生成高级可视化...")
    print("[5/5] Generating advanced visualizations...")

    try:
        # 3D能带结构
        kmax = 2 * np.pi / (a * np.sqrt(3))
        plot_3d_band_structure((-kmax, kmax), (-kmax, kmax), t, a,
                              filename='results_band_3d.png')
        print("✓ 3D能带结构已生成")

        # 费米面
        plot_fermi_surface(t, a, filename='results_fermi_surface.png')
        print("✓ 费米面图已生成")

        # 狄拉克锥
        plot_dirac_cone(t, a, filename='results_dirac_cone.png')
        print("✓ 狄拉克锥已生成")

        # 综合报告
        create_comprehensive_report(
            kpath, band_energies, labels,
            energies_pdos, pdos,
            filename='results_comprehensive_report.png'
        )
        print("✓ 综合分析报告已生成")

    except Exception as e:
        print(f"⚠ 可视化过程中出现错误: {e}")

    # ========== 总结 ==========
    print("\n" + "=" * 70)
    print("分析完成！/ Analysis Complete!")
    print("=" * 70)

    print("\n生成的文件 / Generated Files:")
    print("  • results_band_structure.png      - 能带结构图")
    print("  • results_dos.png                 - 态密度图")
    print("  • results_band_3d.png             - 3D能带结构")
    print("  • results_fermi_surface.png       - 费米面图")
    print("  • results_dirac_cone.png          - 狄拉克锥")
    print("  • results_comprehensive_report.png - 综合分析报告")

    print("\n主要发现 / Key Findings:")
    print(f"  1. 费米速度: {v_F:.3e} m/s (约为光速的1/300)")
    print(f"  2. 狄拉克点处态密度: {conductivity['dos_at_fermi']:.6f} states/eV (接近零)")
    print(f"  3. 零带隙半导体特性: 价带和导带在K点相遇")
    print(f"  4. 线性色散关系: 电子表现为无质量的狄拉克费米子")
    print(f"  5. 高电子迁移率: 适用于高速电子器件")

    print("\n" + "=" * 70)


if __name__ == "__main__":
    main()
