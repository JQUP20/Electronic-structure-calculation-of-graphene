"""
高级可视化示例
Advanced Visualization Example

展示石墨烯电子结构的各种高级可视化功能
Demonstrates various advanced visualization features for graphene electronic structure
"""

import sys
import os
sys.path.append(os.path.join(os.path.dirname(__file__), '..', 'src'))

import numpy as np
from band_structure import GrapheneBandStructure
from dos_analysis import GrapheneDOS
from visualization import (
    plot_3d_band_structure,
    plot_fermi_surface,
    plot_dirac_cone,
    create_comprehensive_report
)


def main():
    print("石墨烯高级可视化 / Advanced Graphene Visualization")
    print("=" * 70)

    # 参数
    t = 2.7  # eV
    a = 1.42  # Å
    kmax = 2 * np.pi / (a * np.sqrt(3))

    # 1. 3D能带结构
    print("\n[1/4] 生成3D能带结构...")
    try:
        plot_3d_band_structure(
            kx_range=(-kmax*0.8, kmax*0.8),
            ky_range=(-kmax*0.8, kmax*0.8),
            t=t, a=a,
            filename='viz_band_3d.png'
        )
        print("✓ 完成！已保存到 viz_band_3d.png")
    except Exception as e:
        print(f"✗ 错误: {e}")

    # 2. 费米面和能量等高线
    print("\n[2/4] 生成费米面图...")
    try:
        plot_fermi_surface(
            t=t, a=a,
            energy_level=0.0,
            filename='viz_fermi_surface.png'
        )
        print("✓ 完成！已保存到 viz_fermi_surface.png")
    except Exception as e:
        print(f"✗ 错误: {e}")

    # 3. 狄拉克锥详细图
    print("\n[3/4] 生成狄拉克锥详细图...")
    try:
        plot_dirac_cone(
            t=t, a=a,
            filename='viz_dirac_cone.png'
        )
        print("✓ 完成！已保存到 viz_dirac_cone.png")
    except Exception as e:
        print(f"✗ 错误: {e}")

    # 4. 综合报告
    print("\n[4/4] 生成综合分析报告...")
    try:
        # 准备数据
        bs = GrapheneBandStructure(t=t, a=a)
        kpath, labels = bs.generate_kpath(n_points=100)
        band_energies = bs.calculate_band_energies(kpath)

        dos_calc = GrapheneDOS(t=t, a=a)
        energies_dos, pdos = dos_calc.calculate_pdos(n_k=50)

        # 创建报告
        create_comprehensive_report(
            band_kpath=kpath,
            band_energies=band_energies,
            band_labels=labels,
            dos_energies=energies_dos,
            dos_values=pdos,
            filename='viz_comprehensive_report.png'
        )
        print("✓ 完成！已保存到 viz_comprehensive_report.png")
    except Exception as e:
        print(f"✗ 错误: {e}")

    # 总结
    print("\n" + "=" * 70)
    print("可视化完成！生成的文件：")
    print("  1. viz_band_3d.png           - 3D能带结构图")
    print("  2. viz_fermi_surface.png     - 费米面和能量等高线")
    print("  3. viz_dirac_cone.png        - 狄拉克锥详细图")
    print("  4. viz_comprehensive_report.png - 综合分析报告")

    print("\n这些图展示了：")
    print("  • 石墨烯的完整3D能带结构")
    print("  • 布里渊区中的能量分布")
    print("  • K点处的狄拉克锥和线性色散")
    print("  • 态密度与能带结构的对应关系")
    print("=" * 70)


if __name__ == "__main__":
    main()
