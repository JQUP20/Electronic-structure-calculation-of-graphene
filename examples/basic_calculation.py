"""
基础石墨烯计算示例
Basic Graphene Calculation Example

快速上手示例，展示基本的石墨烯电子结构计算流程
Quick start example showing basic graphene electronic structure calculation workflow
"""

import sys
import os
sys.path.append(os.path.join(os.path.dirname(__file__), '..', 'src'))

from graphene_structure import build_graphene_cell
from band_structure import GrapheneBandStructure, plot_band_structure
from dos_analysis import GrapheneDOS, plot_dos


def main():
    print("基础石墨烯电子结构计算 / Basic Graphene Electronic Structure Calculation")
    print("=" * 70)

    # 参数设置
    t = 2.7  # 跃迁积分 (eV)
    a = 1.42  # 碳-碳键长 (Å)

    # 1. 构建石墨烯
    print("\n步骤1: 构建石墨烯结构...")
    graphene = build_graphene_cell(size=(3, 3), vacuum=10.0)
    print(f"完成！构建了 {len(graphene)} 个碳原子")

    # 2. 计算能带结构
    print("\n步骤2: 计算能带结构...")
    bs = GrapheneBandStructure(t=t, a=a)
    kpath, labels = bs.generate_kpath(n_points=80)
    energies = bs.calculate_band_energies(kpath)

    # 绘制能带
    plot_band_structure(kpath, energies, labels, filename='basic_bands.png')
    print("完成！能带结构已保存到 basic_bands.png")

    # 3. 计算态密度
    print("\n步骤3: 计算态密度...")
    dos_calc = GrapheneDOS(t=t, a=a)
    e_dos, dos = dos_calc.calculate_dos(
        energy_range=(-8, 8),
        n_energy=300,
        n_k=40,
        sigma=0.1
    )

    # 绘制DOS
    plot_dos(e_dos, dos, filename='basic_dos.png')
    print("完成！态密度已保存到 basic_dos.png")

    # 4. 输出关键信息
    print("\n" + "=" * 70)
    print("计算完成！关键结果：")
    print(f"• 费米速度: {bs.find_dirac_point_velocity():.3e} m/s")
    print(f"• 能带数量: {energies.shape[0]}")
    print(f"• 能量范围: [{energies.min():.2f}, {energies.max():.2f}] eV")

    # 找到狄拉克点处的DOS
    dirac_idx = len(e_dos) // 2
    print(f"• 狄拉克点DOS: {dos[dirac_idx]:.6f} states/eV")
    print("\n结果文件:")
    print("  - basic_bands.png (能带结构)")
    print("  - basic_dos.png (态密度)")


if __name__ == "__main__":
    main()
