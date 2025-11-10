"""
可视化工具模块
Visualization Tools Module

提供石墨烯电子结构的各种可视化功能
Provides various visualization functions for graphene electronic structure
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams
from mpl_toolkits.mplot3d import Axes3D

# 设置中文字体支持
rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial Unicode MS', 'SimHei']
rcParams['axes.unicode_minus'] = False


def plot_3d_band_structure(kx_range, ky_range, t=2.7, a=1.42,
                           filename='band_structure_3d.png'):
    """
    绘制3D能带结构
    Plot 3D band structure

    Parameters:
    -----------
    kx_range : tuple
        kx范围
        kx range
    ky_range : tuple
        ky范围
        ky range
    t : float
        跃迁积分 (eV)
        Hopping parameter (eV)
    a : float
        碳-碳键长 (Å)
        C-C bond length (Å)
    filename : str
        输出文件名
        Output filename
    """
    # 创建k点网格
    n_points = 100
    kx = np.linspace(kx_range[0], kx_range[1], n_points)
    ky = np.linspace(ky_range[0], ky_range[1], n_points)
    KX, KY = np.meshgrid(kx, ky)

    # 计算能带
    f = (np.exp(1j * KX * a) +
         np.exp(1j * KY * a * np.sqrt(3)) +
         np.exp(-1j * (KX + KY * np.sqrt(3)) * a))

    E_plus = t * np.abs(f)
    E_minus = -t * np.abs(f)

    # 创建3D图
    fig = plt.figure(figsize=(16, 6))

    # 导带
    ax1 = fig.add_subplot(121, projection='3d')
    surf1 = ax1.plot_surface(KX, KY, E_plus, cmap='viridis', alpha=0.8)
    ax1.set_xlabel('kx (1/Å)', fontweight='bold')
    ax1.set_ylabel('ky (1/Å)', fontweight='bold')
    ax1.set_zlabel('Energy (eV)', fontweight='bold')
    ax1.set_title('π* Band (Conduction)', fontsize=12, fontweight='bold')
    fig.colorbar(surf1, ax=ax1, shrink=0.5, aspect=5)

    # 价带
    ax2 = fig.add_subplot(122, projection='3d')
    surf2 = ax2.plot_surface(KX, KY, E_minus, cmap='plasma', alpha=0.8)
    ax2.set_xlabel('kx (1/Å)', fontweight='bold')
    ax2.set_ylabel('ky (1/Å)', fontweight='bold')
    ax2.set_zlabel('Energy (eV)', fontweight='bold')
    ax2.set_title('π Band (Valence)', fontsize=12, fontweight='bold')
    fig.colorbar(surf2, ax=ax2, shrink=0.5, aspect=5)

    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"3D能带结构已保存到 / 3D band structure saved to: {filename}")

    return fig


def plot_fermi_surface(t=2.7, a=1.42, energy_level=0.0,
                       filename='fermi_surface.png'):
    """
    绘制费米面
    Plot Fermi surface

    Parameters:
    -----------
    t : float
        跃迁积分 (eV)
        Hopping parameter (eV)
    a : float
        碳-碳键长 (Å)
        C-C bond length (Å)
    energy_level : float
        能量等值面 (eV)
        Energy isosurface (eV)
    filename : str
        输出文件名
        Output filename
    """
    n_points = 200
    kmax = 2 * np.pi / (a * np.sqrt(3))
    kx = np.linspace(-kmax, kmax, n_points)
    ky = np.linspace(-kmax, kmax, n_points)
    KX, KY = np.meshgrid(kx, ky)

    # 计算能带
    f = (np.exp(1j * KX * a) +
         np.exp(1j * KY * a * np.sqrt(3)) +
         np.exp(-1j * (KX + KY * np.sqrt(3)) * a))

    E = t * np.abs(f)

    fig, ax = plt.subplots(figsize=(10, 8))

    # 绘制等高线
    levels = np.linspace(0, 8, 20)
    contour = ax.contourf(KX, KY, E, levels=levels, cmap='viridis')
    contour_lines = ax.contour(KX, KY, E, levels=levels, colors='white',
                                alpha=0.3, linewidths=0.5)

    # 标记狄拉克点
    # 计算K点位置
    K_points = [
        (4*np.pi/(3*np.sqrt(3)*a), 0),
        (2*np.pi/(3*np.sqrt(3)*a), 2*np.pi/(3*a)),
        (-2*np.pi/(3*np.sqrt(3)*a), 2*np.pi/(3*a)),
        (-4*np.pi/(3*np.sqrt(3)*a), 0),
        (-2*np.pi/(3*np.sqrt(3)*a), -2*np.pi/(3*a)),
        (2*np.pi/(3*np.sqrt(3)*a), -2*np.pi/(3*a)),
    ]

    for i, (kx_K, ky_K) in enumerate(K_points):
        if abs(kx_K) <= kmax and abs(ky_K) <= kmax:
            ax.scatter(kx_K, ky_K, s=200, c='red', marker='*',
                      edgecolors='white', linewidths=2, zorder=5,
                      label='Dirac points' if i == 0 else '')

    ax.set_xlabel('kx (1/Å)', fontsize=12, fontweight='bold')
    ax.set_ylabel('ky (1/Å)', fontsize=12, fontweight='bold')
    ax.set_title('Graphene Fermi Surface (Energy Contours)', fontsize=14, fontweight='bold')
    ax.set_aspect('equal')
    ax.legend(loc='upper right', fontsize=10)

    cbar = plt.colorbar(contour, ax=ax)
    cbar.set_label('Energy (eV)', fontsize=12, fontweight='bold')

    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"费米面已保存到 / Fermi surface saved to: {filename}")

    return fig


def plot_dirac_cone(t=2.7, a=1.42, filename='dirac_cone.png'):
    """
    绘制狄拉克锥
    Plot Dirac cone

    Parameters:
    -----------
    t : float
        跃迁积分 (eV)
        Hopping parameter (eV)
    a : float
        碳-碳键长 (Å)
        C-C bond length (Å)
    filename : str
        输出文件名
        Output filename
    """
    # 在K点附近创建k空间网格
    # Create k-space mesh near K point
    K_x = 4 * np.pi / (3 * np.sqrt(3) * a)
    K_y = 0.0

    # 相对于K点的小范围
    delta_k = 0.5
    n_points = 100

    kx = np.linspace(K_x - delta_k, K_x + delta_k, n_points)
    ky = np.linspace(K_y - delta_k, K_y + delta_k, n_points)
    KX, KY = np.meshgrid(kx, ky)

    # 计算能带
    f = (np.exp(1j * KX * a) +
         np.exp(1j * KY * a * np.sqrt(3)) +
         np.exp(-1j * (KX + KY * np.sqrt(3)) * a))

    E_plus = t * np.abs(f)
    E_minus = -t * np.abs(f)

    # 创建图形
    fig = plt.figure(figsize=(14, 6))

    # 3D狄拉克锥
    ax1 = fig.add_subplot(121, projection='3d')
    ax1.plot_surface(KX, KY, E_plus, cmap='Reds', alpha=0.8)
    ax1.plot_surface(KX, KY, E_minus, cmap='Blues', alpha=0.8)
    ax1.scatter([K_x], [K_y], [0], s=100, c='black', marker='o', label='Dirac point')
    ax1.set_xlabel('kx (1/Å)', fontweight='bold')
    ax1.set_ylabel('ky (1/Å)', fontweight='bold')
    ax1.set_zlabel('Energy (eV)', fontweight='bold')
    ax1.set_title('Dirac Cone (3D)', fontsize=12, fontweight='bold')
    ax1.legend()

    # 2D截面（沿kx方向）
    ax2 = fig.add_subplot(122)
    mid_idx = n_points // 2
    kx_line = kx - K_x  # 相对坐标
    ax2.plot(kx_line, E_plus[mid_idx, :], 'r-', linewidth=2, label='π* band')
    ax2.plot(kx_line, E_minus[mid_idx, :], 'b-', linewidth=2, label='π band')
    ax2.axhline(y=0, color='gray', linestyle='--', alpha=0.5)
    ax2.axvline(x=0, color='gray', linestyle='--', alpha=0.5)
    ax2.scatter([0], [0], s=100, c='black', marker='o', zorder=5, label='Dirac point')

    # 添加线性拟合以展示线性色散
    fit_range = 20
    fit_indices = range(mid_idx - fit_range, mid_idx + fit_range)
    kx_fit = kx_line[fit_indices]
    E_fit = E_plus[mid_idx, fit_indices]
    if len(kx_fit) > 1 and not np.all(kx_fit == kx_fit[0]):
        coeffs = np.polyfit(kx_fit[kx_fit != 0], E_fit[kx_fit != 0] - E_fit[mid_idx], 1)
        linear_fit = coeffs[0] * kx_line + E_fit[mid_idx]
        ax2.plot(kx_line, linear_fit, 'g--', linewidth=1, alpha=0.7,
                label=f'Linear fit (slope={coeffs[0]:.2f} eV·Å)')

    ax2.set_xlabel('k - K (1/Å)', fontsize=12, fontweight='bold')
    ax2.set_ylabel('Energy (eV)', fontsize=12, fontweight='bold')
    ax2.set_title('Dirac Cone Cross-section', fontsize=12, fontweight='bold')
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"狄拉克锥已保存到 / Dirac cone saved to: {filename}")

    return fig


def create_comprehensive_report(band_kpath, band_energies, band_labels,
                                dos_energies, dos_values,
                                filename='comprehensive_report.png'):
    """
    创建综合分析报告
    Create comprehensive analysis report

    Parameters:
    -----------
    band_kpath : ndarray
        能带k点路径
        Band k-point path
    band_energies : ndarray
        能带能量
        Band energies
    band_labels : list
        高对称点标签
        High symmetry point labels
    dos_energies : ndarray
        DOS能量数组
        DOS energy array
    dos_values : ndarray or dict
        DOS值
        DOS values
    filename : str
        输出文件名
        Output filename
    """
    fig = plt.figure(figsize=(16, 10))
    gs = fig.add_gridspec(2, 2, hspace=0.3, wspace=0.3)

    # 1. 能带结构
    ax1 = fig.add_subplot(gs[0, :])
    distances = np.zeros(len(band_kpath))
    for i in range(1, len(band_kpath)):
        distances[i] = distances[i-1] + np.linalg.norm(band_kpath[i] - band_kpath[i-1])

    for i in range(band_energies.shape[0]):
        label = 'π* band' if i == 0 else 'π band'
        ax1.plot(distances, band_energies[i], linewidth=2, label=label)

    for label, idx in band_labels:
        ax1.axvline(x=distances[idx], color='gray', linestyle='--', alpha=0.5)
        ax1.text(distances[idx], ax1.get_ylim()[0], label,
                ha='center', va='top', fontsize=10, fontweight='bold')

    ax1.axhline(y=0, color='red', linestyle='--', linewidth=1, alpha=0.7)
    ax1.set_ylabel('Energy (eV)', fontsize=11, fontweight='bold')
    ax1.set_title('Band Structure', fontsize=12, fontweight='bold')
    ax1.legend()
    ax1.grid(True, alpha=0.3)

    # 2. 态密度
    ax2 = fig.add_subplot(gs[1, 0])
    if isinstance(dos_values, dict):
        ax2.fill_between(dos_energies, 0, dos_values['valence'],
                        alpha=0.5, label='Valence', color='blue')
        ax2.fill_between(dos_energies, 0, dos_values['conduction'],
                        alpha=0.5, label='Conduction', color='red')
    else:
        ax2.fill_between(dos_energies, 0, dos_values, alpha=0.5, color='steelblue')

    ax2.axvline(x=0, color='red', linestyle='--', linewidth=2, alpha=0.7)
    ax2.set_xlabel('Energy (eV)', fontsize=11, fontweight='bold')
    ax2.set_ylabel('DOS (states/eV)', fontsize=11, fontweight='bold')
    ax2.set_title('Density of States', fontsize=12, fontweight='bold')
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    # 3. 导电性质说明
    ax3 = fig.add_subplot(gs[1, 1])
    ax3.axis('off')

    info_text = """
    Graphene Electronic Structure Properties
    石墨烯电子结构性质

    ✓ Zero bandgap semiconductor (半导体零带隙)
    ✓ Linear dispersion near Dirac points
      (狄拉克点附近线性色散)
    ✓ High electron mobility (高电子迁移率)
    ✓ Ambipolar electric field effect
      (双极电场效应)
    ✓ Quantum Hall effect at room temperature
      (室温量子霍尔效应)

    Key Features (关键特征):
    • Dirac fermions with zero effective mass
      (零有效质量的狄拉克费米子)
    • Fermi velocity ≈ c/300
      (费米速度约为光速的1/300)
    • High thermal conductivity
      (高热导率)
    • Excellent mechanical strength
      (优异的机械强度)
    """

    ax3.text(0.1, 0.9, info_text, transform=ax3.transAxes,
            fontsize=10, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5),
            family='monospace')

    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"综合报告已保存到 / Comprehensive report saved to: {filename}")

    return fig


if __name__ == "__main__":
    print("生成石墨烯电子结构可视化...")
    print("Generating graphene electronic structure visualizations...")

    # 参数
    t = 2.7  # eV
    a = 1.42  # Å
    kmax = 2 * np.pi / (a * np.sqrt(3))

    # 3D能带结构
    print("\n生成3D能带结构...")
    try:
        plot_3d_band_structure((-kmax, kmax), (-kmax, kmax), t, a)
    except Exception as e:
        print(f"3D能带绘制错误: {e}")

    # 费米面
    print("\n生成费米面...")
    try:
        plot_fermi_surface(t, a)
    except Exception as e:
        print(f"费米面绘制错误: {e}")

    # 狄拉克锥
    print("\n生成狄拉克锥...")
    try:
        plot_dirac_cone(t, a)
    except Exception as e:
        print(f"狄拉克锥绘制错误: {e}")

    print("\n可视化完成！")
    print("Visualization completed!")
