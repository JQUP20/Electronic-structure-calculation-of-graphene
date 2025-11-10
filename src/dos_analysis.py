"""
态密度(DOS)分析模块
Density of States (DOS) Analysis Module

计算和分析石墨烯的电子态密度，展示其零带隙半导体特性
Calculate and analyze electronic density of states of graphene, showing its zero-bandgap semiconductor properties
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams
from scipy.integrate import trapz

# 设置中文字体支持
rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial Unicode MS', 'SimHei']
rcParams['axes.unicode_minus'] = False


class GrapheneDOS:
    """
    石墨烯态密度计算类
    Graphene Density of States Calculator
    """

    def __init__(self, t=2.7, a=1.42):
        """
        Parameters:
        -----------
        t : float
            跃迁积分 (eV)
            Hopping parameter (eV)
        a : float
            碳-碳键长 (Å)
            C-C bond length (Å)
        """
        self.t = t
        self.a = a
        self.lattice_constant = a * np.sqrt(3)

    def sample_brillouin_zone(self, n_k=100):
        """
        在布里渊区中采样k点
        Sample k-points in the Brillouin zone

        Parameters:
        -----------
        n_k : int
            每个方向的k点数量
            Number of k-points in each direction

        Returns:
        --------
        kpoints : ndarray
            k点数组，形状 (n_k*n_k, 2)
            k-point array, shape (n_k*n_k, 2)
        weights : ndarray
            k点权重
            k-point weights
        """
        # 在第一布里渊区均匀采样
        # Uniform sampling in first Brillouin zone
        kmax = 2 * np.pi / self.lattice_constant

        kx = np.linspace(-kmax, kmax, n_k)
        ky = np.linspace(-kmax, kmax, n_k)
        kx_grid, ky_grid = np.meshgrid(kx, ky)

        kpoints = np.column_stack([kx_grid.ravel(), ky_grid.ravel()])
        weights = np.ones(len(kpoints)) / len(kpoints)

        return kpoints, weights

    def calculate_eigenvalues(self, kpoints):
        """
        计算所有k点的本征值
        Calculate eigenvalues at all k-points

        Parameters:
        -----------
        kpoints : ndarray
            k点数组
            k-point array

        Returns:
        --------
        eigenvalues : ndarray
            本征值数组，形状 (n_kpoints, n_bands)
            Eigenvalue array, shape (n_kpoints, n_bands)
        """
        n_kpoints = len(kpoints)
        n_bands = 2
        eigenvalues = np.zeros((n_kpoints, n_bands))

        for i, k in enumerate(kpoints):
            kx, ky = k

            # 紧束缚模型
            f = (np.exp(1j * kx * self.a) +
                 np.exp(1j * ky * self.a * np.sqrt(3)) +
                 np.exp(-1j * (kx + ky * np.sqrt(3)) * self.a))

            energy = self.t * np.abs(f)
            eigenvalues[i, 0] = energy   # 导带
            eigenvalues[i, 1] = -energy  # 价带

        return eigenvalues

    def calculate_dos(self, energy_range=(-10, 10), n_energy=500, n_k=100, sigma=0.05):
        """
        计算态密度
        Calculate density of states

        Parameters:
        -----------
        energy_range : tuple
            能量范围 (eV)
            Energy range (eV)
        n_energy : int
            能量点数
            Number of energy points
        n_k : int
            k点网格大小
            k-point mesh size
        sigma : float
            高斯展宽参数 (eV)
            Gaussian broadening parameter (eV)

        Returns:
        --------
        energies : ndarray
            能量数组
            Energy array
        dos : ndarray
            态密度数组
            DOS array
        """
        # 采样k点
        kpoints, weights = self.sample_brillouin_zone(n_k)

        # 计算本征值
        eigenvalues = self.calculate_eigenvalues(kpoints)

        # 设置能量网格
        energies = np.linspace(energy_range[0], energy_range[1], n_energy)
        dos = np.zeros(n_energy)

        # 使用高斯函数展宽计算DOS
        # Calculate DOS using Gaussian broadening
        for i, E in enumerate(energies):
            for eigenval_set in eigenvalues:
                for eigenval in eigenval_set:
                    # 高斯展宽
                    dos[i] += np.exp(-(E - eigenval)**2 / (2 * sigma**2)) / (sigma * np.sqrt(2 * np.pi))

        # 归一化
        dos *= weights[0]

        return energies, dos

    def calculate_pdos(self, energy_range=(-10, 10), n_energy=500, n_k=100, sigma=0.05):
        """
        计算分波态密度 (PDOS)
        Calculate projected density of states (PDOS)

        Parameters:
        -----------
        energy_range : tuple
            能量范围 (eV)
            Energy range (eV)
        n_energy : int
            能量点数
            Number of energy points
        n_k : int
            k点网格大小
            k-point mesh size
        sigma : float
            高斯展宽参数 (eV)
            Gaussian broadening parameter (eV)

        Returns:
        --------
        energies : ndarray
            能量数组
            Energy array
        pdos : dict
            分波态密度字典
            PDOS dictionary
        """
        kpoints, weights = self.sample_brillouin_zone(n_k)
        eigenvalues = self.calculate_eigenvalues(kpoints)

        energies = np.linspace(energy_range[0], energy_range[1], n_energy)
        pdos_valence = np.zeros(n_energy)
        pdos_conduction = np.zeros(n_energy)

        for i, E in enumerate(energies):
            for eigenval_set in eigenvalues:
                # 价带贡献
                if eigenval_set[1] < 0:
                    pdos_valence[i] += np.exp(-(E - eigenval_set[1])**2 / (2 * sigma**2)) / (sigma * np.sqrt(2 * np.pi))

                # 导带贡献
                if eigenval_set[0] > 0:
                    pdos_conduction[i] += np.exp(-(E - eigenval_set[0])**2 / (2 * sigma**2)) / (sigma * np.sqrt(2 * np.pi))

        pdos_valence *= weights[0]
        pdos_conduction *= weights[0]

        pdos = {
            'valence': pdos_valence,
            'conduction': pdos_conduction,
            'total': pdos_valence + pdos_conduction
        }

        return energies, pdos

    def calculate_integrated_dos(self, energies, dos):
        """
        计算积分态密度
        Calculate integrated density of states

        Parameters:
        -----------
        energies : ndarray
            能量数组
            Energy array
        dos : ndarray
            态密度数组
            DOS array

        Returns:
        --------
        integrated_dos : ndarray
            积分态密度
            Integrated DOS
        """
        integrated_dos = np.zeros_like(dos)
        for i in range(len(energies)):
            integrated_dos[i] = trapz(dos[:i+1], energies[:i+1])

        return integrated_dos


def plot_dos(energies, dos, filename='dos.png',
             title='石墨烯态密度 / Graphene Density of States'):
    """
    绘制态密度
    Plot density of states

    Parameters:
    -----------
    energies : ndarray
        能量数组
        Energy array
    dos : ndarray or dict
        态密度数组或字典
        DOS array or dictionary
    filename : str
        输出文件名
        Output filename
    title : str
        图标题
        Plot title
    """
    fig, ax = plt.subplots(figsize=(10, 6))

    if isinstance(dos, dict):
        # 绘制分波态密度
        ax.fill_between(energies, 0, dos['valence'], alpha=0.5, label='π band (valence)', color='blue')
        ax.fill_between(energies, 0, dos['conduction'], alpha=0.5, label='π* band (conduction)', color='red')
        ax.plot(energies, dos['total'], 'k-', linewidth=2, label='Total DOS')
    else:
        # 绘制总态密度
        ax.fill_between(energies, 0, dos, alpha=0.5, color='steelblue')
        ax.plot(energies, dos, 'b-', linewidth=2, label='Total DOS')

    # 添加费米能级
    ax.axvline(x=0, color='red', linestyle='--', linewidth=2, alpha=0.7, label='Fermi level')

    # 标注狄拉克点
    ax.scatter([0], [0], s=100, c='red', marker='o', zorder=5, label='Dirac point')

    ax.set_xlabel('Energy (eV)', fontsize=12, fontweight='bold')
    ax.set_ylabel('DOS (states/eV)', fontsize=12, fontweight='bold')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.legend(loc='best')
    ax.grid(True, alpha=0.3)
    ax.set_xlim(energies[0], energies[-1])
    ax.set_ylim(bottom=0)

    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"态密度已保存到 / DOS saved to: {filename}")

    return fig


def plot_dos_and_integrated_dos(energies, dos, filename='dos_integrated.png'):
    """
    绘制态密度和积分态密度
    Plot DOS and integrated DOS

    Parameters:
    -----------
    energies : ndarray
        能量数组
        Energy array
    dos : ndarray
        态密度数组
        DOS array
    filename : str
        输出文件名
        Output filename
    """
    dos_calc = GrapheneDOS()
    integrated_dos = dos_calc.calculate_integrated_dos(energies, dos)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    # 态密度
    ax1.fill_between(energies, 0, dos, alpha=0.5, color='steelblue')
    ax1.plot(energies, dos, 'b-', linewidth=2)
    ax1.axvline(x=0, color='red', linestyle='--', linewidth=2, alpha=0.7)
    ax1.set_xlabel('Energy (eV)', fontsize=12, fontweight='bold')
    ax1.set_ylabel('DOS (states/eV)', fontsize=12, fontweight='bold')
    ax1.set_title('Density of States', fontsize=12, fontweight='bold')
    ax1.grid(True, alpha=0.3)

    # 积分态密度
    ax2.plot(energies, integrated_dos, 'g-', linewidth=2)
    ax2.axvline(x=0, color='red', linestyle='--', linewidth=2, alpha=0.7)
    ax2.axhline(y=integrated_dos[len(energies)//2], color='gray', linestyle=':', alpha=0.5)
    ax2.set_xlabel('Energy (eV)', fontsize=12, fontweight='bold')
    ax2.set_ylabel('Integrated DOS (states)', fontsize=12, fontweight='bold')
    ax2.set_title('Integrated Density of States', fontsize=12, fontweight='bold')
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"态密度图已保存到 / DOS plot saved to: {filename}")

    return fig


def analyze_conductivity(energies, dos, temperature=300):
    """
    分析导电性质
    Analyze conductivity properties

    Parameters:
    -----------
    energies : ndarray
        能量数组
        Energy array
    dos : ndarray
        态密度数组
        DOS array
    temperature : float
        温度 (K)
        Temperature (K)

    Returns:
    --------
    results : dict
        导电性质分析结果
        Conductivity analysis results
    """
    kB = 8.617333e-5  # Boltzmann constant in eV/K

    # 费米-狄拉克分布
    def fermi_dirac(E, E_F, T):
        return 1 / (1 + np.exp((E - E_F) / (kB * T)))

    # 假设费米能级在0 eV（狄拉克点）
    E_F = 0.0

    # 计算载流子密度
    fd = fermi_dirac(energies, E_F, temperature)
    n_electrons = trapz(dos * fd, energies)
    n_holes = trapz(dos * (1 - fd), energies)

    # 在狄拉克点的DOS
    dirac_idx = np.argmin(np.abs(energies - 0.0))
    dos_at_dirac = dos[dirac_idx]

    results = {
        'temperature': temperature,
        'fermi_energy': E_F,
        'electron_density': n_electrons,
        'hole_density': n_holes,
        'dos_at_fermi': dos_at_dirac,
        'is_semimetal': abs(dos_at_dirac) < 0.1  # 判断是否为半金属
    }

    return results


if __name__ == "__main__":
    print("计算石墨烯态密度...")
    print("Calculating graphene density of states...")

    # 创建DOS计算器
    dos_calc = GrapheneDOS(t=2.7, a=1.42)

    # 计算态密度
    print("\n计算总态密度...")
    energies, dos = dos_calc.calculate_dos(
        energy_range=(-10, 10),
        n_energy=500,
        n_k=50,
        sigma=0.1
    )

    print(f"能量点数: {len(energies)}")
    print(f"Number of energy points: {len(energies)}")

    # 计算分波态密度
    print("\n计算分波态密度...")
    energies_pdos, pdos = dos_calc.calculate_pdos(
        energy_range=(-10, 10),
        n_energy=500,
        n_k=50,
        sigma=0.1
    )

    # 分析导电性
    print("\n分析导电性质...")
    conductivity_results = analyze_conductivity(energies, dos, temperature=300)

    print(f"\n导电性分析结果 / Conductivity Analysis Results:")
    print(f"温度 / Temperature: {conductivity_results['temperature']} K")
    print(f"费米能级 / Fermi energy: {conductivity_results['fermi_energy']:.4f} eV")
    print(f"费米面态密度 / DOS at Fermi level: {conductivity_results['dos_at_fermi']:.6f} states/eV")
    print(f"是否为半金属 / Is semimetal: {conductivity_results['is_semimetal']}")

    # 绘制图形
    try:
        plot_dos(energies_pdos, pdos, filename='graphene_dos.png')
        plot_dos_and_integrated_dos(energies, dos, filename='graphene_dos_integrated.png')
        print("\n态密度计算完成！")
        print("DOS calculation completed!")
    except Exception as e:
        print(f"绘图错误 / Plotting error: {e}")
