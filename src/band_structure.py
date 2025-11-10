"""
能带结构计算模块
Band Structure Calculation Module

计算并分析石墨烯的能带结构，展示其独特的线性色散关系
Calculate and analyze graphene band structure, showing its unique linear dispersion
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams

# 设置中文字体支持
# Set Chinese font support
rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial Unicode MS', 'SimHei']
rcParams['axes.unicode_minus'] = False


class GrapheneBandStructure:
    """
    石墨烯能带结构计算类
    Graphene Band Structure Calculator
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
        # 石墨烯晶格常数
        # Graphene lattice constant
        self.lattice_constant = a * np.sqrt(3)

    def get_reciprocal_lattice_vectors(self):
        """
        获取倒格矢
        Get reciprocal lattice vectors

        Returns:
        --------
        b1, b2 : ndarray
            倒格矢
            Reciprocal lattice vectors
        """
        # 实空间晶格矢量
        # Real space lattice vectors
        a1 = self.lattice_constant * np.array([np.sqrt(3)/2, 1/2])
        a2 = self.lattice_constant * np.array([np.sqrt(3)/2, -1/2])

        # 倒格矢
        # Reciprocal lattice vectors
        factor = 2 * np.pi / (self.lattice_constant**2 * np.sqrt(3)/2)
        b1 = factor * np.array([1, np.sqrt(3)])
        b2 = factor * np.array([1, -np.sqrt(3)])

        return b1, b2

    def get_high_symmetry_points(self):
        """
        获取高对称点坐标
        Get high symmetry point coordinates

        Returns:
        --------
        points : dict
            高对称点字典 {名称: 坐标}
            Dictionary of high symmetry points {name: coordinates}
        """
        b1, b2 = self.get_reciprocal_lattice_vectors()

        # 布里渊区高对称点
        # High symmetry points in Brillouin zone
        Gamma = np.array([0.0, 0.0])
        K = (b1 + b2) / 3
        M = (b1 + b2) / 2
        Kprime = (2 * b1 + b2) / 3

        points = {
            'Γ': Gamma,
            'K': K,
            'M': M,
            "K'": Kprime
        }

        return points

    def generate_kpath(self, n_points=100):
        """
        生成k空间路径
        Generate k-space path

        Parameters:
        -----------
        n_points : int
            每段路径的点数
            Number of points per segment

        Returns:
        --------
        kpath : ndarray
            k点路径
            k-point path
        labels : list
            高对称点标签和位置
            High symmetry point labels and positions
        """
        points = self.get_high_symmetry_points()

        # 定义路径: Γ -> K -> M -> Γ
        # Define path: Γ -> K -> M -> Γ
        path_segments = [
            ('Γ', 'K'),
            ('K', 'M'),
            ('M', 'Γ')
        ]

        kpath = []
        labels = [('Γ', 0)]
        current_distance = 0

        for i, (start, end) in enumerate(path_segments):
            start_point = points[start]
            end_point = points[end]

            # 线性插值
            # Linear interpolation
            for j in range(n_points):
                t = j / (n_points - 1)
                kpoint = start_point + t * (end_point - start_point)
                kpath.append(kpoint)

            # 添加终点标签
            # Add end point label
            segment_length = np.linalg.norm(end_point - start_point)
            current_distance += segment_length
            if i < len(path_segments) - 1:  # 不重复添加Γ点
                labels.append((end, len(kpath) - 1))

        return np.array(kpath), labels

    def calculate_band_energies(self, kpath):
        """
        计算能带能量
        Calculate band energies

        Parameters:
        -----------
        kpath : ndarray
            k点路径
            k-point path

        Returns:
        --------
        energies : ndarray
            能带能量，形状 (n_bands, n_kpoints)
            Band energies, shape (n_bands, n_kpoints)
        """
        n_kpoints = len(kpath)
        n_bands = 2  # π和π*能带

        energies = np.zeros((n_bands, n_kpoints))

        for i, k in enumerate(kpath):
            kx, ky = k

            # 紧束缚模型的能带公式
            # Tight-binding band formula
            f = (np.exp(1j * kx * self.a) +
                 np.exp(1j * ky * self.a * np.sqrt(3)) +
                 np.exp(-1j * (kx + ky * np.sqrt(3)) * self.a))

            # 能带能量
            # Band energies
            energy_magnitude = self.t * np.abs(f)
            energies[0, i] = energy_magnitude   # π*带（导带）
            energies[1, i] = -energy_magnitude  # π带（价带）

        return energies

    def find_dirac_point_velocity(self):
        """
        计算狄拉克点附近的费米速度
        Calculate Fermi velocity near Dirac point

        Returns:
        --------
        v_F : float
            费米速度 (m/s)
            Fermi velocity (m/s)
        """
        # 在石墨烯中，费米速度约为 v_F = 3/2 * t * a / ℏ
        # In graphene, Fermi velocity is approximately v_F = 3/2 * t * a / ℏ

        hbar_eV_s = 6.582119569e-16  # ℏ in eV·s
        a_m = self.a * 1e-10  # 转换为米

        v_F = (3/2) * self.t * a_m / hbar_eV_s

        return v_F


def calculate_band_structure_with_gpaw(atoms, kpath_points=None, n_points=60):
    """
    使用GPAW计算能带结构
    Calculate band structure using GPAW

    Parameters:
    -----------
    atoms : ase.Atoms
        原子结构
        Atomic structure
    kpath_points : list
        高对称点路径
        High symmetry point path
    n_points : int
        k点数量
        Number of k-points

    Returns:
    --------
    results : dict
        能带结构结果
        Band structure results
    """
    try:
        from gpaw import GPAW
        from ase.dft.band_structure import calculate_band_structure

        # 默认k点路径
        if kpath_points is None:
            kpath_points = 'GMKG'

        # 首先进行自洽计算
        # First perform self-consistent calculation
        calc = GPAW(mode='lcao',
                    xc='PBE',
                    kpts=(12, 12, 1),
                    txt='gpaw_scf.txt')

        atoms.calc = calc
        atoms.get_potential_energy()

        # 计算能带结构
        # Calculate band structure
        bs = calculate_band_structure(atoms, path=kpath_points, npoints=n_points)

        results = {
            'band_structure': bs,
            'energies': bs.energies,
            'path': kpath_points
        }

        return results

    except ImportError:
        print("GPAW未安装，使用紧束缚模型")
        print("GPAW not installed, using tight-binding model")
        return None


def plot_band_structure(kpath, energies, labels, filename='band_structure.png',
                        title='石墨烯能带结构 / Graphene Band Structure'):
    """
    绘制能带结构
    Plot band structure

    Parameters:
    -----------
    kpath : ndarray
        k点路径
        k-point path
    energies : ndarray
        能带能量
        Band energies
    labels : list
        高对称点标签
        High symmetry point labels
    filename : str
        输出文件名
        Output filename
    title : str
        图标题
        Plot title
    """
    fig, ax = plt.subplots(figsize=(10, 6))

    # 计算k点距离用于x轴
    # Calculate k-point distances for x-axis
    distances = np.zeros(len(kpath))
    for i in range(1, len(kpath)):
        distances[i] = distances[i-1] + np.linalg.norm(kpath[i] - kpath[i-1])

    # 绘制能带
    # Plot bands
    n_bands = energies.shape[0]
    colors = plt.cm.viridis(np.linspace(0, 1, n_bands))

    for i in range(n_bands):
        label = f'π* band' if i == 0 else 'π band'
        ax.plot(distances, energies[i], color=colors[i], linewidth=2, label=label)

    # 添加高对称点标记
    # Add high symmetry point markers
    for label, idx in labels:
        ax.axvline(x=distances[idx], color='gray', linestyle='--', alpha=0.5)
        ax.text(distances[idx], ax.get_ylim()[0], label,
                ha='center', va='top', fontsize=12, fontweight='bold')

    # 添加费米能级
    # Add Fermi level
    ax.axhline(y=0, color='red', linestyle='--', linewidth=1, alpha=0.7, label='Fermi level')

    ax.set_xlabel('Wave vector', fontsize=12, fontweight='bold')
    ax.set_ylabel('Energy (eV)', fontsize=12, fontweight='bold')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.legend(loc='best')
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"能带结构已保存到 / Band structure saved to: {filename}")

    return fig


if __name__ == "__main__":
    print("计算石墨烯能带结构...")
    print("Calculating graphene band structure...")

    # 创建能带结构计算器
    bs_calc = GrapheneBandStructure(t=2.7, a=1.42)

    # 生成k点路径
    kpath, labels = bs_calc.generate_kpath(n_points=100)
    print(f"\n生成了 {len(kpath)} 个k点")
    print(f"Generated {len(kpath)} k-points")

    # 计算能带
    energies = bs_calc.calculate_band_energies(kpath)
    print(f"计算了 {energies.shape[0]} 条能带")
    print(f"Calculated {energies.shape[0]} bands")

    # 计算费米速度
    v_F = bs_calc.find_dirac_point_velocity()
    print(f"\n狄拉克点费米速度 / Fermi velocity at Dirac point:")
    print(f"v_F = {v_F:.2e} m/s")
    print(f"v_F/c = {v_F/3e8:.4f} (光速的比例 / fraction of speed of light)")

    # 绘制能带结构
    try:
        plot_band_structure(kpath, energies, labels)
        print("\n能带结构计算完成！")
        print("Band structure calculation completed!")
    except Exception as e:
        print(f"绘图错误 / Plotting error: {e}")
