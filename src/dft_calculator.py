"""
DFT计算模块
DFT Calculation Module

支持多种计算器：GPAW (真实DFT), Siesta, 或简化的紧束缚模型
Supports multiple calculators: GPAW (real DFT), Siesta, or simplified tight-binding model
"""

import numpy as np
from ase.calculators.calculator import Calculator


class GrapheneTightBinding:
    """
    石墨烯紧束缚模型计算器
    Graphene Tight-Binding Model Calculator

    使用最近邻紧束缚模型计算石墨烯的电子结构
    Uses nearest-neighbor tight-binding model for graphene electronic structure
    """

    def __init__(self, t=2.7):
        """
        Parameters:
        -----------
        t : float
            跃迁积分参数 (eV)
            Hopping parameter (eV)
        """
        self.t = t  # 典型值约2.7 eV

    def get_hamiltonian(self, kx, ky, a=1.42):
        """
        构建动量空间哈密顿量
        Build momentum-space Hamiltonian

        Parameters:
        -----------
        kx, ky : float
            动量空间坐标
            Momentum space coordinates
        a : float
            晶格常数 (Å)
            Lattice constant (Å)

        Returns:
        --------
        H : ndarray
            2x2 哈密顿矩阵
            2x2 Hamiltonian matrix
        """
        # 石墨烯的紧束缚哈密顿量
        # Graphene tight-binding Hamiltonian
        f = np.exp(1j * kx * a) + np.exp(1j * ky * a * np.sqrt(3)) + np.exp(-1j * (kx + ky * np.sqrt(3)) * a)

        H = np.array([
            [0, -self.t * f],
            [-self.t * np.conj(f), 0]
        ])

        return H

    def get_eigenvalues(self, kx, ky, a=1.42):
        """
        计算本征值（能带）
        Calculate eigenvalues (energy bands)

        Returns:
        --------
        eigenvalues : ndarray
            本征能量
            Eigenenergies
        """
        H = self.get_hamiltonian(kx, ky, a)
        eigenvalues = np.linalg.eigvalsh(H)
        return eigenvalues


def setup_gpaw_calculator(mode='lcao', xc='PBE', kpts=(12, 12, 1),
                          h=0.18, nbands='nao', convergence=None):
    """
    设置GPAW计算器进行DFT计算
    Setup GPAW calculator for DFT calculations

    Parameters:
    -----------
    mode : str
        计算模式：'lcao' (线性组合原子轨道) 或 'fd' (有限差分)
        Calculation mode: 'lcao' (linear combination of atomic orbitals) or 'fd' (finite difference)
    xc : str
        交换关联泛函：'PBE', 'LDA', etc.
        Exchange-correlation functional
    kpts : tuple
        k点网格
        k-point mesh
    h : float
        网格间距 (Å) - 仅用于fd模式
        Grid spacing (Å) - only for fd mode
    nbands : int or str
        能带数量，'nao' 表示等于原子轨道数
        Number of bands, 'nao' means equal to number of atomic orbitals
    convergence : dict
        收敛标准
        Convergence criteria

    Returns:
    --------
    calc : GPAW
        GPAW计算器对象
        GPAW calculator object
    """
    try:
        from gpaw import GPAW, FermiDirac

        if convergence is None:
            convergence = {'energy': 0.0005, 'density': 1.0e-4, 'eigenstates': 1.0e-4}

        calc = GPAW(
            mode=mode,
            xc=xc,
            kpts=kpts,
            h=h if mode == 'fd' else None,
            nbands=nbands,
            occupations=FermiDirac(0.05),
            convergence=convergence,
            txt='gpaw_output.txt'
        )

        return calc

    except ImportError:
        print("警告：GPAW未安装，无法进行真实DFT计算")
        print("Warning: GPAW not installed, cannot perform real DFT calculations")
        return None


def setup_siesta_calculator(mesh_cutoff=200, xc='PBE', kpts=(12, 12, 1)):
    """
    设置Siesta计算器
    Setup Siesta calculator

    Parameters:
    -----------
    mesh_cutoff : float
        网格截断能量 (Ry)
        Mesh cutoff energy (Ry)
    xc : str
        交换关联泛函
        Exchange-correlation functional
    kpts : tuple
        k点网格
        k-point mesh

    Returns:
    --------
    calc : Siesta
        Siesta计算器对象
        Siesta calculator object
    """
    try:
        from ase.calculators.siesta import Siesta

        calc = Siesta(
            mesh_cutoff=mesh_cutoff,
            xc=xc,
            kpts=kpts,
            basis_set='DZP',
            energy_shift=0.01,
            fdf_arguments={
                'SCFMustConverge': True,
                'COOP.Write': True,
                'WriteDenchar': True,
            }
        )

        return calc

    except ImportError:
        print("警告：Siesta未安装")
        print("Warning: Siesta not installed")
        return None


class SimpleGrapheneCalculator(Calculator):
    """
    简化的石墨烯计算器（用于演示和测试）
    Simplified graphene calculator (for demonstration and testing)

    使用解析模型而非完整DFT
    Uses analytical model instead of full DFT
    """

    implemented_properties = ['energy', 'forces']

    def __init__(self, **kwargs):
        Calculator.__init__(self, **kwargs)
        self.tb_model = GrapheneTightBinding()

    def calculate(self, atoms=None, properties=['energy'], system_changes=['positions']):
        """
        执行简化计算
        Perform simplified calculation
        """
        Calculator.calculate(self, atoms, properties, system_changes)

        # 简单的LJ势能估算
        # Simple LJ potential estimation
        positions = atoms.get_positions()
        n_atoms = len(atoms)

        energy = 0.0
        forces = np.zeros((n_atoms, 3))

        # 碳-碳键的简化势能
        # Simplified C-C bond potential
        bond_length = 1.42  # Å
        k = 50.0  # 弹簧常数 / spring constant (eV/Å²)

        for i in range(n_atoms):
            for j in range(i + 1, n_atoms):
                rij = positions[j] - positions[i]
                dist = np.linalg.norm(rij)

                if dist < 2.0:  # 仅考虑近邻
                    energy += 0.5 * k * (dist - bond_length)**2

        self.results['energy'] = energy
        self.results['forces'] = forces


def run_dft_calculation(atoms, calculator_type='tight-binding', **calc_kwargs):
    """
    运行DFT计算
    Run DFT calculation

    Parameters:
    -----------
    atoms : ase.Atoms
        原子结构
        Atomic structure
    calculator_type : str
        计算器类型：'gpaw', 'siesta', 'tight-binding', 或 'simple'
        Calculator type: 'gpaw', 'siesta', 'tight-binding', or 'simple'
    **calc_kwargs : dict
        传递给计算器的额外参数
        Additional parameters for calculator

    Returns:
    --------
    results : dict
        计算结果
        Calculation results
    """
    results = {}

    if calculator_type == 'gpaw':
        calc = setup_gpaw_calculator(**calc_kwargs)
        if calc is None:
            print("回退到简化计算器 / Falling back to simplified calculator")
            calculator_type = 'simple'
            calc = SimpleGrapheneCalculator()
    elif calculator_type == 'siesta':
        calc = setup_siesta_calculator(**calc_kwargs)
        if calc is None:
            calculator_type = 'simple'
            calc = SimpleGrapheneCalculator()
    elif calculator_type == 'tight-binding':
        calc = SimpleGrapheneCalculator()
    else:
        calc = SimpleGrapheneCalculator()

    # 设置计算器并计算
    atoms.calc = calc

    try:
        energy = atoms.get_potential_energy()
        forces = atoms.get_forces()

        results['energy'] = energy
        results['forces'] = forces
        results['calculator_type'] = calculator_type

        print(f"\n计算完成 / Calculation completed:")
        print(f"计算器类型 / Calculator type: {calculator_type}")
        print(f"总能量 / Total energy: {energy:.4f} eV")
        print(f"平均每原子能量 / Energy per atom: {energy/len(atoms):.4f} eV")

    except Exception as e:
        print(f"计算错误 / Calculation error: {e}")
        results['error'] = str(e)

    return results


if __name__ == "__main__":
    # 测试紧束缚模型
    # Test tight-binding model
    print("测试石墨烯紧束缚模型...")
    print("Testing graphene tight-binding model...")

    tb = GrapheneTightBinding(t=2.7)

    # 计算Γ点的能量
    # Calculate energy at Γ point
    kx, ky = 0.0, 0.0
    eigenvalues = tb.get_eigenvalues(kx, ky)
    print(f"\nΓ点本征值 / Eigenvalues at Γ point: {eigenvalues}")

    # 计算K点的能量（狄拉克点）
    # Calculate energy at K point (Dirac point)
    a = 1.42
    kx = 4 * np.pi / (3 * np.sqrt(3) * a)
    ky = 0.0
    eigenvalues_K = tb.get_eigenvalues(kx, ky)
    print(f"K点本征值 / Eigenvalues at K point: {eigenvalues_K}")
