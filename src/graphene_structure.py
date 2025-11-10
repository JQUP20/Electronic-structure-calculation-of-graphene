"""
石墨烯结构构建模块
Graphene Structure Builder Module
"""

import numpy as np
from ase import Atoms
from ase.build import graphene


def build_graphene_cell(size=(1, 1), vacuum=10.0):
    """
    构建石墨烯晶胞
    Build graphene unit cell

    Parameters:
    -----------
    size : tuple
        晶胞重复次数 (nx, ny)
        Supercell repetitions (nx, ny)
    vacuum : float
        真空层厚度 (Å)
        Vacuum layer thickness (Å)

    Returns:
    --------
    atoms : ase.Atoms
        石墨烯结构对象
        Graphene structure object
    """
    # 石墨烯的碳-碳键长 (Å)
    # C-C bond length in graphene
    bond_length = 1.42

    # 构建石墨烯结构
    # Build graphene structure
    atoms = graphene(
        size=size,
        a=bond_length,
        vacuum=vacuum
    )

    # 设置周期性边界条件
    # Set periodic boundary conditions
    atoms.set_pbc([True, True, False])

    return atoms


def build_graphene_nanoribbon(width=5, length=10, edge='zigzag', vacuum=10.0):
    """
    构建石墨烯纳米带
    Build graphene nanoribbon

    Parameters:
    -----------
    width : int
        纳米带宽度（单位：原子）
        Nanoribbon width (in atoms)
    length : int
        纳米带长度（单位：原子）
        Nanoribbon length (in atoms)
    edge : str
        边缘类型：'zigzag' 或 'armchair'
        Edge type: 'zigzag' or 'armchair'
    vacuum : float
        真空层厚度 (Å)
        Vacuum layer thickness (Å)

    Returns:
    --------
    atoms : ase.Atoms
        石墨烯纳米带结构
        Graphene nanoribbon structure
    """
    bond_length = 1.42

    # 构建基础石墨烯
    base = graphene(size=(length, width), a=bond_length, vacuum=vacuum)

    if edge == 'armchair':
        # 扶手椅型边缘需要旋转90度
        base.rotate(90, 'z', center='COP')

    base.set_pbc([False, False, False])

    return base


def get_structure_info(atoms):
    """
    获取结构信息
    Get structure information

    Parameters:
    -----------
    atoms : ase.Atoms
        原子结构对象
        Atomic structure object

    Returns:
    --------
    info : dict
        结构信息字典
        Structure information dictionary
    """
    info = {
        'n_atoms': len(atoms),
        'cell': atoms.cell.array,
        'volume': atoms.get_volume(),
        'positions': atoms.get_positions(),
        'chemical_symbols': atoms.get_chemical_symbols(),
        'pbc': atoms.get_pbc(),
    }

    return info


def visualize_structure(atoms, filename='graphene_structure.png'):
    """
    可视化石墨烯结构
    Visualize graphene structure

    Parameters:
    -----------
    atoms : ase.Atoms
        原子结构
        Atomic structure
    filename : str
        输出文件名
        Output filename
    """
    try:
        from ase.visualize import view
        view(atoms)
    except:
        print("无法启动可视化界面 / Cannot launch visualization interface")
        print(f"原子数量 / Number of atoms: {len(atoms)}")
        print(f"化学式 / Chemical formula: {atoms.get_chemical_formula()}")
        print(f"晶胞参数 / Cell parameters: {atoms.cell.cellpar()}")


if __name__ == "__main__":
    # 测试代码
    # Test code
    print("构建石墨烯单层结构...")
    print("Building graphene monolayer structure...")

    # 构建4x4超胞
    graphene_cell = build_graphene_cell(size=(4, 4), vacuum=10.0)
    info = get_structure_info(graphene_cell)

    print(f"\n结构信息 / Structure Information:")
    print(f"原子数量 / Number of atoms: {info['n_atoms']}")
    print(f"化学式 / Chemical formula: {graphene_cell.get_chemical_formula()}")
    print(f"晶胞体积 / Cell volume: {info['volume']:.2f} Å³")
    print(f"周期性边界 / Periodic boundaries: {info['pbc']}")
