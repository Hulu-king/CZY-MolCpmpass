"""Explicit isotopes use tabulated nuclide mass; unlabeled atoms use PySCF averages."""
MAX_ISOTOPE_NUMBER=300


def nuclide_mass(element,isotope):
    """Return registered neutral atomic mass in u, or None for unspecified.

    A mass number is an identity, not a replacement for a measured mass.
    Importing this module does not require either RDKit or PySCF.
    """
    import math
    if type(isotope)is not int or not 0<=isotope<=MAX_ISOTOPE_NUMBER:
        raise ValueError('同位素质量数须为 0–300 的整数；0 表示未指定核素')
    if not isotope:return None
    from rdkit import Chem
    table=Chem.GetPeriodicTable()
    mass=float(table.GetMassForIsotope(table.GetAtomicNumber(element),isotope))
    if not math.isfinite(mass) or mass<=0:
        raise ValueError('指定核素没有已登记的质量，不能使用质量数代替')
    return mass


def atomic_masses(atoms,mol):
    import numpy as np
    masses=list(map(float,mol.atom_mass_list(isotope_avg=True)))
    for index,atom in enumerate(atoms):
        mass=nuclide_mass(atom['element'],atom.get('isotope',0))
        if mass is not None:masses[index]=mass
    return np.asarray(masses)
