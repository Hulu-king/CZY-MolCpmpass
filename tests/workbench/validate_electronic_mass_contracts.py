"""Mass/graph projection boundaries in the chemistry dependency environment."""
import copy,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from rdkit import Chem
from pyscf import gto
from czy_workbench.electronic_masses import atomic_masses
from czy_workbench.molecular_backend import describe
from czy_workbench.molecular_quantum import build_input
class NuclearIdentity(unittest.TestCase):
    def test_deuterium_uses_tabulated_nuclide_mass(self):
        atoms=[dict(element='H',isotope=2),dict(element='H')];mol=gto.M(atom='H 0 0 0; H 0 0 .74',verbose=0);mass=atomic_masses(atoms,mol);self.assertAlmostEqual(mass[0],2.014101778,places=8);self.assertAlmostEqual(mass[1],1.008,places=4)
    def test_unknown_or_fractional_nuclide_is_not_replaced_by_mass_number(self):
        mol=gto.M(atom='H 0 0 0; H 0 0 .74',verbose=0)
        for isotope in [True,-1,2.5,299]:
            with self.subTest(isotope=isotope),self.assertRaises(ValueError):atomic_masses([dict(element='H',isotope=isotope),dict(element='H')],mol)
    def test_graph_description_retains_isotopes_in_atom_order(self):
        mol=Chem.MolFromSmiles('[2H]O[H]');mol=Chem.AddHs(mol);mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()));d=describe(mol);self.assertEqual(d['isotope_numbers'],[a.GetIsotope() for a in mol.GetAtoms()])
    def test_nonprojecting_engines_cannot_silently_ignore_labels(self):
        atoms=[dict(element='H',isotope=2,x=0,y=0,z=0),dict(element='H',x=0,y=0,z=.74)]
        for engine in ['cp2k','gaussian','orca']:
            with self.subTest(engine=engine),self.assertRaisesRegex(ValueError,'同位素'):build_input(atoms,dict(engine=engine,task='freq',charge=0,multiplicity=1,method='HF',basis='sto-3g'))
if __name__=='__main__':unittest.main()
