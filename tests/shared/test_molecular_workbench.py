# Shared service regression migrated from CZY_AIDD/tests/test_molecular_workbench.py; source data fixtures remain isolated.
"""Contracts that guard source preservation and scientific parameter mistakes."""
import importlib.util
import json
import math
from pathlib import Path
import tempfile
import unittest

SOURCE=Path(__file__).resolve().parents[2]/'czy_science/services/molecular_workbench.py'
spec=importlib.util.spec_from_file_location('molecular_contracts',SOURCE);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

TOP='''[ defaults ]
1 2 yes 0.5 0.833333
[ moleculetype ]
Protein 3
[ atoms ]
1 C 1 ALA CA 1 0.0 12.01
2 H 1 ALA HA 1 0.0 1.008
[ bonds ]
1 2 1 0.1 1000
[ moleculetype ]
Lipid 3
[ atoms ]
1 P 1 PSM P 1 0.0 30.97
2 O 1 PSM O 1 0.0 16.00
[ system ]
Contract only
[ molecules ]
Protein 1
Lipid 10
'''


class MolecularContracts(unittest.TestCase):
    def test_leaflet_sum_and_names(self):
        with self.assertRaises(ValueError):m.leaflet({'upper':{'POPC':90}},'upper')
        with self.assertRaises(ValueError):m.leaflet({'upper':{'SM':100}},'upper')
        self.assertEqual(m.leaflet({'upper':{'PSM':15,'POPC':85}},'upper'),{'PSM':15,'POPC':85})

    def test_nonfinite(self):
        for v in (float('nan'),float('inf'),-.001):
            with self.assertRaises(ValueError):m.finite(v,'duration',0)

    def test_local_restraint_indices_and_head_z_only(self):
        text,counts=m._restraint_topology(TOP)
        self.assertEqual(counts,{'solute':1,'lipid_head':1})
        self.assertEqual(text.count('[ position_restraints ]'),2)
        self.assertIn('1 1 CZY_SOLU_FC CZY_SOLU_FC CZY_SOLU_FC',text)
        self.assertIn('1 1 0 0 CZY_HEAD_FC',text)
        self.assertNotIn('2 1 CZY_',text)
        self.assertLess(text.rfind('#endif'),text.index('[ system ]'))

    def test_no_silent_include_or_existing_restraint_rewrite(self):
        for text in ('#include "forcefield.itp"\n'+TOP,TOP+'\n[ position_restraints ]\n1 1 2 2 2\n'):
            with self.assertRaises(ValueError):m._restraint_topology(text)

    def test_protocol_continuation_and_source_readonly(self):
        with tempfile.TemporaryDirectory() as root:
            root=Path(root);top=root/'input.top';top.write_text(TOP);gro=root/'input.gro';gro.write_text('fixture');out=root/'result';out.mkdir()
            source_hash=m.fingerprint(top);result=m.protocol({'topology':str(top),'coordinates':str(gro),'gmx':'/usr/bin/true','stages':m.DEFAULT_STAGES},out)
            self.assertFalse(result['executed']);self.assertEqual(m.fingerprint(top),source_hash)
            a=(out/'eq1_nvt.mdp').read_text();b=(out/'md.mdp').read_text()
            self.assertIn('gen-vel = yes',a);self.assertIn('gen-vel = no',b);self.assertIn('pcoupltype = semiisotropic',b);self.assertIn('CZY_SOLU_FC=0.0',b)
            plan=json.loads((out/'protocol.json').read_text());self.assertIn('-t',plan['commands'][-2]);self.assertIn('-pme',plan['commands'][1]);self.assertIn('cpu',plan['commands'][1])

    def test_bad_protocol_fails_before_any_engine(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);top=root/'source.top';top.write_text(TOP);gro=root/'source.gro';gro.write_text('fixture')
            for i,stages in enumerate(([['bad;name',1,.002,0,0,'no']],[['md',1,.002,1,0,'C-rescale']],[['md',1,.003,0,0,'no']])):
                out=root/str(i);out.mkdir()
                with self.assertRaises(ValueError):m.protocol({'topology':str(top),'coordinates':str(gro),'gmx':'/usr/bin/true','stages':stages,'execute':True},out)
                self.assertFalse((out/'commands.jsonl').exists())

    def test_existing_output_cannot_be_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(FileExistsError):m.execute({'operation':'download','settings':{}},directory)

    def test_inferred_membrane_center_does_not_assume_OPM_zero(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/'snapshot.pdb';p.write_text('')
            aa=[{'resname':'PC','name':'P','xyz':[0,0,z]} for z in (38,39,40,41,78,79,80,81)]
            result=m._bilayer_center(aa,p);self.assertAlmostEqual(result['center_Z_A'],59.5)
            self.assertIn('independent of OPM',result['method'])

    def test_pure_membrane_restraints_do_not_require_a_fictitious_protein(self):
        top=TOP[TOP.index('[ moleculetype ]\nLipid'):];text,counts=m._restraint_topology(top)
        self.assertEqual(counts['solute'],0);self.assertEqual(counts['lipid_head'],1)

    def test_coordinate_assembly_preserves_covalent_annotations_and_chain_boundaries(self):
        def atom(serial,name,res,chain,x):
            return f'ATOM  {serial:5d} {name:>4s} {res:3s} {chain}   1    {x:8.3f}{0.:8.3f}{0.:8.3f}  1.00  0.00           C'
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);rec=root/'receptor.pdb';lig=root/'ligand.pdb';out=root/'out';out.mkdir()
            rec.write_text('SSBOND   1 CYS A    1    CYS B    1\n'+atom(1,'CA','CYS','A',0)+'\nTER\n'+atom(2,'CA','CYS','B',5)+'\nTER\nCONECT    1    2\nEND\n')
            lig.write_text(atom(1,'C1','LIG','L',10)+'\nEND\n')
            result=m.assemble_complex({'structure':str(rec),'ligand':str(lig)},out);text=(out/'complex.pdb').read_text()
            self.assertIn('SSBOND',text);self.assertIn('CONECT    1    2',text)
            self.assertEqual(len([line for line in text.splitlines() if line.startswith('TER')]),3)
            self.assertEqual([int(a['line'][6:11]) for a in m.atoms(out/'complex.pdb')],[1,2,3])
            self.assertEqual(result['closest_heavy_atom_distance_A'],5)


if __name__=='__main__':unittest.main()
