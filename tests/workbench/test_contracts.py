"""Scientific execution and file identity contracts; no research inputs."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from czy_workbench import core


class Contracts(unittest.TestCase):
    def test_gpu_library_selection_does_not_change_cpu_backend(self):
        cpu = core.environment(str(core.ROOT/'runtime/gromacs-qmmm/bin/gmx_mpi_d'))
        gpu = core.environment(str(core.ROOT/'runtime/gromacs-qmmm-gpu/bin/gmx_mpi_d'))
        self.assertEqual(cpu['LD_LIBRARY_PATH'].split(':')[0], str(core.PREFIX/'lib'))
        self.assertEqual(gpu['LD_LIBRARY_PATH'].split(':')[0], str(core.ROOT/'runtime/cp2k-gpu/lib'))
        self.assertNotIn('/stubs', gpu['LD_LIBRARY_PATH'])
        self.assertEqual(cpu['CP2K_DATA_DIR'], gpu['CP2K_DATA_DIR'])

    def test_changed_gpu_binary_cannot_reuse_passed_validation(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            binary = root/'runtime/cp2k-gpu/bin/cp2k'
            binary.parent.mkdir(parents=True)
            binary.write_text('#!/bin/sh\necho "cp2kflags: omp cuda"\n')
            binary.chmod(0o755)
            manifest = root/'runtime/cp2k-gpu/backend.json'
            core.atomic_json(manifest, {'files': {str(binary): core.sha256(binary)}, 'validation': {'passed': True}})
            with patch.object(core, 'ROOT', root):
                self.assertEqual(core.probe_tool('cp2k_gpu', str(binary))['capabilities']['water_test'], 'passed')
                binary.write_text(binary.read_text()+'# modified\n')
                self.assertEqual(core.probe_tool('cp2k_gpu', str(binary))['capabilities']['water_test'], 'not verified')

    def test_staging_keeps_includes_and_source_identity(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            source = folder/'force field.itp'
            source.write_text('sentinel original')
            before = core.sha256(source)
            record = core.new_run(folder/'runs with spaces', 'test', sys.executable,
                ['-c', 'pass'], files=[{'source': str(source), 'relative': 'my.ff/force field.itp'}],
                generated={'input.inp': 'test'})
            staged = Path(record['directory'])/'my.ff/force field.itp'
            self.assertEqual(core.sha256(staged), before)
            final = core.finish_record(record, 0)
            self.assertTrue(final['source_inputs_unchanged'])
            self.assertFalse(final['scientifically_validated'])
            self.assertEqual(final['status'], 'process_succeeded')

    def test_reject_escape_and_collision_before_creating_run(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            source = folder/'source'
            source.write_text('original')
            for relative in ('../outside', '/tmp/escape', 'run.json'):
                with self.assertRaises(ValueError):
                    core.new_run(folder/'runs', 'test', sys.executable, [],
                        files=[{'source': str(source), 'relative': relative}])
            with self.assertRaises(ValueError):
                core.new_run(folder/'runs', 'test', sys.executable, [], files=[source, source])
            self.assertFalse((folder/'runs').exists())
            with self.assertRaises(ValueError):
                core.new_run('', 'test', sys.executable, [])

    def test_gro_nm_to_angstrom_and_index_mapping(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            source = folder/'test.gro'
            source.write_text('two atoms\n2\n'+
                f'{1:5d}{"MOL":<5}{"O":>5}{71:5d}{0.1:8.3f}{0.2:8.3f}{0.3:8.3f}\n'+
                f'{1:5d}{"MOL":<5}{"H":>5}{80:5d}{0.2:8.3f}{0.2:8.3f}{0.3:8.3f}\n1 1 1\n')
            atoms = core.load_simple_atoms(source)
            self.assertAlmostEqual(atoms[0].x, 1.0)
            atoms[1].qm = True
            target = folder/'qm.ndx'
            self.assertEqual(core.export_qm_index(target, atoms, source), [2])
            self.assertIn('\n2\n', target.read_text())
            self.assertEqual(json.loads((folder/'qm.ndx.mapping.json').read_text())['atoms'][0]['serial'], 80)

    def test_output_failure_not_hidden_by_zero_return_code(self):
        with tempfile.TemporaryDirectory() as temp:
            record = core.new_run(temp, 'cp2k', sys.executable, [])
            (Path(record['directory'])/'cp2k.out').write_text('SCF run NOT converged\nENERGY| Total FORCE_EVAL ( QS ) energy [a.u.]: -1.2\nPROGRAM ENDED AT now\n')
            final = core.finish_record(record, 0)
            self.assertEqual(final['status'], 'output_checks_failed')
            self.assertFalse(final['scientifically_validated'])

    def test_colvar_rejects_mixed_header_and_nonfinite(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/'COLVAR'
            for text in ('#! FIELDS time d\n0 nan\n', '#! FIELDS time d\n0 1\n#! FIELDS time a\n1 2\n'):
                path.write_text(text)
                with self.assertRaises(ValueError): core.parse_colvar(path)

    def test_qm_boundary_checks_and_explicit_charge(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'index.ndx'
            path.write_text('[ System ]\n1 2 3\n[ QMatoms ]\n1 3\n')
            self.assertEqual(core.validate_qm_group(path,'QMatoms',3),[1,3])
            with self.assertRaises(ValueError):core.validate_qm_group(path,'QMatoms',2)
            path.write_text('[ System ]\n1 2 3\n[ QMatoms ]\n1 1\n')
            with self.assertRaises(ValueError):core.validate_qm_group(path,'QMatoms',3)
        text=core.qm_mdp('dt = 0.002\nqmmm-cp2k-qmcharge = 99\n','QMatoms',-1,2,'PBE')
        self.assertIn('dt = 0.002',text)
        self.assertIn('qmmm-cp2k-qmcharge = -1',text)
        self.assertNotIn('99',text)
        with self.assertRaises(ValueError):core.qm_mdp('','QMatoms','',1,'PBE')

    def test_custom_cp2k_input_cannot_silently_conflict_with_ui(self):
        text='RUN_TYPE ENERGY_FORCE\nCHARGE -1\nMULTIPLICITY 2\nCOORD_FILE_NAME run_cp2k.pdb\nCOORD_FILE_FORMAT PDB\nCHARGE_EXTENDED TRUE\n'
        core.validate_cp2k_joint(text,-1,2)
        with self.assertRaises(ValueError):core.validate_cp2k_joint(text,0,2)
        with self.assertRaises(ValueError):core.validate_cp2k_joint(text+'@INCLUDE other.inp',-1,2)

    def test_cp2k_current_output_without_colon(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'cp2k.out'
            path.write_text('ENERGY| Total FORCE_EVAL ( QS ) energy [hartree] -1.23456789\nPROGRAM ENDED AT now\n')
            self.assertEqual(core.parse_cp2k_output(path)['energies_hartree'],[-1.23456789])

    def test_reject_alternate_atom_index_ambiguity(self):
        with tempfile.TemporaryDirectory() as temp:
            folder=Path(temp)
            atoms=[core.Atom(1,1,'C','C','MOL','A','1',0.,0.,0.,True)]
            pdb=core.pdb_text(atoms).splitlines()[0]
            source=folder/'alternate.pdb'
            source.write_text(pdb+'\n'+pdb[:16]+'B'+pdb[17:]+'\nEND\n')
            loaded=core.load_simple_atoms(source)
            self.assertEqual(len(loaded),1)
            loaded[0].qm=True
            with self.assertRaises(ValueError):core.export_qm_index(folder/'qm.ndx',loaded,source)


if __name__ == '__main__':
    unittest.main()
