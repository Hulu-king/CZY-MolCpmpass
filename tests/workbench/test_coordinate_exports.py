"""Coordinate/index identity, format precision and preserved partial exports."""
import copy
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from czy_workbench import core


class CoordinateExports(unittest.TestCase):
    def atoms(self):
        return [core.Atom(17,71,'O','O','MOL','','1',.123456789123,0.,0.),
                core.Atom(99,80,'H','H','MOL','','1',1.123456789123,0.,0.,True)]

    def test_pair_has_actual_hashes_positions_portable_name_and_unchanged_input(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);source=folder/'original.molcpmpass.json';source.write_text('{"molecule":"origin only"}')
            atoms=self.atoms();before=copy.deepcopy(atoms)
            result=core.export_qm_bundle(folder/'qm.ndx',atoms,source,atom_ids=['O','H'],periodic_metadata={})
            m=json.loads(result['mapping'].read_text());g=json.loads(result['provenance'].read_text())
            self.assertEqual([2],m['selected_positions_1based']);self.assertEqual(['H'],m['selected_atom_ids'])
            self.assertEqual(99,m['atoms'][0]['index']);self.assertEqual(80,m['atoms'][0]['serial'])
            self.assertEqual(core.sha256(result['coordinate']),m['source_sha256']);self.assertEqual(core.sha256(result['index']),m['index_sha256'])
            self.assertEqual(core.sha256(source),m['origin_source_sha256']);self.assertEqual('paired',m['mode'])
            self.assertEqual(result['coordinate'].name,m['coordinate_file']);self.assertEqual(m['source_sha256'],g['output_sha256'])
            self.assertEqual(before,atoms);self.assertEqual([2],core.validate_qm_group(result['index'],'QMatoms',2))
            with self.assertRaises(ValueError):core.export_qm_index(folder/'json-source.ndx',atoms,source)
            self.assertFalse((folder/'json-source.ndx').exists())

    def test_gro_raw_units_and_serial_metadata_are_preserved_despite_stale_model_index(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);source=folder/'source.gro'
            source.write_text('two atoms\n2\n'+f'{1:5d}{"MOL":<5}{"O":>5}{71:5d}{.1:8.3f}{.2:8.3f}{.3:8.3f}\n'+
                f'{1:5d}{"MOL":<5}{"H":>5}{80:5d}{.2:8.3f}{.2:8.3f}{.3:8.3f}\n1 1 1\n')
            atoms=core.load_simple_atoms(source);atoms[1].index=99;atoms[1].qm=True;before=copy.deepcopy(atoms)
            self.assertEqual([2],core.export_qm_index(folder/'qm.ndx',atoms,source))
            m=json.loads((folder/'qm.ndx.mapping.json').read_text());self.assertEqual('nm',m['source_coordinate_unit'])
            self.assertEqual(99,m['atoms'][0]['index']);self.assertEqual(80,m['atoms'][0]['serial']);self.assertEqual(before,atoms)
            with self.assertRaises(ValueError):core.export_qm_bundle(folder/'periodic.ndx',atoms,source,periodic_metadata={})
            self.assertFalse((folder/'periodic.ndx').exists())

    def test_whole_ordered_source_vector_not_only_selected_atom_or_count(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);source=folder/'source.pdb';atoms=self.atoms();source.write_text(core.pdb_text(atoms))
            core.export_qm_index(folder/'control.ndx',atoms,source)
            changed=copy.deepcopy(atoms);changed[0].x+=.1
            for name,rows in [('unselected_changed',changed),('reordered',list(reversed(atoms)))]:
                with self.subTest(name=name),self.assertRaises(ValueError):core.export_qm_index(folder/(name+'.ndx'),rows,source)
                self.assertFalse((folder/(name+'.ndx')).exists())
            same=[core.Atom(i,i,'H','H','MOL','','1',float(i),0.,0.,True)for i in (1,2)]
            source2=folder/'hydrogens.pdb';source2.write_text(core.pdb_text(same))
            with self.assertRaises(ValueError):core.export_qm_index(folder/'homoelement.ndx',list(reversed(same)),source2)

    def test_raw_xyz_precision_and_ambiguous_duplicates(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);source=folder/'source.xyz';source.write_text('2\nraw precision\nO 0.123456789123 0 0\nH 1.123456789123 0 0\n')
            atoms=core.load_simple_atoms(source);atoms[1].qm=True
            self.assertEqual([2],core.export_qm_index(folder/'raw.ndx',atoms,source))
            source2=folder/'duplicates.xyz';source2.write_text('2\nambiguous\nH 0 0 0\nH 0 0 0\n');rows=core.load_simple_atoms(source2);rows[0].qm=True
            with self.assertRaises(ValueError):core.export_qm_index(folder/'duplicate.ndx',rows,source2)

    def test_verified_reader_refuses_truncation_bad_box_and_extra_records_without_tightening_display(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp)
            cases={'short.xyz':'3\nshort\nO 0 0 0\nH 1 0 0\n',
                   'extra.xyz':'2\nextra\nO 0 0 0\nH 1 0 0\nH 2 0 0\n',
                   'bad.gro':'two\n2\n'+f'{1:5d}{"MOL":<5}{"O":>5}{71:5d}{.1:8.3f}{.2:8.3f}{.3:8.3f}\n'+
                   f'{1:5d}{"MOL":<5}{"H":>5}{80:5d}{.2:8.3f}{.2:8.3f}{.3:8.3f}\n1 nan 1\n'}
            for name,text in cases.items():
                source=folder/name;source.write_text(text);rows=core.load_simple_atoms(source);rows[1].qm=True
                with self.subTest(name=name),self.assertRaises(ValueError):core.export_qm_index(folder/(name+'.ndx'),rows,source)
                self.assertFalse((folder/(name+'.ndx')).exists())

    def test_pdb_width_checks_follow_actual_rounding_and_do_not_change_viewer_formatter(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp)
            for n,x in enumerate((9999.9996,-999.9996)):
                atoms=self.atoms();atoms[0].x=x
                with self.assertRaises(ValueError):core.export_structure(folder/(str(n)+'.pdb'),atoms)
                self.assertFalse((folder/(str(n)+'.pdb')).exists())
            atoms=self.atoms();atoms[0].x=9999.9994;core.export_structure(folder/'valid.pdb',atoms)
            atoms[0].resid='10000'
            self.assertIn('10000',core.pdb_text(atoms))
            with self.assertRaises(ValueError):core.export_structure(folder/'residue.pdb',atoms)
            atoms[0].resid='1';atoms[0].name='氧'
            with self.assertRaises(ValueError):core.export_structure(folder/'unicode.pdb',atoms)

    def test_all_destination_collisions_and_dangling_symlink_leave_sources_and_other_paths_intact(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);atoms=self.atoms()
            for n,key in enumerate(('coordinate','index','mapping','provenance')):
                paths=core._qm_bundle_paths(folder/(str(n)+'.ndx'),'pdb');paths[key].write_bytes(b'preserve')
                with self.subTest(key=key),self.assertRaises(ValueError):core.export_qm_bundle(paths['index'],atoms,periodic_metadata={})
                self.assertEqual(b'preserve',paths[key].read_bytes());self.assertEqual([key],[k for k,p in paths.items()if p.exists()])
            paths=core._qm_bundle_paths(folder/'link.ndx','pdb');paths['mapping'].symlink_to(folder/'missing')
            with self.assertRaises(ValueError):core.export_qm_bundle(paths['index'],atoms,periodic_metadata={})
            self.assertTrue(paths['mapping'].is_symlink());self.assertFalse(paths['index'].exists())
            output=folder/'geom.xyz';sidecar=Path(str(output)+'.provenance.json');sidecar.write_text('preserve')
            with self.assertRaises(ValueError):core.export_structure(output,atoms)
            self.assertFalse(output.exists());self.assertEqual('preserve',sidecar.read_text())

    def test_reservation_race_keeps_empty_reserved_files_without_success_or_overwrite(self):
        with tempfile.TemporaryDirectory()as temp:
            paths=core._qm_bundle_paths(Path(temp)/'race.ndx','pdb');original=Path.open
            def open_race(path,*args,**kwargs):
                if path==paths['mapping']and args and args[0]=='xb':
                    with original(path,'xb')as stream:stream.write(b'other writer')
                return original(path,*args,**kwargs)
            with patch.object(Path,'open',open_race),self.assertRaises(FileExistsError):core.export_qm_bundle(paths['index'],self.atoms(),periodic_metadata={})
            self.assertEqual(b'',paths['index'].read_bytes());self.assertEqual(b'',paths['coordinate'].read_bytes())
            self.assertEqual(b'other writer',paths['mapping'].read_bytes());self.assertFalse(paths['provenance'].exists())

    def test_each_output_write_failure_preserves_created_files_and_input(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);original=core._write_export_file
            for key in ('coordinate','provenance','index','mapping'):
                paths=core._qm_bundle_paths(folder/(key+'.ndx'),'xyz');atoms=self.atoms();before=copy.deepcopy(atoms)
                def write_failure(path,data,handles):
                    original(path,data,handles)
                    if path==paths[key]:raise OSError('intentional failure after actual write/close')
                with patch.object(core,'_write_export_file',write_failure),self.subTest(key=key),self.assertRaises(OSError):
                    core.export_qm_bundle(paths['index'],atoms,coordinate_format='xyz',periodic_metadata={})
                self.assertTrue(all(p.exists()for p in paths.values()));self.assertEqual(before,atoms)

    def test_real_readback_detects_permuted_geometry_wrong_index_and_close_failure(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);original=core.xyz_text
            with patch.object(core,'xyz_text',lambda atoms:original(list(reversed(atoms)))),self.assertRaises(ValueError):
                core.export_qm_bundle(folder/'wrong-rows.ndx',self.atoms(),coordinate_format='xyz',periodic_metadata={})
            selection=core._selection_bytes
            def wrong_index(atoms):
                data,positions=selection(atoms);return data.replace(b'[ QMatoms ]\n2\n',b'[ QMatoms ]\n1\n'),positions
            with patch.object(core,'_selection_bytes',wrong_index),self.assertRaises(ValueError):
                core.export_qm_bundle(folder/'wrong-index.ndx',self.atoms(),periodic_metadata={})
            original_open=Path.open;target=folder/'close.xyz'
            class Stream:
                def __init__(self,s):self.stream=s
                def __enter__(self):return self
                def __exit__(self,*args):return self.stream.__exit__(*args)
                def __getattr__(self,k):return getattr(self.stream,k)
                def close(self):self.stream.close();raise OSError('intentional real-close failure')
            def open_failure(path,*args,**kwargs):
                stream=original_open(path,*args,**kwargs)
                return Stream(stream)if path==target and args and args[0]=='xb'else stream
            with patch.object(Path,'open',open_failure),self.assertRaises(OSError):core.export_structure(target,self.atoms())
            self.assertTrue(target.exists());self.assertEqual(b'',Path(str(target)+'.provenance.json').read_bytes())

    def test_source_changes_and_periodic_unknown_boundaries_never_claim_success(self):
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);source=folder/'source.xyz';atoms=self.atoms();source.write_text(core.xyz_text(atoms));binding=core.source_snapshot(source)
            source.write_text('2\nchanged\nO 1 0 0\nH 2 0 0\n')
            with self.assertRaises(ValueError):core.export_qm_index(folder/'stale.ndx',atoms,source,source_binding=binding)
            self.assertFalse((folder/'stale.ndx').exists())
            # A source changing after a real index close must also refuse before
            # the already-reserved mapping is written; keep the partial artifacts.
            source.write_text(core.xyz_text(atoms));rows=core.load_simple_atoms(source);rows[1].qm=True
            before=copy.deepcopy(rows);target=folder/'changed-during-write.ndx';write=core._write_export_file
            def change_source(path,data,handles):
                write(path,data,handles)
                if path==target:source.write_text('2\nchanged again\nO 2 0 0\nH 3 0 0\n')
            with patch.object(core,'_write_export_file',change_source),self.assertRaises(ValueError):
                core.export_qm_index(target,rows,source)
            self.assertTrue(target.exists());self.assertEqual(b'',Path(str(target)+'.mapping.json').read_bytes())
            self.assertEqual(before,rows)
            source.write_text(core.xyz_text(atoms));binding=core.source_snapshot(source)
            self.assertIs(False,binding['periodic_record'])
            for name,origin,metadata in [('unknown',None,None),('unknown-readable',source,None),('declared',None,{'pbc':False})]:
                before_files=set(folder.iterdir())
                with self.subTest(name=name),patch.object(core,'_exclusive_export_files',wraps=core._exclusive_export_files)as reserve:
                    with self.assertRaises(ValueError):
                        core.export_qm_bundle(folder/(name+'.ndx'),atoms,origin,periodic_metadata=metadata)
                    reserve.assert_not_called()
                    self.assertEqual(before_files,set(folder.iterdir()))
            self.assertEqual(binding,core.source_snapshot(source))
            core.export_qm_bundle(folder/'known-readable.ndx',atoms,source,periodic_metadata={})
            source.write_text('2\nLattice="1 0 0 0 1 0 0 0 1" pbc="T T T"\nO 0 0 0\nH 1 0 0\n')
            with self.assertRaises(ValueError):core.export_qm_bundle(folder/'periodic.ndx',atoms,source,periodic_metadata={})
            missing=folder/'missing.json';core.export_qm_bundle(folder/'known.nDX',atoms,missing,periodic_metadata={})
            m=json.loads((folder/'known.nDX.mapping.json').read_text());self.assertEqual('missing',m['origin_source_status']);self.assertIsNone(m['origin_source_sha256'])

    def test_existing_sdf_serializer_and_real_reader_share_recorded_precision(self):
        from tests.workbench.test_bond_semantics import cisplatin
        with tempfile.TemporaryDirectory()as temp:
            folder=Path(temp);source=cisplatin();atoms=[core.Atom(**a)for a in source['atoms']];atoms[1].x=2.051234567891
            output=folder/'metal.sdf';core.export_structure(output,atoms,molblock=source['molblock'])
            data=json.loads(Path(str(output)+'.provenance.json').read_text())
            self.assertEqual(core.sha256(output),data['sha256']);self.assertEqual(data['sha256'],data['output_sha256'])
            self.assertIn('V3000',output.read_text());self.assertEqual('sdf',data['coordinate_format'])


if __name__=='__main__':unittest.main()
