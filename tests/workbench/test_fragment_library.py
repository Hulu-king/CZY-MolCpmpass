"""Actual chemical validation, catalog conflicts, revisions and process locks."""
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import uuid

from czy_workbench import core
from czy_workbench.molecular_fragment_library import (LibraryStore,empty_library,make_entry,
    validate_metadata,put_entry,remove_entry,merge_libraries)
from tests.workbench.test_fragment_templates import capture
from tests.workbench.test_fragment_transfer import copied,source_request
from tests.workbench.test_fragment_graft import aromatic_pair,graft,hydrogen,connect
from tests.workbench.test_manual_builder import independent_ring_readback


class FragmentLibrary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source=core.chemical_request('from_smiles',smiles='[2H][13CH2]O')
        cls.packet=capture(copied(cls.source)['packet'])['packet']

    def entry(self,name='含核素醇',category='醇',**options):
        return make_entry(copy.deepcopy(self.packet),name,category,**options)

    def library(self,*entries):
        value=empty_library()
        for entry in entries:value=put_entry(value,entry)
        return value

    def test_names_and_categories_are_normalized_and_preserved_after_last_entry_removal(self):
        original=empty_library();entry=self.entry(name='  alcohol  ',category='  oxygen  ');snapshot=copy.deepcopy(entry)
        value=put_entry(original,entry);removed=remove_entry(value,entry['id'])
        self.assertEqual('alcohol',value['fragments'][0]['name']);self.assertEqual(['oxygen'],removed['categories'])
        self.assertEqual([],removed['fragments']);self.assertEqual(empty_library(),original);self.assertEqual(snapshot,entry)
        for name in ['', ' \n ', 'bad\x00name', 'x'*129]:
            with self.subTest(name=repr(name)),self.assertRaises(ValueError):self.entry(name=name)

    def test_same_name_and_id_conflicts_require_exact_identity_replacement_and_keep_old_identity(self):
        first=self.entry();base=self.library(first);snapshot=copy.deepcopy(base);candidate=self.entry()
        with self.assertRaises(ValueError):put_entry(base,candidate)
        with self.assertRaises(ValueError):put_entry(base,candidate,replace_id=uuid.uuid4().hex)
        replaced=put_entry(base,candidate,replace_id=first['id'])
        self.assertEqual(first['id'],replaced['fragments'][0]['id']);self.assertEqual(snapshot,base)
        renamed=dict(first,name='renamed',category='new category');updated=put_entry(base,renamed,replace_id=first['id'])
        self.assertEqual(['醇','new category'],updated['categories']);self.assertEqual('renamed',updated['fragments'][0]['name'])
        other=self.entry(name='other');two=put_entry(base,other)
        with self.assertRaises(ValueError):put_entry(two,dict(first,name='other'),replace_id=first['id'])

    def test_import_conflicts_are_atomic_and_explicit_replacements_or_skips_preserve_categories(self):
        first=self.entry();base=self.library(first);incoming_entry=self.entry();incoming=self.library(incoming_entry)
        incoming['categories'].append('独立分类');snapshot=copy.deepcopy((base,incoming))
        with self.assertRaises(ValueError):merge_libraries(base,incoming)
        replaced=merge_libraries(base,incoming,replacements={incoming_entry['id']:first['id']})
        self.assertEqual(first['id'],replaced['fragments'][0]['id']);self.assertEqual(['醇','独立分类'],replaced['categories'])
        skipped=merge_libraries(base,incoming,skip_ids=[incoming_entry['id']]);self.assertEqual(base['fragments'],skipped['fragments'])
        with self.assertRaises(ValueError):merge_libraries(base,incoming,replacements={incoming_entry['id']:uuid.uuid4().hex})
        with self.assertRaises(ValueError):merge_libraries(base,incoming,skip_ids=[uuid.uuid4().hex])
        self.assertEqual(snapshot,(base,incoming))

    def test_import_that_collides_with_two_distinct_existing_rows_cannot_silently_replace_either(self):
        first=self.entry(name='one');second=self.entry(name='two');base=self.library(first,second)
        mixed=dict(first,name='two');incoming=self.library(mixed)
        for identity in [first['id'],second['id']]:
            with self.subTest(identity=identity),self.assertRaises(ValueError):merge_libraries(base,incoming,replacements={mixed['id']:identity})

    def test_active_real_port_selects_the_first_actual_union_connection_without_changing_atoms_or_packet(self):
        source,target,packet,actions=aromatic_pair();raw=capture(packet)['packet'];entry=make_entry(raw,'芳香双端片段','芳香',active_port_id='p1')
        self.assertEqual(raw['ports'][1]['inside_id'],entry['active_atom_id']);snapshot=copy.deepcopy(entry)
        library=core.chemical_request('model_fragment',action='validate_library',library=self.library(entry))['library']
        inspected=core.chemical_request('model_fragment',action='inspect',packet=entry['packet'],active_port_id=entry['active_port_id'])
        self.assertEqual(1,inspected['selection_report']['cut_bonds'][0]['port'])
        result=graft(target,entry['packet'],actions,active_port_id=entry['active_port_id']);read=independent_ring_readback(result,'[13cH]1ccc2ccccc2c1')
        self.assertEqual(read['reference'],read['actual']);self.assertEqual('p1',result['coordinate_provenance']['active_port_id'])
        self.assertEqual(1,result['fragment_transfer']['connections'][0]['cut']['port']);self.assertEqual(snapshot,entry)
        self.assertEqual(entry,library['fragments'][0])
        for options in [dict(active_port_id='p9'),dict(active_port_id=True)]:
            with self.subTest(options=options),self.assertRaises(ValueError):graft(target,entry['packet'],actions,**options)
        with self.assertRaises(ValueError):make_entry(raw,'bad','bad',active_atom_id='a0',active_port_id='p1')

    def test_actual_store_reload_keeps_nuclei_labels_coordinates_and_prior_exact_revision(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'personal.json';store=LibraryStore(path);start=store.load();self.assertIsNone(start['version']);self.assertFalse(path.exists())
            first=self.library(self.entry());saved=store.commit(first,start['version']);before=path.read_bytes()
            loaded=LibraryStore(path).load();self.assertEqual(first,loaded['library']);self.assertEqual(saved['version'],loaded['version'])
            second=put_entry(loaded['library'],self.entry(name='second'));saved2=store.commit(second,loaded['version'])
            self.assertNotEqual(saved['version'],saved2['version']);self.assertEqual(second,store.load()['library'])
            revision=Path(saved2['revision']);self.assertEqual(before,(revision/path.name).read_bytes())
            record=json.loads((revision/'revision.json').read_text());self.assertTrue(record['original_preserved'])
            raw=json.loads(path.read_text())['fragments'][0]['packet'];self.assertEqual(self.packet,raw)
            self.assertNotIn(str(path),path.read_text());self.assertNotIn('coordinate_provenance',path.read_text())

    def test_active_port_survives_additional_explicit_hydrogen_opening_and_resolution(self):
        source,target,packet,actions=aromatic_pair();raw=capture(packet)['packet']
        inspected=core.chemical_request('model_fragment',action='inspect',packet=raw)
        leaving=inspected['source_hydrogens'][0]['atom_id'];before=copy.deepcopy(raw)
        derived=core.chemical_request('model_fragment',action='inspect',packet=raw,source_hydrogen_ids=[leaving],active_port_id='p1')
        self.assertEqual(1,derived['selection_report']['cut_bonds'][0]['port']);self.assertEqual(3,len(derived['selection_report']['cut_bonds']))
        actions=actions+[dict(port=2,action='cap_hydrogen',length_angstrom=1.09)]
        result=graft(target,raw,actions,source_hydrogen_ids=[leaving],active_port_id='p1');read=independent_ring_readback(result,'[13cH]1ccc2ccccc2c1')
        self.assertEqual(read['reference'],read['actual']);self.assertEqual(1,result['fragment_transfer']['connections'][0]['cut']['port'])
        self.assertEqual(2,result['fragment_transfer']['caps'][0]['port']);self.assertEqual(before,raw)

    def test_update_from_a_separate_library_process_survives_a_stale_parent_commit(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'personal.json';store=LibraryStore(path);initial=store.commit(empty_library(),None)
            child_entry=self.entry(name='child');parent_entry=self.entry(name='parent')
            code="import sys,json;from czy_workbench.molecular_fragment_library import LibraryStore,put_entry;s=LibraryStore(sys.argv[1]);v=s.load();r=s.commit(put_entry(v['library'],json.load(sys.stdin)),v['version']);print(json.dumps({'version':r['version']}))"
            child=subprocess.run([sys.executable,'-B','-c',code,str(path)],input=json.dumps(child_entry),text=True,capture_output=True,timeout=30,start_new_session=True)
            self.assertEqual(0,child.returncode,child.stderr);before=path.read_bytes()
            with self.assertRaises(ValueError):store.commit(self.library(parent_entry),initial['version'])
            self.assertEqual(before,path.read_bytes());fresh=store.load()
            self.assertEqual(json.loads(child.stdout)['version'],fresh['version'])
            store.commit(put_entry(fresh['library'],parent_entry),fresh['version'])
            self.assertEqual(['child','parent'],[r['name'] for r in store.load()['library']['fragments']])

    def test_stale_independent_clients_cannot_drop_another_clients_update(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'personal.json';a=LibraryStore(path);b=LibraryStore(path);sa=a.load();sb=b.load()
            saved=a.commit(self.library(self.entry(name='first')),sa['version']);before=path.read_bytes()
            with self.assertRaisesRegex(ValueError,'另一窗口修改'):b.commit(self.library(self.entry(name='second')),sb['version'])
            self.assertEqual(before,path.read_bytes());fresh=b.load();merged=put_entry(fresh['library'],self.entry(name='second'))
            b.commit(merged,fresh['version']);self.assertEqual(['first','second'],[r['name'] for r in a.load()['library']['fragments']])

    def test_other_process_lock_refuses_save_and_leaves_existing_file_exact(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'personal.json';store=LibraryStore(path);saved=store.commit(self.library(self.entry()),None);before=path.read_bytes()
            code="from PySide6.QtCore import QLockFile;import sys;l=QLockFile(sys.argv[1]);l.setStaleLockTime(0);assert l.tryLock(0);print('READY',flush=True);sys.stdin.readline();l.unlock()"
            child=subprocess.Popen([sys.executable,'-B','-c',code,str(path)+'.lock'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,start_new_session=True)
            try:
                self.assertEqual('READY',child.stdout.readline().strip())
                with self.assertRaisesRegex(ValueError,'另一窗口保存'):store.commit(self.library(self.entry(name='next')),saved['version'])
                self.assertEqual(before,path.read_bytes())
            finally:
                stdout,stderr=child.communicate('\n',timeout=10)
            self.assertEqual(0,child.returncode,stderr);self.assertFalse(Path(str(path)+'.lock').exists())
            store.commit(self.library(self.entry(name='next')),saved['version'])

    def test_invalid_chemical_or_private_payload_is_rejected_before_file_creation_or_revision(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'not-created'/'personal.json';store=LibraryStore(path)
            for mutation in [lambda p:p['source'].update(private_path='/private'),
                             lambda p:p['source']['atoms'][0]['properties'].update(isotope=999),
                             lambda p:p['source']['bonds'][0].update(kind='dative'),
                             lambda p:p['source']['atoms'][1]['properties'].update(aromatic=True),
                             lambda p:p['source']['atoms'][1].update(implicit_hydrogens=20)]:
                entry=self.entry();mutation(entry['packet'])
                with self.assertRaises(ValueError):store.commit(self.library(entry),None)
                self.assertFalse(path.parent.exists())
            bad=self.entry();bad['packet']=copied(self.source)['packet']
            with self.assertRaises(ValueError):store.commit(dict(empty_library(),fragments=[bad]),None)
            self.assertFalse(path.parent.exists())

    def test_invalid_existing_json_unknown_fields_and_oversize_never_get_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'personal.json';store=LibraryStore(path)
            for contents in [b'not json',b'{"x":NaN}',json.dumps(dict(empty_library(),private_path='/private')).encode(),b' '*(16*1024*1024+1)]:
                path.write_bytes(contents)
                with self.assertRaises(ValueError):store.load()
                with self.assertRaises(ValueError):store.commit(self.library(self.entry()),None)
                self.assertEqual(contents,path.read_bytes())
            original=Path(directory)/'original.json';original.write_bytes(b'original bytes');path.unlink();path.symlink_to(original)
            with self.assertRaises(ValueError):store.load()
            with self.assertRaises(ValueError):store.commit(self.library(self.entry()),None)
            self.assertTrue(path.is_symlink());self.assertEqual(b'original bytes',original.read_bytes())

    def test_gui_module_import_requires_neither_rdkit_nor_a_qt_application(self):
        code="import sys;from czy_workbench.molecular_fragment_library import empty_library;assert empty_library()['fragments']==[];assert 'rdkit' not in sys.modules;assert 'PySide6.QtWidgets' not in sys.modules"
        run=subprocess.run([sys.executable,'-B','-c',code],capture_output=True,text=True,timeout=20,start_new_session=True)
        self.assertEqual(0,run.returncode,run.stderr)

    def test_direct_current_selection_capture_returns_only_selected_packet_and_identity_map(self):
        source=core.chemical_request('from_smiles',smiles='[13CH3]O');source['coordinate_provenance']={'source':'/private/unselected-parent.mol'}
        before=copy.deepcopy(source)
        result=core.chemical_request('model_fragment',**source_request(source),action='capture_selection',selected_ids=[source['atom_ids'][1]])
        self.assertEqual({'O','H'},{a['element'] for a in result['packet']['source']['atoms']})
        self.assertEqual(2,len(result['source_id_map']));self.assertNotIn(source['atom_ids'][0],result['source_id_map'])
        self.assertEqual('a0',result['source_id_map'][source['atom_ids'][1]])
        self.assertNotIn('/private',json.dumps(result['packet']));self.assertEqual(before,source)

    def test_leading_hydrogen_removal_binds_original_activity_to_the_same_nucleus(self):
        source=core.chemical_request('edit_graph',atoms=[dict(element=e,charge=0,x=x,y=0.,z=0.,properties=dict(isotope=13 if e=='C' else 0))
            for e,x in [('H',0.),('C',1.09),('O',2.52)]],bonds=[dict(a=1,b=2,kind='covalent',order='1'),dict(a=2,b=3,kind='covalent',order='1')],add_hydrogens=True)
        for i,a in enumerate(source['atoms']):a['name']='original-'+str(i)
        raw=capture(copied(source)['packet'])['packet'];snapshot=copy.deepcopy(raw)
        derived=capture(raw,source_hydrogen_ids=['a0'])
        self.assertEqual('a0',derived['source_id_map']['a1']);self.assertEqual('a1',derived['source_id_map']['a2']);self.assertNotIn('a0',derived['source_id_map'])
        target=core.chemical_request('from_smiles',smiles='C')
        result=graft(target,raw,[connect(0,hydrogen(target),1.54)],source_hydrogen_ids=['a0'])
        mapping=result['coordinate_provenance']['original_id_map'];self.assertNotIn('a0',mapping)
        index=result['atom_ids'].index(mapping['a1']);oxygen=result['atom_ids'].index(mapping['a2'])
        self.assertEqual('C',result['atoms'][index]['element']);self.assertEqual(13,result['isotope_numbers'][index]);self.assertEqual('original-1',result['atoms'][index]['name'])
        self.assertEqual('O',result['atoms'][oxygen]['element']);self.assertEqual('original-2',result['atoms'][oxygen]['name'])
        read=independent_ring_readback(result,'C[13CH2]O');self.assertEqual(read['reference'],read['actual']);self.assertEqual(snapshot,raw)


if __name__=='__main__':unittest.main()
