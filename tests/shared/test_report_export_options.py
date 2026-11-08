# Shared service regression migrated from CZY_AIDD/tests/test_report_export_options.py; source data fixtures remain isolated.
"""Edition selection and actual plaintext/selective payload boundaries."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from test_result_report import report, decrypt, metadata, Image, InvalidTag


class ReportExportOptionsTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)/'source';self.root.mkdir();self.output=self.root.parent/'report'
        Image.new('RGB',(20,20),'red').save(self.root/'SASA.png')
        (self.root/'SASA.csv').write_text('SECRET-CSV-CANARY\n0,1\n')
        (self.root/'raw.xtc').write_bytes(b'RAW-TRAJECTORY-CANARY')
        (self.root/'steps.txt').write_text('OPERATION-CANARY')
        (self.root/'replay.gif').write_bytes(b'OPERATION-REPLAY-FIXTURE')
        self.spec=dict(title='Software fixture',notice='SUMMARY-CANARY',interpretation='INTERPRETATION-CANARY',academic_notes='ACADEMIC-NOTE-CANARY',
            cards=[dict(title='SASA',path='SASA.png',caption='CAPTION-CANARY',links=[['CSV','SASA.csv']]),dict(category='操作回放',title='软件窗口操作回放',path='replay.gif')],
            resources=[dict(title='原始数据',links=[['原始轨迹','raw.xtc']])],operations=[['操作步骤','steps.txt']],protection=dict(mode='selective_v2',analysis_text=True))
        self.before={p.name:p.read_bytes() for p in self.root.iterdir()}
    def tearDown(self):
        self.assertEqual(self.before,{p.name:p.read_bytes() for p in self.root.iterdir()});self.temp.cleanup()
    def public_spec(self):
        spec=copy.deepcopy(self.spec);spec['protection']['analysis_text']=False
        for c in spec['cards']:c.update(protect_media=False,protect_links=False)
        return spec

    def test_each_edition_and_both_plaintext_ignore_stale_password_choices(self):
        for editions in [['academic'],['presentation'],['academic','presentation']]:
            with self.subTest(editions=editions):
                out=self.output.with_name('report-'+str(len(editions))+editions[0]);spec=copy.deepcopy(self.spec)
                spec['export_options']=dict(editions=editions,encrypt=False)
                result=report.generate(self.root,out,spec,None);self.assertFalse(result['encrypted'])
                self.assertEqual([e['edition'] for e in result['editions']],editions)
                self.assertEqual({p.name for p in out.iterdir() if p.is_dir()},set(editions))
                self.assertFalse(list(out.rglob('open.html')));self.assertFalse(list(out.rglob('chunk-*.js')))
                for edition in editions:
                    folder=out/edition;text=(folder/'index.html').read_text()
                    self.assertNotIn('type="password"',text);self.assertNotIn('unlock-groups',text)
                    for canary in ['SUMMARY-CANARY','INTERPRETATION-CANARY','CAPTION-CANARY']:self.assertIn(canary,text)
                    if edition=='academic':self.assertIn('ACADEMIC-NOTE-CANARY',text)
                    else:self.assertNotIn('OPERATION-CANARY',text);self.assertNotIn('软件窗口操作回放',text)
                    for name in ['SASA.png','SASA.csv','raw.xtc']:
                        self.assertTrue(any(p.read_bytes()==self.before[name] for p in (folder/'files').rglob('*') if p.is_file()),name)
                owner=json.loads(Path(result['owner_receipt']).read_text());self.assertIsNone(owner['encryption']);self.assertEqual(owner['protection_mode'],'none')

    def test_only_one_csv_requires_only_attachment_password(self):
        spec=self.public_spec();spec['protection']['files']={'SASA.csv':True};password='Only-selected-data-password'
        result=report.generate(self.root,self.output,spec,{'links':password,'analysis':'','media':''},editions=['academic'],encrypt=True)
        wrappers=list((self.output/'academic').rglob('open.html'));self.assertEqual(len(wrappers),1)
        self.assertEqual(metadata(wrappers[0])['password_group'],'links');self.assertEqual(decrypt(wrappers[0],password),self.before['SASA.csv'])
        with self.assertRaises(InvalidTag):decrypt(wrappers[0],'wrong-password')
        self.assertTrue(result['encrypted'])
        for path in (self.output/'academic').rglob('*'):
            if path.is_file():self.assertNotIn(b'SECRET-CSV-CANARY',path.read_bytes());self.assertNotIn(password.encode(),path.read_bytes())

    def test_resources_and_operations_can_be_protected_individually(self):
        spec=self.public_spec();spec['protection']['files']={'raw.xtc':True,'steps.txt':True}
        report.generate(self.root,self.output,spec,{'links':'Data-only-password-2026'},editions=['academic'],encrypt=True)
        wrappers=list((self.output/'academic').rglob('open.html'));self.assertEqual(len(wrappers),2)
        self.assertEqual({decrypt(p,'Data-only-password-2026') for p in wrappers},{self.before['raw.xtc'],self.before['steps.txt']})

    def test_protected_preview_cannot_escape_via_public_resource_alias(self):
        spec=self.public_spec();spec['cards'][0].update(protect_media=True,protect_links=True)
        (self.root/'alias.png').symlink_to(self.root/'SASA.png')
        spec['resources'][0]['links'].append(['另一个原图链接','alias.png'])
        try:
            with self.assertRaisesRegex(ValueError,'原文件'):report.generate(self.root,self.output,spec,{'media':'Media-password-2026','links':'Links-password-2026'},encrypt=True)
            self.assertFalse(self.output.exists())
        finally:(self.root/'alias.png').unlink()

    def test_presentation_does_not_require_password_for_excluded_replay(self):
        spec=self.public_spec();spec['cards'][1].update(protect_media=True,protect_links=True)
        result=report.generate(self.root,self.output,spec,{},editions=['presentation'],encrypt=True)
        self.assertFalse(result['encrypted']);self.assertFalse(list(self.output.rglob('open.html')))

    def test_invalid_editions_and_public_original_override_fail_before_output(self):
        for editions in [[],['wrong'],['academic','academic']]:
            with self.assertRaises(ValueError):report.generate(self.root,self.output,self.spec,None,editions=editions,encrypt=False)
        spec=self.public_spec();spec['cards'][0].update(protect_media=True,protect_links=True);spec['protection']['files']={'SASA.png':False}
        with self.assertRaisesRegex(ValueError,'原文件'):report.generate(self.root,self.output,spec,{},encrypt=True)
        self.assertFalse(self.output.exists())

    def test_three_modalities_use_same_plaintext_export_contract(self):
        for modality in ['small_molecule','peptide','antibody']:
            with self.subTest(modality=modality):
                spec=self.public_spec();spec['title']=modality+' software fixture'
                output=self.output.with_name(modality)
                result=report.generate(self.root,output,spec,None,editions=['academic'],encrypt=False)
                self.assertEqual([entry['edition'] for entry in result['editions']],['academic'])
                self.assertFalse(result['encrypted']);self.assertIn(modality,(output/'academic/index.html').read_text())


if __name__=='__main__':unittest.main()
