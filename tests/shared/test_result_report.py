# Shared service regression migrated from CZY_AIDD/tests/test_result_report.py; source data fixtures remain isolated.
"""Actual attachment decryption, portable galleries and rejection boundaries."""
import base64
import importlib.util
import json
from pathlib import Path
import re
import tempfile
import unittest
import hashlib
from html.parser import HTMLParser
try:
    from cryptography.hazmat.primitives.ciphers.aead import AESGCM
    from cryptography.exceptions import InvalidTag
    from PIL import Image
    REPORT_DEPS=True
except ImportError:REPORT_DEPS=False

SERVICE=Path(__file__).resolve().parents[2]/'czy_science/services/result_report.py'
sp=importlib.util.spec_from_file_location('report_under_test',SERVICE)
report=importlib.util.module_from_spec(sp);sp.loader.exec_module(report)
PASSWORD='Report-test-very-long-2026'


class Links(HTMLParser):
    def __init__(self):super().__init__();self.links=[];self.assets=[]
    def handle_starttag(self,tag,attrs):
        attrs=dict(attrs)
        if tag=='a':self.links.append(attrs)
        if tag in ('img','video','script','link'):
            for k in ('src','href','poster'):
                if k in attrs:self.assets.append(attrs[k])


def metadata(wrapper):
    text=Path(wrapper).read_text()
    return json.loads(re.search(r"const M=(.*?);\n",text).group(1))


def decrypt(wrapper,password=PASSWORD):
    m=metadata(wrapper);decode=base64.b64decode
    key=hashlib.pbkdf2_hmac('sha256',password.encode(),decode(m['salt']),m['iterations'],32)
    aes=AESGCM(key);prefix=decode(m['prefix']);aad=decode(m['aad'])
    assert aes.decrypt(prefix+b'\0\0\0\0',decode(m['token']),aad+b'|0')==b'CZY attachment'
    result=[]
    for i in range(1,m['count']+1):
        data=(Path(wrapper).parent/('chunk-%06d.js'%i)).read_text()
        chunk=json.loads(data.split(',',1)[1].rsplit(')',1)[0])
        result.append(aes.decrypt(prefix+i.to_bytes(4,'big'),decode(chunk),aad+b'|'+str(i).encode()))
    return b''.join(result)


@unittest.skipUnless(REPORT_DEPS,'Install the reports dependency group')
class ReportTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.base=Path(self.temp.name);self.root=self.base/'unrelated_receptor';self.root.mkdir()
        Image.new('RGB',(80,50),'#204566').save(self.root/'rmsd.png')
        (self.root/'rmsd.csv').write_text('time_ps,rmsd_nm\n0,0.1\n1,0.2\n')
        (self.root/'steps.txt').write_text('local operating steps')
        (self.root/'replay.mp4').write_bytes(b'not_a_scientific_video_fixture')
        self.spec=dict(title='Other receptor <&> "test"',subtitle='A separate project',notice='1 frame; no entropy',
           interpretation='Scientific units retained',academic_notes='local instructions',operations=[['软件操作步骤','steps.txt']],resources=[],
           cards=[dict(category='MD 曲线',title='RMSD',path='rmsd.png',caption='<script>bad()</script>',links=[['CSV','rmsd.csv']]),
                  dict(category='操作回放',title='软件窗口操作回放',path='replay.mp4',caption='operations',links=[])])
    def tearDown(self):self.temp.cleanup()
    def build(self):return report.generate(self.root,self.base/'report',self.spec,PASSWORD)

    def test_generic_two_editions_filter_and_all_local_links(self):
        r=self.build();self.assertEqual([x['cards'] for x in r['editions']],[2,1])
        for edition in ['academic','presentation']:
            path=self.base/'report'/edition/'index.html';text=path.read_text();parser=Links();parser.feed(text)
            for link in parser.links:
                url=link['href']
                if not url.startswith('#'):
                    self.assertTrue(url.startswith('attachments/'));self.assertTrue((path.parent/url).is_file())
            for src in parser.assets:self.assertTrue((path.parent/src).is_file(),src)
            self.assertIn('&lt;script&gt;',text);self.assertNotIn('<script>bad()',text)
            self.assertNotIn(PASSWORD,text)
        demo=(self.base/'report/presentation/index.html').read_text()
        for removed in ['软件操作步骤','文件清单','软件窗口操作回放','完整性检查','SHA256','本机双击','project_config.json']:
            self.assertNotIn(removed,demo)
        self.assertIn('关键提示',demo);self.assertIn('1 frame; no entropy',demo)
        self.assertFalse(any(p.read_bytes()==b'not_a_scientific_video_fixture' for p in (self.base/'report/presentation').rglob('*') if p.is_file()))
        self.assertIn('软件窗口操作回放',(self.base/'report/academic/index.html').read_text())
        owner=Path(r['owner_receipt']);self.assertNotIn(str(self.root),(self.base/'report/presentation/index.html').read_text());self.assertNotIn(PASSWORD,owner.read_text())
        self.assertNotEqual(owner.parent,self.base/'report')

    def test_actual_encryption_dedup_authentication_multichunk(self):
        out=self.base/'store';out.mkdir();payload=b'private raw scientific attachment\x00'*70000
        source=self.root/'large.bin';source.write_bytes(payload)
        store=report.AttachmentStore(out,PASSWORD);url=store.add(source)
        self.assertEqual(store.add(source),url);self.assertEqual(decrypt(out/url),payload)
        with self.assertRaises(InvalidTag):decrypt(out/url,'incorrect-password')
        m=metadata(out/url);self.assertGreater(m['count'],1)
        p=(out/url).parent/'chunk-000001.js';text=p.read_text();value=json.loads(text.split(',',1)[1].rsplit(')',1)[0]);raw=bytearray(base64.b64decode(value));raw[0]^=1;p.write_text('CZYChunk(1,'+json.dumps(base64.b64encode(raw).decode())+');')
        with self.assertRaises(InvalidTag):decrypt(out/url)

    def test_no_plaintext_download_originals_or_password(self):
        self.build();files=[p for p in (self.base/'report').rglob('*') if p.is_file()]
        for p in files:
            self.assertNotIn(PASSWORD.encode(),p.read_bytes())
            if 'previews' not in p.parts:self.assertNotEqual(p.read_bytes(),(self.root/'rmsd.csv').read_bytes())
        originals=list((self.base/'report').rglob('*.csv'));self.assertEqual(originals,[])

    def test_reject_escape_symlink_short_password_and_overwrite(self):
        s=dict(self.spec);s['cards']=[dict(category='x',title='x',path='../escape.png')]
        with self.assertRaises(ValueError):report.validate_spec(self.root,s)
        (self.base/'outside.png').write_bytes((self.root/'rmsd.png').read_bytes());(self.root/'escape.png').symlink_to(self.base/'outside.png');s['cards'][0]['path']='escape.png'
        with self.assertRaises(ValueError):report.validate_spec(self.root,s)
        with self.assertRaises(ValueError):report.generate(self.root,self.base/'report',self.spec,'short')
        self.build()
        with self.assertRaises(ValueError):self.build()

    def test_missing_file_failure_publishes_no_report(self):
        (self.root/'rmsd.csv').unlink()
        with self.assertRaises(FileNotFoundError):self.build()
        self.assertFalse((self.base/'report').exists())

    def test_reusable_template_and_directory_discovery(self):
        (self.root/'replay.mp4').unlink()
        spec=report.discover(self.root);self.assertEqual(len(spec['cards']),1);self.assertEqual(spec['cards'][0]['links'],[('CSV','rmsd.csv')])
        report.write_json(self.root/'report_spec.json',self.spec)
        (self.root/'replay.mp4').write_bytes(b'fixture')
        self.assertEqual(report.discover(self.root)['title'],self.spec['title'])


if __name__=='__main__':unittest.main()


class TextRunReportContract(unittest.TestCase):
    def test_run_evidence_can_export_without_inventing_a_figure(self):
        import sys
        root=Path(__file__).resolve().parents[2]
        if str(root) not in sys.path:sys.path.insert(0,str(root))
        from czy_workbench import core
        with tempfile.TemporaryDirectory() as d:
            project=Path(d)/'project';project.mkdir()
            rec=core.new_run(project/'workbench_runs','engineering_fixture',sys.executable,[])
            core.finish_record(rec,0)
            spec=report.discover(project)
            self.assertEqual(spec['cards'],[])
            self.assertTrue(spec['resources'])
            result=report.generate(project,Path(d)/'text_report',spec,editions=['academic'],encrypt=False)
            self.assertEqual(result['status'],'complete')
            self.assertIn('Recorded execution facts',(Path(result['directory'])/'academic/index.html').read_text())
