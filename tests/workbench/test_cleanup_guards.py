"""Deletion operates only on new temporary fixtures and an explicitly pinned manifest."""
import contextlib,hashlib,importlib.util,io,json,os,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[2];path=ROOT/'packaging/maintenance/apply_cleanup.py';spec=importlib.util.spec_from_file_location('cleanup_guard_subject',path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
class CleanupGuards(unittest.TestCase):
    def fixture(self,root):
        folder=root/'runtime/workbench-mamba/pkgs';folder.mkdir(parents=True);f=folder/'cached.bin';f.write_bytes(b'Own temporary recreatable fixture\n');sentinel=root/'scientific-original.dat';sentinel.write_bytes(b'keep\n');os.link(f,root/'installed-hardlink.bin');s=f.lstat();row=dict(path=str(f.relative_to(root)),candidate=str(folder.relative_to(root)),device=s.st_dev,inode=s.st_ino,links=s.st_nlink,size=s.st_size,blocks=s.st_blocks*512,mtime_ns=s.st_mtime_ns,mode=s.st_mode,type='file',sha256=hashlib.sha256(f.read_bytes()).hexdigest());plan=dict(root=str(root),groups=[dict(path=str(folder.relative_to(root)),blocked=False,estimated_reclaimable_bytes=0)],files=[row],loader_errors=[],backlinks=[],active_dependencies=[],preserved_build_metadata=[]);p=root/'plan.json';p.write_text(json.dumps(plan));return p,f,sentinel
    def invoke(self,root,plan,*,apply=False,digest=None):
        digest=digest or hashlib.sha256(plan.read_bytes()).hexdigest();argv=['cleanup',str(plan),'--approved-sha256',digest]+(['--apply'] if apply else [])
        with patch.object(module,'ROOT',root),patch.object(sys,'argv',argv),contextlib.redirect_stdout(io.StringIO()):return module.main()
    def test_preview_changes_no_file_or_hardlink(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);plan,file,sentinel=self.fixture(root);before=file.read_bytes();self.invoke(root,plan);self.assertEqual(file.read_bytes(),before);self.assertEqual(file.stat().st_nlink,2);self.assertEqual(sentinel.read_bytes(),b'keep\n')
    def test_wrong_approved_hash_refuses_before_any_deletion(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);plan,file,sentinel=self.fixture(root)
            with self.assertRaises(SystemExit):self.invoke(root,plan,apply=True,digest='0'*64)
            self.assertTrue(file.exists());self.assertTrue(sentinel.exists())
    def test_modified_content_refuses_and_keeps_originals(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);plan,file,sentinel=self.fixture(root);file.write_bytes(b'changed')
            with self.assertRaises(AssertionError):self.invoke(root,plan,apply=True)
            self.assertTrue(file.exists());self.assertTrue(sentinel.exists())
    def test_extra_file_after_approval_refuses_entire_cleanup(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);plan,file,sentinel=self.fixture(root);(file.parent/'new-science-input.xyz').write_text('unapproved')
            with self.assertRaises(AssertionError):self.invoke(root,plan,apply=True)
            self.assertTrue(file.exists())
    def test_apply_unlinks_only_cache_and_preserves_installed_hardlink_and_sentinel(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);plan,file,sentinel=self.fixture(root);before=file.read_bytes();self.invoke(root,plan,apply=True);self.assertFalse(file.exists());self.assertEqual((root/'installed-hardlink.bin').read_bytes(),before);self.assertEqual(sentinel.read_bytes(),b'keep\n');self.assertEqual(json.loads((root/'applied.json').read_text())['status'],'removed_approved_recreatable_files')
    def test_installed_target_symlink_is_rejected_as_cleanup_root(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);plan,file,sentinel=self.fixture(root);folder=file.parent;renamed=folder.with_name('installed');folder.rename(renamed);folder.symlink_to(renamed,target_is_directory=True)
            with self.assertRaises(AssertionError):self.invoke(root,plan,apply=True)
            self.assertTrue((renamed/file.name).exists())
if __name__=='__main__':unittest.main()
