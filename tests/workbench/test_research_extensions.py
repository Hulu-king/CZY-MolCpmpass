"""Scientific-option boundaries, spectral measure and immutable field custody."""
import copy,hashlib,json,sys,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
import numpy as np
from czy_workbench.electronic_options import normalize_options,normalize_scan,scan_schedule,validate_scan_constraints
from czy_workbench.molecular_quantum import build_input,snapshot_quantum_output
from czy_workbench.molecular_fields import checked_field_path
from czy_workbench.molecular_spectra import absorption_curve

class ResearchExtensions(unittest.TestCase):
    def test_invalid_dielectric_cannot_silently_become_vacuum(self):
        for solvent in [dict(model='unknown'),dict(model='IEF-PCM',epsilon=float('nan')),dict(model='IEF-PCM',epsilon=.9),dict(model='IEF-PCM',epsilon=2,optical_epsilon=3),dict(model='IEF-PCM',surface_order=4)]:
            with self.subTest(solvent=solvent),self.assertRaises(ValueError):normalize_options(dict(solvent=solvent),2)

    def test_closed_shell_response_requirement_and_state_bounds(self):
        for request in [dict(task='excited',multiplicity=2),dict(excited=dict(states=0)),dict(excited=dict(states=True)),dict(excited=dict(method='TD',spin='arbitrary'))]:
            with self.subTest(request=request),self.assertRaises(ValueError):normalize_options(request,2)

    def test_field_identifiers_and_resource_bounds(self):
        for fields in [dict(kinds=['../cube']),dict(kinds=[{}]),dict(kinds=['density','density']),dict(kinds=['orbital']),dict(orbital_indices=[True]),dict(grid=1000),dict(margin_bohr=float('inf')),dict(spin='gamma')]:
            with self.subTest(fields=fields),self.assertRaises(ValueError):normalize_options(dict(fields=fields),2)

    def test_scan_requires_valid_physical_coordinate_and_distinct_endpoints(self):
        base=dict(kind='B',atom_indices=[0,1],start=.7,stop=.9,points=3)
        for change in [dict(atom_indices=[0,2]),dict(atom_indices=[0,0]),dict(start=-1),dict(stop=.7),dict(points=True),dict(points=82)]:
            with self.subTest(change=change),self.assertRaises(ValueError):normalize_options(dict(task='scan',scan=dict(base,**change)),2)

    def test_scan_does_not_launch_implicit_bulk_volume_jobs(self):
        with self.assertRaisesRegex(ValueError,'批量'):normalize_options(dict(task='scan',scan=dict(kind='B',atom_indices=[0,1],start=.7,stop=.9),fields=dict(kinds=['density'])),2)

    def test_multidimensional_scan_visits_every_grid_node_with_only_adjacent_steps(self):
        axes=[dict(kind='B',atom_indices=[0,1],start=.9,stop=1.,points=3),dict(kind='A',atom_indices=[1,0,2],start=100.,stop=110.,points=2),dict(kind='D',atom_indices=[0,1,2,3],start=-30.,stop=30.,points=2)]
        for dimensions,total in [(1,3),(2,6),(3,12)]:
            scan=normalize_scan(dict(axes=axes[:dimensions]),4);schedule=scan_schedule(scan)
            self.assertEqual(total,len(schedule));self.assertEqual(total,len({tuple(row['grid_indices']) for row in schedule}))
            for a,b in zip(schedule,schedule[1:]):self.assertEqual(1,sum(abs(x-y) for x,y in zip(a['grid_indices'],b['grid_indices'])))
            self.assertEqual([.9,100.,-30.][:dimensions],schedule[0]['axis_values'])

    def test_scan_unknown_dimensions_duplicates_and_total_resource_bound_refuse(self):
        axis=dict(kind='B',atom_indices=[0,1],start=.7,stop=.9,points=3)
        invalid=[dict(axis,axes=[axis]),dict(axis,undocumented=True),dict(axes=[]),dict(axes=[axis,dict(axis,atom_indices=[1,0])]),dict(axes=[dict(axis,points=10),dict(kind='B',atom_indices=[1,2],start=.9,stop=1.,points=9)]),dict(axis,path='shortest')]
        for raw in invalid:
            with self.subTest(raw=raw),self.assertRaises(ValueError):normalize_scan(raw,3)

    def test_dihedral_shortest_scan_retains_continuous_plot_and_wrapped_constraint_values(self):
        axis=dict(kind='D',atom_indices=[0,1,2,3],start=170.,stop=-170.,points=3,path='shortest')
        schedule=scan_schedule(normalize_scan(axis,4))
        self.assertEqual([170.,180.,190.],[row['axis_values'][0] for row in schedule])
        self.assertEqual([170.,-180.,-170.],[row['targets'][0] for row in schedule])
        linear=scan_schedule(normalize_scan(dict(axis,path='linear'),4))
        self.assertEqual([170.,0.,-170.],[row['axis_values'][0] for row in linear])
        with self.assertRaises(ValueError):normalize_scan(dict(axis,start=-180.,stop=180.),4)

    def test_scan_shared_fixed_and_frozen_conflicts_fail_before_engine_admission(self):
        axis=normalize_scan(dict(kind='B',atom_indices=[0,1],start=.7,stop=.9,points=2),2)
        with self.assertRaisesRegex(ValueError,'重复约束'):validate_scan_constraints(axis,[dict(kind='B',atom_indices=[1,0],target=.74)],[],2)
        with self.assertRaisesRegex(ValueError,'全部原子均已冻结'):validate_scan_constraints(axis,[],[0,1],2)
        atoms=[dict(element='H',x=0.,y=0.,z=0.),dict(element='H',x=0.,y=0.,z=.74)]
        with self.assertRaisesRegex(ValueError,'全部原子均已冻结'):build_input(atoms,dict(engine='pyscf',task='scan',charge=0,multiplicity=1,method='HF',basis='sto-3g',scan=axis),[0,1])

    def test_other_engines_cannot_silently_ignore_open_route_options(self):
        atoms=[dict(element='H',x=0,y=0,z=0),dict(element='H',x=0,y=0,z=.74)]
        for engine in ['gaussian','orca','cp2k']:
            for extra in [dict(solvent=dict(model='IEF-PCM')),dict(fields=dict(kinds=['density'])),dict(task='excited')]:
                with self.subTest(engine=engine,extra=extra),self.assertRaises(ValueError):build_input(atoms,dict(dict(engine=engine,task='sp',charge=0,multiplicity=1,method='HF',basis='sto-3g'),**extra))

    def test_spectral_density_integral_is_preserved_under_energy_wavelength_change(self):
        states=[dict(energy_ev=3.,oscillator_strength_length=.4),dict(energy_ev=5.,oscillator_strength_length=.7)]
        before=copy.deepcopy(states)
        for axis in ['eV','nm']:
            x,y=absorption_curve(states,.2,axis,points=12000)
            self.assertTrue(np.all(np.diff(x)>0));self.assertAlmostEqual(1.1,float(np.trapezoid(y,x)),places=5)
        self.assertEqual(before,states)

    def test_broadening_changes_shape_without_changing_integrated_strength(self):
        states=[dict(energy_ev=4.,oscillator_strength_length=1.)]
        narrow=absorption_curve(states,.1);wide=absorption_curve(states,.4)
        self.assertGreater(max(narrow[1]),max(wide[1]));self.assertAlmostEqual(float(np.trapezoid(narrow[1],narrow[0])),float(np.trapezoid(wide[1],wide[0])),places=6)

    def fixture(self,root):
        source=root/'electronic_result.json';source.write_text('{"fixture":true}')
        cube=root/'density.cube';cube.write_bytes(b'Immutable field fixture\n')
        field=dict(path=cube.name,sha256=hashlib.sha256(cube.read_bytes()).hexdigest())
        return dict(engine='PySCF',source=str(source),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),fields=[field]),cube

    def test_field_snapshot_survives_original_changes_and_detects_snapshot_changes(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);result,cube=self.fixture(root);proof=snapshot_quantum_output(result,root/'snapshots');result['source_proof']=proof
            cube.write_text('Changed original fixture');path,text=checked_field_path(result,result['fields'][0]);self.assertIn('Immutable',text)
            path.write_text('Changed copied fixture')
            with self.assertRaisesRegex(ValueError,'不一致'):checked_field_path(result,result['fields'][0])

    def test_missing_cube_keeps_result_but_records_unavailable_artifact(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);result,cube=self.fixture(root);cube.unlink();proof=snapshot_quantum_output(result,root/'snapshots')
            self.assertEqual(['density.cube'],proof['unavailable_fields']);self.assertEqual([],proof['field_artifacts'])

    def test_changed_cube_cannot_be_snapshotted_as_the_original_calculation(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);result,cube=self.fixture(root);cube.write_text('changed fixture')
            with self.assertRaisesRegex(ValueError,'变化'):snapshot_quantum_output(result,root/'snapshots')

    def test_field_paths_cannot_escape_source_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);result,_=self.fixture(root)
            for name in ['../outside.cube','/tmp/outside.cube','subdir/density.cube','manifest.json']:
                result['fields'][0]['path']=name
                with self.subTest(name=name),self.assertRaises(ValueError):snapshot_quantum_output(result,root/'snapshots')

if __name__=='__main__':unittest.main()
