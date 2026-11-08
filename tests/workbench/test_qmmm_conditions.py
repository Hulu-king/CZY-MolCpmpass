import unittest
from czy_workbench.core import qm_mdp
class QMMMConditions(unittest.TestCase):
    def test_fixed_volume_nvt_and_nve_preserve_supplied_parameters(self):
        for thermostat in ['no','v-rescale','nose-hoover']:
            text='integrator = md\npcoupl = no\ntcoupl = '+thermostat+'\ndt = 0.001\n';result=qm_mdp(text,'QMatoms','0','1','PBE');self.assertIn('tcoupl = '+thermostat,result);self.assertIn('dt = 0.001',result)
    def test_pressure_coupling_refused_before_creating_a_job(self):
        for barostat in ['berendsen','C-rescale','Parrinello-Rahman','MTTK']:
            with self.subTest(barostat=barostat),self.assertRaisesRegex(ValueError,'virial'):qm_mdp('PCOUPL = '+barostat+' ; comment\n','QM',0,1,'PBE')
    def test_active_double_topology_and_expanded_fep_refused(self):
        for flag in ['yes','expanded']:
            with self.assertRaisesRegex(ValueError,'B 态'):qm_mdp('free_energy = '+flag+'\n','QM',0,1,'PBE')
    def test_duplicate_aliases_not_silently_overridden(self):
        with self.assertRaisesRegex(ValueError,'重复'):qm_mdp('pcoupl = no\nPCOUPL = berendsen\n','QM',0,1,'PBE')
    def test_generated_qm_values_replace_hyphen_underscore_aliases(self):
        result=qm_mdp('QMMM_CP2K_QMCHARGE = 99\n; qmmm-cp2k-qmcharge = 8\n','QM',-1,2,'INPUT');self.assertNotIn('99',result);self.assertIn('qmmm-cp2k-qmcharge = -1',result);self.assertIn('; qmmm-cp2k-qmcharge = 8',result)
    def test_electronic_state_does_not_truncate_float_or_accept_bool(self):
        for charge,multiplicity in [(1.1,1),(True,1),(0,1.5),(0,False),(0,'1.0')]:
            with self.assertRaises(ValueError):qm_mdp('','QM',charge,multiplicity,'PBE')
    def test_comment_text_does_not_activate_coupling_or_fep(self):
        text='; pcoupl=berendsen\n; free_energy=yes\npcoupl=no ; not active\n';self.assertIn('; pcoupl=berendsen',qm_mdp(text,'QM',0,1,'PBE'))
if __name__=='__main__':unittest.main()
