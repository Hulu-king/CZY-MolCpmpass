import unittest
from czy_workbench.mdp_parameters import parse,merge,render

class MdpParameters(unittest.TestCase):
    fields={'md':['integrator','dt','refcoord_scaling']}
    def test_imported_research_options_survive(self):
        original='integrator = md\ndt = 0.001\nDispCorr = EnerPres\nepsilon-surface = 0\nld-seed = 28183\npull-coord1-k = 500\n'
        self.assertEqual(parse(render('md',parse(original),self.fields)),parse(original))
    def test_aliases_override_in_place(self):
        self.assertEqual(merge({'refcoord_scaling':'com','dt':'.002'},{'REFCOORD-SCALING':'all','DT':'.001'}),{'refcoord_scaling':'all','dt':'.001'})
    def test_comments_and_empty_values(self):
        self.assertEqual(parse('; head\ndefine = ; comment\ndt = .001 ; ps'),{'define':'','dt':'.001'})
        self.assertNotIn('define',render('md',{'define':'','dt':'.001'},self.fields))
    def test_repeated_keys_are_not_silently_accepted(self):
        for text in ('dt=.001\nDT=.002','refcoord_scaling=com\nrefcoord-scaling=all'):
            with self.assertRaises(ValueError):parse(text)
    def test_bad_lines_rejected(self):
        for text in ('missing equals','bad key = 1','; a\n[ section ]'):
            with self.assertRaises(ValueError):parse(text)
    def test_multiline_values_rejected(self):
        for value in ('1\ndt=.5','1\rnew=5','x\0',3):
            with self.assertRaises(ValueError):render('md',{'dt':value},self.fields)
    def test_duplicate_aliases_rejected_on_export(self):
        with self.assertRaises(ValueError):render('md',{'dt':'.001','DT':'.002'},self.fields)
    def test_unknown_stage_rejected(self):
        with self.assertRaises(ValueError):render('nonsense',{},self.fields)

if __name__=='__main__':unittest.main()
