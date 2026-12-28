import unittest

from pomegranate import State

from advntr.reference_vntr import ReferenceVNTR
from advntr.vntr_finder import VNTRFinder


class TestGenotyping(unittest.TestCase):

    def get_reference_vntr(self):
        ref_vntr = ReferenceVNTR(1, 'CACA', 1000, 'chr1', None, None)
        return ref_vntr

    def test_statistical_model_for_haploid_case(self):
        vntr_finder = VNTRFinder(self.get_reference_vntr())
        genotype, _ = vntr_finder.find_genotype_based_on_observed_repeats([3, 3, 3, 3, 3])
        self.assertEqual(genotype, (3, 3))

    def test_statistical_model_for_haploid_organism(self):
        vntr_finder = VNTRFinder(self.get_reference_vntr(), is_haploid=True)
        genotype, _ = vntr_finder.find_genotype_based_on_observed_repeats([2, 3, 3, 3, 3])
        self.assertEqual(genotype, (3, 3))

    def test_statistical_model_for_diploid_case(self):
        vntr_finder = VNTRFinder(self.get_reference_vntr())
        genotype, _ = vntr_finder.find_genotype_based_on_observed_repeats([2, 2, 3, 3, 3])
        if genotype[0] > genotype[1]:
            genotype = (genotype[1], genotype[0])
        self.assertEqual(genotype, (2, 3))

    def test_statistical_model_for_erroneous_diploid_case(self):
        vntr_finder = VNTRFinder(self.get_reference_vntr())
        genotype, _ = vntr_finder.find_genotype_based_on_observed_repeats([4, 5, 5, 5, 7, 8, 8, 8, 9])
        if genotype[0] > genotype[1]:
            genotype = (genotype[1], genotype[0])
        self.assertEqual(genotype, (5, 8))

    def test_recruit_read_checks_flank_before_accepting_a_high_score(self):
        reference = self.get_reference_vntr()
        reference.right_flanking_region = 'G' * 96
        finder = VNTRFinder(reference)
        names = (['start', 'M1_0', 'M2_0', 'M3_0', 'M4_0', 'unit_end_0', 'prefix_start_prefix'] +
                 ['M%d_prefix' % i for i in range(1, 97)] + ['prefix_end_prefix', 'end'])
        vpath = [(i, State(None, name=name)) for i, name in enumerate(names)]
        self.assertTrue(finder.recruit_read(-20, vpath, -50, 'CACA' + 'G' * 96))
        self.assertFalse(finder.recruit_read(-20, vpath, -50, 'CACA' + 'T' * 96))
