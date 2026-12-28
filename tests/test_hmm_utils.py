import json
import unittest
from collections import namedtuple

from advntr import hmm_utils


FlankState = namedtuple('FlankState', 'name')


class TestFlankingMatchRate(unittest.TestCase):
    @staticmethod
    def rate(names, sequence, left, right):
        path = [FlankState(name) for name in ['start'] + names + ['end']]
        return hmm_utils.get_flanking_regions_matching_rate(
            list(enumerate(path)), sequence, left, right)

    def test_each_flank_limits_the_score(self):
        # The model sees a suffix of the left flank and a prefix of the right.
        names = ['suffix_start_suffix', 'M1_suffix', 'M2_suffix', 'suffix_end_suffix',
                 'unit_start_0', 'M1_0', 'unit_end_0',
                 'prefix_start_prefix', 'M1_prefix', 'M2_prefix', 'prefix_end_prefix']
        for sequence, expected in [('ACGTA', 1.0), ('ATGTA', 0.5),
                                   ('ACGTC', 0.5), ('TTGCG', 0.0)]:
            self.assertEqual(self.rate(names, sequence, 'GGAC', 'TACC'), expected, sequence)

    def test_insertions_emit_bases_but_deletions_do_not(self):
        names = ['M1_0', 'unit_end_0', 'prefix_start_prefix', 'M1_prefix',
                 'I1_prefix', 'D2_prefix', 'M3_prefix', 'prefix_end_prefix']
        self.assertAlmostEqual(self.rate(names, 'GCAT', '', 'CGT'), 2.0 / 3)

    def test_repeat_only_read_has_no_flank_penalty(self):
        self.assertEqual(self.rate(['M1_0', 'M2_0'], 'AC', '', ''), 1.0)

    def test_original_flank_windows(self):
        # The suffix uses distance from its end, the prefix a one-based index.
        names = (['M%d_suffix' % i for i in range(1, 37)] +
                 ['suffix_end_suffix', 'M1_0', 'prefix_start_prefix'] +
                 ['M%d_prefix' % i for i in range(1, 36)] + ['prefix_end_prefix'])
        left, right = 'A' * 36, 'C' * 35
        outside = 'T' + left[1:] + 'G' + right[:-1] + 'T'
        self.assertEqual(self.rate(names, outside, left, right), 1.0)
        self.assertAlmostEqual(self.rate(names, 'AT' + outside[2:], left, right), 34.0 / 35)
        self.assertAlmostEqual(self.rate(names, outside[:-2] + 'TC', left, right), 33.0 / 34)


class TestHMMUtils(unittest.TestCase):

    def setUp(self):
        with open("tests/data/hmm_utils.json", "r") as read_file:
            self.data = json.load(read_file)

    def test_extract_repeating_segments_from_read(self):
        visited_states = self.data['visited_states'].split(',')
        repeats, states = hmm_utils.extract_repeating_segments_from_read(self.data['sequence'], visited_states)
        self.assertEqual(self.data['correct_repeats'], repeats)

    def test_multiple_alignment_for_real_data(self):
        visited_states = self.data['visited_states'].split(',')
        repeats, states = hmm_utils.extract_repeating_segments_from_read(self.data['sequence'], visited_states)
        alignment = hmm_utils.get_multiple_alignment_of_viterbi_paths(repeats, states)
        self.assertEqual(self.data['alignment'], alignment)

    def test_multiple_alignment_for_two_sequences(self):
        repeats = ['ACTTA', 'ATTGA']
        states = [['M1', 'M2', 'M3', 'M4', 'M5'],
                  ['M1', 'D2', 'M3', 'M4', 'I4', 'M5']]
        correct_alignment = ['ACTT-A', 'A-TTGA']
        alignment = hmm_utils.get_multiple_alignment_of_viterbi_paths(repeats, states)
        self.assertEqual(alignment, correct_alignment)
