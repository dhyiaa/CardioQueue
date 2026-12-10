"""Guard against biologically misleading partitions and allele-type labels."""
import unittest
from assess_issue_01_broad_scope import consequence_family, sequence_class, FAMILIES


class BroadScopeChecks(unittest.TestCase):
    def test_exclusive_consequence_families(self):
        all_terms = [term for terms in FAMILIES.values() for term in terms]
        self.assertEqual(len(all_terms), len(set(all_terms)))
        self.assertEqual(consequence_family('synonymous_variant'), 'synonymous_other_coding')
        self.assertEqual(consequence_family('non_coding_transcript_exon_variant'), 'noncoding')
        self.assertEqual(consequence_family('splice_region_variant'), 'splice_region')
        self.assertEqual(consequence_family('splice_acceptor_variant'), 'canonical_splice')
        self.assertEqual(consequence_family('__MISSING__'), 'other_unknown')

    def test_sequence_changes_with_anchors_and_replacements(self):
        for ref, alt, expected in [('A', 'C', 'SNV'), ('AC', 'GT', 'multi_base_substitution'),
            ('AC', 'ATC', 'insertion'), ('ATC', 'AC', 'deletion'),
            ('AC', 'AGTC', 'insertion'), ('AC', 'GTA', 'complex_length_change'),
            ('A', '<DEL>', 'other_unknown'), ('N', 'A', 'other_unknown')]:
            with self.subTest(ref=ref, alt=alt):
                self.assertEqual(sequence_class(f'1-100-{ref}-{alt}'), expected)


if __name__ == '__main__':
    unittest.main()
