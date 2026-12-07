from fractions import Fraction as F
import unittest

from flint import ctx
from verify import tree_counts, verify


class ChromaticCertificateTest(unittest.TestCase):
    def setUp(self):
        ctx.prec = 256

    def test_small_tree_counts(self):
        counts = tree_counts(12)
        self.assertEqual(counts[1], ((0, 1),))
        self.assertEqual(counts[3], ())
        self.assertEqual(counts[5], ((1, 1),))
        self.assertEqual(counts[7], ((1, 1),))
        self.assertEqual(counts[9], ((1, 1), (2, 1)))
        self.assertEqual(counts[11], ((1, 1), (2, 2)))

    def test_public_supersolution(self):
        self.assertTrue(verify(F("1.048"), F(775923406171079, 500000000000000),
                               F(153719977366963, 250000000000000), F("1.2394"), 60, 60) > 0)

    def test_stronger_supersolution(self):
        self.assertTrue(verify(F("1.047766084"), F(3103972423548368043943413, 2000000000000000000000000),
                               F(768701658618385077578857, 1250000000000000000000000), F("1.2390251"), 89, 60) > 0)

    def test_too_strong_supersolution(self):
        self.assertTrue(verify(F("1.047766083"), F(3103972424740539672656653, 2000000000000000000000000),
                               F(3074806636227201472839037, 5000000000000000000000000),
                               F("1.2390251"), 89, 60) < 0)

    def test_invalid_radius_or_replacement_bound(self):
        with self.assertRaisesRegex(ValueError, "z > q"):
            verify(F("1.048"), F(2), F("0.6"), F("1.2"), 60, 60)
        with self.assertRaisesRegex(ValueError, "0 < A"):
            verify(F("1.048"), F(16), F("0.8"), F("1.2"), 60, 60)
