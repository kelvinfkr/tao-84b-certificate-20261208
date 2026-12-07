from fractions import Fraction as F
import unittest

from flint import ctx
from verify import margins


class SumProductCertificateTest(unittest.TestCase):
    def setUp(self):
        ctx.prec = 256

    def check(self, row):
        return margins(*map(F, row.split()))

    def test_hmr_tower_parameters(self):
        result = self.check("857.57 1.37197 101.95608 1124 1131.455 .36283303 .00088996")
        self.assertTrue(all(value > 0 for value in result.values()))

    def test_martinet_tower_parameters(self):
        result = self.check("833.243646812032 1.37382 99.96184 1102 1109.426 .36283790 .00090751")
        self.assertTrue(all(value > 0 for value in result.values()))

    def test_too_high_exponent_saving_rejected(self):
        result = self.check("833.243646812032 1.37382 99.96184 1102 1109.426 .36283790 .00090753")
        self.assertTrue(result["exponent slack"] < 0)

    def test_too_small_regulator_factor_rejected(self):
        result = self.check("833.243646812032 1.37382 99.96 1102 1109.426 .36283790 .00090751")
        self.assertTrue(result["regulator slack"] < 0)

    def test_invalid_factor_rejected(self):
        with self.assertRaises(ValueError):
            self.check("833.243646812032 1.37382 99.96184 1102 1109.426 1 .00090751")
