import unittest

from dendropy.calculate.statistics import variance_covariance


class TestCovarianceStability(unittest.TestCase):
    def test_translation_preserves_covariance(self):
        rows = [[-1, 2], [0, 0], [1, -2]]
        shifted = [[x + 100000000, y - 100000000] for x, y in rows]
        for population in (True, False):
            expected = variance_covariance(rows, population)
            self.assertEqual(variance_covariance(shifted, population), expected)
            self.assertLess(expected[0][1], 0)
            self.assertEqual(expected[0][1], expected[1][0])
