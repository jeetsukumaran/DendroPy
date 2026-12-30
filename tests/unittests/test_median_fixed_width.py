from decimal import Decimal
from unittest import TestCase

from dendropy.calculate.statistics import median


class TestMedian(TestCase):
    def test_fixed_width_median(self):
        try:
            import numpy as np
        except ImportError:
            self.skipTest("NumPy is optional")
        self.assertEqual(median(np.array([200, 201], dtype=np.uint8)), 200.5)
        self.assertEqual(median(np.array([-120, -110], dtype=np.int8)), -115)
        self.assertEqual(median([Decimal("1"), Decimal("2")]), Decimal("1.5"))
