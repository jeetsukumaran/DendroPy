from unittest import SkipTest

try:
    import numpy as np
except ImportError:
    raise SkipTest("NumPy is needed for unsigned scalar inputs")

from dendropy.calculate.statistics import _mean_and_variance_pop_n


def test_unsigned_variance():
    values = np.array([300, 100, 200], dtype=np.uint16)
    mean, variance, count = _mean_and_variance_pop_n(iter(values))
    assert count == 3
    np.testing.assert_allclose([mean, variance], [values.mean(), values.var()])
