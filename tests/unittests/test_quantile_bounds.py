import numpy as np

from dendropy.calculate.statistics import quantile


def test_quantile_bounds():
    sample = np.array([10., 20., 30.])
    assert quantile(sample, 0.05, qtype=6) == 10
    assert quantile(sample, 0.95, qtype=6) == 30
    assert quantile(sample, 0.25) == 15
