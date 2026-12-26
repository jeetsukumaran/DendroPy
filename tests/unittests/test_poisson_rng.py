from random import Random

from dendropy.calculate.probability import poisson_rv


def test_poisson_rng():
    rng = Random(42)
    initial = rng.getstate()
    sample = poisson_rv(128, rng=rng)
    assert rng.getstate() != initial
    assert sample == poisson_rv(128, rng=Random(42))
