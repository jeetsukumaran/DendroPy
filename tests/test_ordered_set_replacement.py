from dendropy.utility.container import OrderedSet


def test_ordered_set_replacement():
    values = OrderedSet(["a", "b"])
    try:
        values[0] = "b"
    except ValueError:
        pass
    else:
        raise AssertionError("Duplicate replacement accepted")
    assert list(values) == ["a", "b"]
    values[0] = "c"
    assert "c" in values and "a" not in values
