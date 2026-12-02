import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from aggregate import coarsen_sum, dominant_disturbed, dominant_forest, safe_ratio, top_share  # noqa: E402


def test_coarsen_sum_preserves_total():
    rng = np.random.default_rng(0)
    a = rng.random((3, 20, 30))
    for f in (1, 2, 5, 10):
        c = coarsen_sum(a, f)
        assert c.shape == (3, 20 // f, 30 // f)
        assert np.isclose(c.sum(), a.sum())


def test_coarsen_sum_block_values():
    a = np.arange(16, dtype=float).reshape(4, 4)
    assert np.array_equal(coarsen_sum(a, 2), np.array([[10, 18], [42, 50]], float))


def test_dominant_rules():
    land = np.array([10.0, 10.0, 10.0, 0.0])
    forest = np.array([6.0, 4.0, 9.0, 0.0])
    dist = np.array([4.0, 4.0, 5.0, 0.0])
    assert np.array_equal(dominant_forest(forest, land), [10, 0, 10, 0])
    # cell 0: forest but only 4/6 disturbed > 0.5 -> disturbed; cell 2: 5/9 > 0.5
    assert np.array_equal(dominant_disturbed(dist, forest, land), [10, 0, 10, 0])
    dist2 = np.array([3.0, 4.0, 4.0, 0.0])            # exactly half / below half
    assert np.array_equal(dominant_disturbed(dist2, forest, land), [0, 0, 0, 0])


def test_safe_ratio_and_top_share():
    assert np.array_equal(safe_ratio([1, 2], [0, 4]), [0, 0.5])
    v = np.array([10.0, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    assert top_share(v, np.ones(10), 0.1) == 1.0
