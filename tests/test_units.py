import numpy as np
from tn5linx.sphase import excess_segment_z
from tn5linx.genome import masked
from tn5linx.constants import default_chroms
from tn5linx.segment import _opt_part


def test_excess_segment_z_flags_high_breakpoint_cells():
    rng = np.random.default_rng(0)
    depth = np.exp(rng.normal(13, 0.4, 400))
    nseg = 100 + 3 * np.log(depth) + rng.poisson(8, 400)
    nseg[:40] += 80                                   # replicating cells: many extra breakpoints
    z, info = excess_segment_z(nseg, depth)
    assert (z[:40] > 3).mean() > 0.9
    assert (z[40:] > 3).mean() < 0.05


def test_masked_midpoints():
    mask = (np.array([10, 100]), np.array([20, 200]))
    assert masked(mask, [5, 10, 19, 20, 150, 250]).tolist() == [False, True, True, False, True, False]


def test_default_chroms():
    assert default_chroms(["chr1", "chr2", "chrX", "chrM"]) == ["chr1", "chr2", "chrX"]
    assert default_chroms(["1", "X", "Y"]) == ["1", "X"]


def test_opt_part_finds_step():
    n = np.r_[np.full(30, 100.0), np.full(30, 200.0)]
    assert _opt_part(n, np.ones(60), 1.0, 3 * np.log(60), 2) == [0, 30]
