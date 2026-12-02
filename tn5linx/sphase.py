"""Label-free exclusion of S-phase (and other off-lattice) cells from parameter learning (`--learn-exclude auto`).

A replicating cell has replication-timing domains at two copy levels, so a fine per-cell segmentation finds many more
breakpoints in it than in a G1/G2 cell of the same depth. Per cell:
  excess = nseg - floor,            floor = 1st percentile of nseg over the library
  y = log(excess + 1),  x = log(depth)
  trend y ~ a + b x fitted by least squares on the cells whose residual is in the lower 60 %, iterated to a fixed point
  robust z = (residual - mode) / sd_low,  mode = KDE mode of the residuals, sd_low = RMS of residuals below the mode
Cells with z > z_max (default 3) are excluded from learning the library parameters only; they are still called.
"""
import os
import numpy as np, pandas as pd


def excess_segment_z(nseg, depth, lower_frac=0.6, max_iter=20, floor_pct=1.0):
    ns = np.asarray(nseg, float); dep = np.asarray(depth, float)
    ok = np.isfinite(ns) & (dep > 0)
    z = np.full(len(ns), np.nan)
    if ok.sum() < 10:
        return z, dict(error="fewer than 10 cells with segment counts")
    floor = np.percentile(ns[ok], floor_pct)
    y = np.log(np.maximum(ns - floor, 0) + 1); x = np.log(np.maximum(dep, 1))
    sel = ok.copy()
    for _ in range(max_iter):
        b, a = np.polyfit(x[sel], y[sel], 1)
        res = y - (a + b * x)
        thr = np.percentile(res[ok], 100 * lower_frac)
        sel_new = ok & (res <= thr)
        if (sel_new == sel).all(): break
        sel = sel_new
    r_ok = res[ok]
    grid = np.linspace(np.percentile(r_ok, 1), np.percentile(r_ok, 99), 400)
    bw = 1.06 * np.std(r_ok[r_ok <= thr]) * len(r_ok) ** -0.2
    mode = grid[np.argmax(np.exp(-(grid[:, None] - r_ok[None, :]) ** 2 / (2 * bw ** 2)).sum(1))]
    lowr = r_ok[r_ok <= mode]
    sd = np.sqrt(np.mean((lowr - mode) ** 2)) if len(lowr) > 5 else np.std(r_ok)
    z[ok] = ((res - mode) / max(sd, 1e-9))[ok]
    return z, dict(floor=float(floor), slope=float(b), intercept=float(a), mode=float(mode), sd=float(sd))


def read_nseg(path, cells):
    """per-cell segment counts, aligned to `cells`. Accepts a table with columns (cell, nseg), or a per-cell
    segmentation (one row per segment, column cell; .parquet or .tsv) whose rows are counted per cell."""
    if path.endswith(".parquet"):
        d = pd.read_parquet(path)
    else:
        d = pd.read_csv(path, sep="\t")
    if "nseg" in d.columns:
        s = d.set_index(d["cell"].astype(str))["nseg"].astype(float)
    else:
        s = d.groupby(d["cell"].astype(str)).size().astype(float)
    return s.reindex(pd.Index(cells).astype(str)).values
