"""`tn5linx segment`: a minimal per-cell depth segmentation on the 500 kb arrays.

This is a convenience for running the caller without an external copy-number segmentation. Per cell and chromosome,
optimal partitioning (exact dynamic programming) of the clean-molecule counts n_b of the used bins under a Poisson
model with one rate per segment, scaled by the cell's overdispersion phi:
    cost(segment) = -[N log(N / L) - N] / phi        (N = molecules, L = clean bp of the segment)
    penalty       = beta * log(number of bins)        per extra segment (default beta 3)
phi = the cell's median of (n_b - n_{b+1})^2 / (n_b + n_{b+1}) over neighbouring bins (>= 1).
Output: cell, chrom, start_pos, end_pos, nbin; r and sig_r are left to the caller (own depth). The segment count per
cell can also be used as --nseg for `--learn-exclude auto`, although the validated rule used a finer segmentation
(see docs/BENCHMARKS.md).
"""
import os
import numpy as np, pandas as pd
from .constants import is_x


def add_segment_parser(sp):
    p = sp.add_parser("segment", help="minimal per-cell depth segmentation of the arrays (optional)")
    p.add_argument("--arrays", required=True)
    p.add_argument("--out", required=True, help="output segments (.parquet or .tsv)")
    p.add_argument("--beta", type=float, default=3.0, help="penalty per segment in units of log(bins)")
    p.add_argument("--min-bins", type=int, default=2, help="minimum segment length in bins")
    p.add_argument("--min-lc", type=float, default=0.5, help="bins with clean fraction below this are skipped")


def _opt_part(n, L, phi, pen, minb):
    """exact optimal partition of one chromosome; returns segment start indices (into n)"""
    m = len(n)
    cn = np.concatenate([[0.0], np.cumsum(n)]); cl = np.concatenate([[0.0], np.cumsum(L)])
    F = np.full(m + 1, np.inf); F[0] = -pen; back = np.zeros(m + 1, np.int64)
    for j in range(minb, m + 1):
        i = np.arange(0, j - minb + 1)
        Ns = cn[j] - cn[i]; Ls = cl[j] - cl[i]
        ll = np.where(Ns > 0, Ns * np.log(np.maximum(Ns, 1e-300) / Ls) - Ns, 0.0)
        tot = F[i] - ll / phi + pen
        k = int(np.argmin(tot)); F[j] = tot[k]; back[j] = i[k]
    if not np.isfinite(F[m]):
        return [0]
    starts = []; j = m
    while j > 0:
        starts.append(back[j]); j = back[j]
    return sorted(starts)


def segment_arrays(arrays, beta=3.0, min_bins=2, min_lc=0.5):
    bins = pd.read_parquet(os.path.join(arrays, "bins.parquet"))
    cells = pd.read_csv(os.path.join(arrays, "cells.tsv"), sep="\t", dtype=str).cell.values
    N = np.load(os.path.join(arrays, "N_fu.npy")).astype(float)
    ch = bins.chrom.astype(str).values
    use = bins.Lc.values >= min_lc * (bins.end.values - bins.start.values)
    rows = []
    for i, c in enumerate(cells):
        n = N[i]
        a = n[use]; d = (a[1:] - a[:-1]) ** 2 / np.maximum(a[1:] + a[:-1], 1)
        phi = max(float(np.median(d)) if len(d) else 1.0, 1.0)
        for chrom in dict.fromkeys(ch):
            if is_x(chrom): continue
            w = np.where((ch == chrom) & use)[0]
            if len(w) < min_bins: continue
            pen = beta * np.log(len(w))
            st = _opt_part(n[w], bins.Lc.values[w], phi, pen, min_bins)
            ed = st[1:] + [len(w)]
            for s_, e_ in zip(st, ed):
                rows.append((c, chrom, int(bins.start.values[w[s_]]), int(bins.end.values[w[e_ - 1]]), int(e_ - s_)))
    return pd.DataFrame(rows, columns=["cell", "chrom", "start_pos", "end_pos", "nbin"])


def segment_cli(args):
    S = segment_arrays(args.arrays, args.beta, args.min_bins, args.min_lc)
    if args.out.endswith(".parquet"): S.to_parquet(args.out)
    else: S.to_csv(args.out, sep="\t", index=False)
    print("segments: %d cells, median %d segments per cell -> %s"
          % (S.cell.nunique(), int(S.groupby("cell").size().median()), args.out))
