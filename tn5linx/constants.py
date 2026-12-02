"""Fixed geometry of the counting side: windows, bins, overlap-channel bin edges and molecule filters.

Overlap of a same-cell pair (s1 <= s2, e = s + length):  o = min(e1, e2) - s2
  non-contained (e2 > e1): o-bins ONC below, o = 0..600
  contained     (e2 <= e1): o = length of the inner molecule, bins OC below
Exposure (expected ordered coincidences per unit rate under independent uniform placement, computed per cell in
100 kb blocks of clean territory):
  non-contained  E(o)  = sum_blocks [n(>=o) n(>o) - n(>o)] / L_block
  contained      Ec(o) = sum_blocks n(=o) * sum_{t>o} (t-o-1) h(t) / L_block
"""
import numpy as np

WIN = 10_000_000          # counting window (one job)
BIN = 500_000             # caller bin
SUB = 100_000             # exposure block ("clean" if >= 80 % unmasked)
NBW = WIN // BIN
NSW = WIN // SUB
MAXO = 600
TMAX = 1500               # molecules with 45 <= length < TMAX
TMIN = 45
MINQ = 40                 # MAPQ filter
PAD = 5000                # read padding around a window (molecules are owned by midpoint)

# ------------------------------------------------------------------ overlap bins (inclusive lo..hi)
ONC = [(0, 7), (8, 8), (9, 9), (10, 10), (11, 11), (12, 12), (13, 13), (14, 17), (18, 21), (22, 26), (27, 29),
       (30, 34), (35, 39), (40, 44), (45, 59), (60, 79), (80, 99), (100, 129), (130, 159), (160, 199), (200, 249),
       (250, 299), (300, 349), (350, 400), (401, 600)]
OC = [(45, 59), (60, 79), (80, 99), (100, 149), (150, 199), (200, 299), (300, 400), (401, 600)]
NONC, NOC = len(ONC), len(OC)
LUT_NC = np.full(MAXO + 1, -1, np.int64)
for _i, (_a, _b) in enumerate(ONC): LUT_NC[_a:_b + 1] = _i
LUT_C = np.full(MAXO + 1, -1, np.int64)
for _i, (_a, _b) in enumerate(OC): LUT_C[_a:_b + 1] = _i
# one-5'-end-shared pairs: gap at the free end x inner (shorter) molecule length
GAPB = [(1, 2), (3, 10), (11, 14), (15, 18), (19, 22), (23, 24), (25, 34), (35, 50), (51, 100), (101, 200), (201, 1000),
        (1001, 1499)]
ILB = [(45, 99), (100, 149), (150, 199), (200, 299), (300, 449), (450, 1499)]
NGAP, NIL = len(GAPB), len(ILB)
LUT_G = np.full(TMAX + 1, -1, np.int64)
for _i, (_a, _b) in enumerate(GAPB): LUT_G[_a:_b + 1] = _i
LUT_IL = np.full(TMAX + 1, -1, np.int64)
for _i, (_a, _b) in enumerate(ILB): LUT_IL[_a:_b + 1] = _i
NE = NONC + NOC + NGAP * NIL          # exposure columns

# default small-overlap (ov) channel range counted (the caller uses o = -4..7 by default)
OV_LO, OV_HI = -4, 7
# default number of control cells (different-cell pairs), drawn with a fixed seed
N_CONTROL = 400
CONTROL_SEED = 7


def default_chroms(names):
    """autosomes 1..22 and X, in that order, with or without a 'chr' prefix (whichever the genome file uses)."""
    pre = "chr" if any(str(n).startswith("chr") for n in names) else ""
    want = [pre + str(i) for i in range(1, 23)] + [pre + "X"]
    return [c for c in want if c in set(names)]


def is_x(chrom):
    return str(chrom) in ("X", "chrX")
