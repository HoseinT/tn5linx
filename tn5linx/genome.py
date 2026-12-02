"""Genome helpers: chromosome sizes and the territory mask (BED of excluded intervals: assembly gaps, blacklist)."""
import numpy as np


def chrom_sizes(path):
    """chromosome -> length from a FASTA index (.fai) or a two-column chrom.sizes file."""
    out = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0] and not p[0].startswith("#"):
                out[p[0]] = int(p[1])
    return out


def load_mask(path, chrom):
    """(starts, ends) of masked intervals on `chrom` (sorted). The BED is expected to be merged (disjoint intervals).
    A molecule is masked if its MIDPOINT lies inside a masked interval; the same territory defines the exposure."""
    if not path:
        return (np.zeros(0, np.int64), np.zeros(0, np.int64))
    st, en = [], []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            p = line.split()
            if p[0] != chrom:
                continue
            st.append(int(p[1])); en.append(int(p[2]))
    if not st:
        return (np.zeros(0, np.int64), np.zeros(0, np.int64))
    o = np.argsort(st)
    return np.asarray(st, np.int64)[o], np.asarray(en, np.int64)[o]


def masked(mask, pos):
    """Boolean: is each position inside a masked interval?"""
    pos = np.asarray(pos, np.int64)
    if mask is None or len(mask[0]) == 0:
        return np.zeros(len(pos), dtype=bool)
    st, en = mask
    i = np.searchsorted(st, pos, side="right") - 1
    ok = i >= 0
    out = np.zeros(len(pos), dtype=bool)
    out[ok] = pos[ok] < en[i[ok]]
    return out


def windows(sizes, chroms, win):
    """[(chrom, window index, start, end)] over the chromosomes, in order."""
    out = []
    for ch in chroms:
        L = sizes[ch]
        for wi in range((L + win - 1) // win):
            out.append((ch, wi, wi * win, min((wi + 1) * win, L)))
    return out
