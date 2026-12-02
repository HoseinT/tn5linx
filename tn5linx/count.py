"""Counting: same-cell overlapping molecule pairs, exposures, depth and the different-cell control, per 10 Mb window.

Molecules (one per properly paired, deduplicated fragment): MAPQ >= 40, 45 <= length < 1500, midpoint outside the mask,
owned by the window that contains the midpoint.

Pair rules: same cell, overlap o = min(e1, e2) - s2 (s1 <= s2, e = s + length), both midpoints in one 500 kb bin, left
molecule in a clean 100 kb block (>= 80 % unmasked). contained = e2 <= e1 (o = inner length). Orientation class
d: 0 = read 1 on the same side in both molecules (concordant), 1 = discordant. Shared-end class sh (5' ends of the
reads, 'u5' coordinates): 0 none, 1 exactly one shared, 2 both shared (dropped: duplicates).

Per window and per (cell, 500 kb bin) this module writes:
  Nc               clean molecules (the depth used by the caller)
  Hn  [.., NONC, 2]   non-contained pairs (sh = 0), o-bin x d
  Hc  [.., NOC, 2]    contained pairs (sh = 0), inner-length bin x d
  Hs  [.., NGAP, NIL, 2]  pairs with one shared 5' end, by free-end gap x inner length x d
  En, Ec, Es       exposures of the three classes (Es: one-end-shared placements; En excludes shared-start placements)
  ovP [n, 5]       small-overlap pairs (cell, bin, o, d, count) for o in [ov_lo, ov_hi], no shared end
and, pooled over the control cells (pairs between molecules of DIFFERENT cells, same rules):
  XHn, XHc, XHs, XEn, XEc, XEs, ovXH [o, d], ovXE1 (exposure of one o value)
"""
import os, subprocess, time
import numpy as np, pandas as pd
from .constants import (WIN, BIN, SUB, MAXO, TMAX, TMIN, MINQ, PAD, ONC, OC, NONC, NOC, LUT_NC, LUT_C, GAPB, ILB,
                        NGAP, NIL, LUT_G, LUT_IL, OV_LO, OV_HI)
from .genome import load_mask, masked

# fragment file formats -> awk programs printing: cell index, start, length, flag (bit 64 = read 1 is the left read,
# bit 1024 = duplicate), MAPQ, u5 of the forward read, u5 of the reverse read, representative flag
AWK = {
    # tn5linx native: chrom start end cell mapq read1_left [u5_fwd u5_rev]; one row per deduplicated molecule
    "native": (r'''BEGIN{FS=OFS="\t"} NR==FNR{m[$1]=$2;next} ($4 in m) {'''
               r'''f=(NF>=8 && $7!="." ? $7 : $2+1); v=(NF>=8 && $8!="." ? $8 : $3);'''
               r'''print m[$4],$2,$3-$2,($6=="1"?64:0),($5+0),f,v,1}'''),
    # extended 20-column format (one row per read; positive-TLEN properly paired rows are the molecules)
    "extended": (r'''BEGIN{FS=OFS="\t"} NR==FNR{m[$1]=$2;next} $9==1 && $8>0 && ($4 in m) {'''
                 r'''print m[$4],$2,$8,($10+0),($11+0),($12=="."?-1:$12),($13=="."?-1:$13),($16=="1"?1:0)}'''),
}


def read_window(frag, fmt, cellmap, chrom, ws, we, dedup="rep"):
    """tabix + awk -> dict of int64 arrays c, s, t, r, q, f, v, keep (keep = deduplicated representative)."""
    reg = "%s:%d-%d" % (chrom, max(1, ws - PAD), we + PAD)
    p1 = subprocess.Popen(["tabix", frag, reg], stdout=subprocess.PIPE)
    p2 = subprocess.Popen(["awk", AWK["extended" if fmt == "extended" else "native"], cellmap, "-"], stdin=p1.stdout,
                          stdout=subprocess.PIPE, env=dict(os.environ, LC_ALL="C"))
    p1.stdout.close()
    cols = ["c", "s", "t", "flag", "q", "f", "v", "rep"]
    D = pd.read_csv(p2.stdout, sep="\t", header=None, names=cols, dtype=np.int64, engine="c")
    p2.wait(); p1.wait()
    if p1.returncode != 0 or p2.returncode != 0:
        raise RuntimeError("tabix/awk failed on %s %s" % (frag, reg))
    A = {k: D[k].to_numpy() for k in cols}
    A["r"] = (A["flag"] // 64) % 2
    if fmt == "extended" and dedup == "dupbit":
        A["keep"] = (A["flag"] // 1024) % 2 == 0          # SAM duplicate bit clear
    else:
        A["keep"] = A["rep"] == 1                         # representative flag (native rows are all representatives)
    return A


def _territory(mask, ws, we, CL):
    NBL = (we - ws + BIN - 1) // BIN; NSL = (we - ws + SUB - 1) // SUB
    sub0 = ws + np.arange(NSL) * SUB
    full_len = np.minimum(SUB, CL - sub0)
    unm = full_len.astype(np.int64).copy()
    st, en = mask
    for a, b in zip(st, en):
        a = max(int(a), ws); b = min(int(b), we)
        if b <= a: continue
        for j in range((a - ws) // SUB, (b - 1 - ws) // SUB + 1):
            unm[j] -= max(0, min(b, sub0[j] + SUB) - max(a, sub0[j]))
    CLEAN = unm >= 0.8 * full_len
    Lsub = (unm * CLEAN).astype(np.float64)
    SB2B = np.arange(NSL) * SUB // BIN
    Lc = np.bincount(SB2B, weights=Lsub, minlength=NBL)
    return NBL, NSL, CLEAN, Lsub, SB2B, Lc


NO = MAXO + 1
NSH = 3
_Mnc = np.zeros((NO, NONC)); _Mc = np.zeros((NO, NOC)); _Mil = np.zeros((TMAX + 2, NIL))
for _i, (_a, _b) in enumerate(ONC): _Mnc[_a:_b + 1, _i] = 1
for _i, (_a, _b) in enumerate(OC): _Mc[_a:_b + 1, _i] = 1
for _i, (_a, _b) in enumerate(ILB): _Mil[_a:_b + 1, _i] = 1


def _pair_loop(c, s, e, r, b, cl, f, v, t, cross):
    """Enumerate overlapping pairs (s1 <= s2), o >= 0. cross=False: same cell (sorted by cell, s); True: different
    cells (sorted by s). Yields the fields of pairs in one 500 kb bin with a clean left molecule."""
    o = np.lexsort((s, c)) if not cross else np.argsort(s, kind="stable")
    c1, s1, e1, r1, b1, cl1, f1, v1, t1_ = c[o], s[o], e[o], r[o], b[o], cl[o], f[o], v[o], t[o]
    lag = 0
    while True:
        lag += 1; n = len(s1) - lag
        if n <= 0: break
        ov = np.minimum(e1[:n], e1[lag:]) - s1[lag:]
        if cross:
            if ov.max() < 0: break
            m = (c1[:n] != c1[lag:]) & (ov >= 0) & (b1[:n] == b1[lag:]) & cl1[:n]
        else:
            m0 = c1[:n] == c1[lag:]
            if not m0.any(): break
            if ov[m0].max() < 0: break
            m = m0 & (ov >= 0) & (b1[:n] == b1[lag:]) & cl1[:n]
        if not m.any(): continue
        fa, fb, va, vb = f1[:n][m], f1[lag:][m], v1[:n][m], v1[lag:][m]
        shf = (fa == fb) & (fa >= 0); shv = (va == vb) & (va >= 0)
        sh = shf.astype(np.int64) + shv.astype(np.int64)
        gap = np.where(shf, np.abs(va - vb), np.abs(fa - fb))
        yield dict(c=c1[:n][m], b=b1[:n][m], ov=ov[m], d=(r1[:n][m] != r1[lag:][m]).astype(np.int64),
                   ct=e1[lag:][m] <= e1[:n][m], sh=sh, gap=gap, inner=np.minimum(t1_[:n][m], t1_[lag:][m]))


def _accumulate(P, nc_, nbl):
    """pairs -> Hn [nc, nbl, NONC, 2, 3], Hc [nc, nbl, NOC, 2, 3], Hs [nc, nbl, NGAP, NIL, 2]"""
    Hn = np.zeros(nc_ * nbl * NONC * 2 * NSH, np.int64); Hc = np.zeros(nc_ * nbl * NOC * 2 * NSH, np.int64)
    Hs = np.zeros(nc_ * nbl * NGAP * NIL * 2, np.int64)
    for p in P:
        base = p["c"] * nbl + p["b"]
        ovc = np.minimum(p["ov"], MAXO)
        lnc = np.where(p["ov"] <= MAXO, LUT_NC[ovc], -1)
        lc = np.where(p["ov"] <= MAXO, LUT_C[ovc], -1)
        k = ~p["ct"] & (lnc >= 0)
        Hn += np.bincount(((base[k] * NONC + lnc[k]) * 2 + p["d"][k]) * NSH + p["sh"][k], minlength=len(Hn))
        k = p["ct"] & (lc >= 0)
        Hc += np.bincount(((base[k] * NOC + lc[k]) * 2 + p["d"][k]) * NSH + p["sh"][k], minlength=len(Hc))
        g = LUT_G[np.minimum(p["gap"], TMAX)]; il = LUT_IL[np.minimum(p["inner"], TMAX)]
        k = (p["sh"] == 1) & (g >= 0) & (il >= 0)
        Hs += np.bincount(((base[k] * NGAP + g[k]) * NIL + il[k]) * 2 + p["d"][k], minlength=len(Hs))
    return (Hn.reshape(nc_, nbl, NONC, 2, NSH), Hc.reshape(nc_, nbl, NOC, 2, NSH), Hs.reshape(nc_, nbl, NGAP, NIL, 2))


def _expo_rows(h, inv):
    """h [rows, TMAX+2] length histograms (one row per block), inv = 1/L per row -> per-row En, Ess, Ec, Es."""
    g1 = h[:, ::-1].cumsum(1)[:, ::-1]                       # n(>=t)
    nge = g1[:, :NO]; ngt = g1[:, 1:NO + 1]
    En = ((nge * ngt - ngt) * inv[:, None]) @ _Mnc
    g2 = g1[:, ::-1].cumsum(1)[:, ::-1]
    Ec = ((h[:, :NO] * g2[:, 2:NO + 2]) * inv[:, None]) @ _Mc
    Ess = ((h[:, :NO] * ngt) * inv[:, None]) @ _Mnc
    W_ = TMAX + 2
    C = np.empty((len(h), 2 * W_ + 1)); C[:, 0] = 0; C[:, 1:W_ + 1] = h.cumsum(1); C[:, W_ + 1:] = C[:, W_:W_ + 1]
    hw = h * (2 * inv[:, None])
    Es = np.zeros((len(h), NGAP, NIL))
    for gi, (lo, hi) in enumerate(GAPB):
        sg = C[:, hi + 1:hi + 1 + W_] - C[:, lo:lo + W_]       # sum_{g=lo..hi} n(a+g), a = 0..TMAX+1
        Es[:, gi] = (hw * sg) @ _Mil
    return En, Ess, Ec, Es


def _ov_pair_loop(c, s, e, r, b, cl, f, v, cross, olo, ohi):
    """pairs (s1 <= s2) with olo <= o <= ohi, same 500 kb bin, clean left molecule."""
    o = np.lexsort((s, c)) if not cross else np.argsort(s, kind="stable")
    c1, s1, e1, r1, b1, cl1, f1, v1 = c[o], s[o], e[o], r[o], b[o], cl[o], f[o], v[o]
    lag = 0
    while True:
        lag += 1; n = len(s1) - lag
        if n <= 0: break
        ov = np.minimum(e1[:n], e1[lag:]) - s1[lag:]
        if cross:
            if ov.max() < olo: break
            m = (c1[:n] != c1[lag:])
        else:
            m = c1[:n] == c1[lag:]
            if not m.any() or ov[m].max() < olo: break
        m &= (ov >= olo) & (ov <= ohi) & (b1[:n] == b1[lag:]) & cl1[:n]
        if not m.any(): continue
        i1 = np.where(m)[0]; i2 = i1 + lag
        fa, fb, va, vb = f1[i1], f1[i2], v1[i1], v1[i2]
        sh = ((fa == fb) & (fa >= 0)) | ((va == vb) & (va >= 0))
        yield dict(c=c1[i1], b=b1[i1], o=ov[m], d=(r1[i1] != r1[i2]).astype(np.int64), sh=sh)


def count_window(frag, fmt, cellmap, NC, XC, mask_bed, chrom, wi, CL, out, dedup="rep", olo=OV_LO, ohi=OV_HI):
    """Count one window and write `out` (.npz). XC = sorted indices of the control cells."""
    T0 = time.time()
    ws, we = wi * WIN, min((wi + 1) * WIN, CL)
    MASK = load_mask(mask_bed, chrom)
    A = read_window(frag, fmt, cellmap, chrom, ws, we, dedup)
    NROW = len(A["s"]); t1 = time.time()
    mid = A["s"] + A["t"] // 2
    mm = masked(MASK, mid)
    canon = (A["t"] >= TMIN) & (A["t"] < TMAX) & (A["q"] >= MINQ) & A["keep"]
    own = canon & ~mm & (mid >= ws) & (mid < we)
    c, s, t, r, f, v = (A[k][own] for k in ("c", "s", "t", "r", "f", "v")); mid = mid[own]
    del A, canon, own, mm
    NBL, NSL, CLEAN, Lsub, SB2B, Lc = _territory(MASK, ws, we, CL)
    sb = (mid - ws) // SUB; b = (mid - ws) // BIN; cl = CLEAN[sb]; e = s + t
    O = {}
    O["Nc"] = np.bincount(c[cl] * NBL + b[cl], minlength=NC * NBL).reshape(NC, NBL).astype(np.int32)
    # ---- main channels: same-cell pairs and the control
    Hn, Hc, Hs = _accumulate((p for p in _pair_loop(c, s, e, r, b, cl, f, v, t, False)), NC, NBL)
    O["Hn"], O["Hc"], O["Hs"] = Hn[..., 0].astype(np.int32), Hc[..., 0].astype(np.int32), Hs.astype(np.int32)
    del Hn, Hc, Hs
    xm = np.isin(c, XC)
    xi = np.searchsorted(XC, c[xm])

    def genx():
        for p in _pair_loop(xi, s[xm], e[xm], r[xm], b[xm], cl[xm], f[xm], v[xm], t[xm], True):
            p["c"] = np.zeros(len(p["b"]), np.int64); p["b"] = np.zeros(len(p["b"]), np.int64); yield p
    Xn, Xc, Xs = _accumulate(genx(), 1, 1)
    O["XHn"], O["XHc"], O["XHs"] = Xn[0, 0][..., 0].astype(np.int32), Xc[0, 0][..., 0].astype(np.int32), \
        Xs[0, 0].astype(np.int32)
    # ---- exposures (per cell and 100 kb block from the cell's own length histogram; control: pooled minus self)
    En = np.zeros((NC, NBL, NONC)); Ess = np.zeros((NC, NBL, NONC)); Ec = np.zeros((NC, NBL, NOC))
    Es = np.zeros((NC, NBL, NGAP, NIL))
    XE = [np.zeros(NONC), np.zeros(NONC), np.zeros(NOC), np.zeros((NGAP, NIL))]
    Ttot = np.zeros((NSL, TMAX + 2))
    cc, ss, tt = c[cl], sb[cl], np.minimum(t[cl], TMAX)
    inv_sub = np.divide(1.0, Lsub, out=np.zeros_like(Lsub), where=Lsub > 0)
    CH = max(1, int(1.5e8 // (NSL * (TMAX + 2) * 8)))
    for c0 in range(0, NC, CH):
        c9 = min(NC, c0 + CH)
        mk = (cc >= c0) & (cc < c9)
        h = np.bincount(((cc[mk] - c0) * NSL + ss[mk]) * (TMAX + 2) + tt[mk],
                        minlength=(c9 - c0) * NSL * (TMAX + 2)).reshape((c9 - c0) * NSL, TMAX + 2).astype(np.float64)
        inv = np.tile(inv_sub, c9 - c0)
        rE = _expo_rows(h, inv)
        isx = np.isin(np.arange(c0, c9), XC)
        if isx.any():
            Ttot += h.reshape(c9 - c0, NSL, TMAX + 2)[isx].sum(0)
            for q in range(4):
                XE[q] -= rE[q].reshape(c9 - c0, NSL, *rE[q].shape[1:])[isx].sum((0, 1))
        for q, arr in enumerate((En, Ess, Ec, Es)):
            x = rE[q].reshape(c9 - c0, NSL, *rE[q].shape[1:])
            for j in range(NBL):
                arr[c0:c9, j] = x[:, SB2B == j].sum(1)
        del h, rE
    tE = _expo_rows(Ttot, inv_sub)
    for q in range(4): XE[q] += tE[q].sum(0)
    # stored as float32 (cells) / float64 (control); the non-contained exposure excludes shared-start placements
    O["En"] = En.astype(np.float32) - Ess.astype(np.float32)
    O["Ec"] = Ec.astype(np.float32); O["Es"] = Es.astype(np.float32)
    O["XEn"] = XE[0] - XE[1]; O["XEc"] = XE[2]; O["XEs"] = XE[3]
    del En, Ess, Ec, Es
    # ---- small-overlap (ov) channels: one channel per o in [olo, ohi] x d, pairs without a shared 5' end
    NOV = ohi - olo + 1
    acc = np.zeros(NC * NBL * NOV * 2, np.int64)
    for p in _ov_pair_loop(c, s, e, r, b, cl, f, v, False, olo, ohi):
        k = ~p["sh"]
        acc += np.bincount(((p["c"][k] * NBL + p["b"][k]) * NOV + (p["o"][k] - olo)) * 2 + p["d"][k], minlength=len(acc))
    acc = acc.reshape(NC, NBL, NOV, 2)
    idx = np.nonzero(acc)
    O["ovP"] = np.stack([idx[0], idx[1], idx[2] + olo, idx[3], acc[idx]], 1).astype(np.int32) if len(idx[0]) \
        else np.zeros((0, 5), np.int32)
    del acc
    XH = np.zeros((NOV, 2), np.int64)
    for p in _ov_pair_loop(c[xm], s[xm], e[xm], r[xm], b[xm], cl[xm], f[xm], v[xm], True, olo, ohi):
        k = ~p["sh"]
        XH += np.bincount((p["o"][k] - olo) * 2 + p["d"][k], minlength=NOV * 2).reshape(NOV, 2)
    O["ovXH"] = XH
    nsub = np.bincount(c[cl] * NSL + sb[cl], minlength=NC * NSL).reshape(NC, NSL).astype(np.float64)
    isx = np.isin(np.arange(NC), XC)
    tot = nsub[isx].sum(0)
    O["ovXE1"] = np.array([float(((tot ** 2 - (nsub[isx] ** 2).sum(0)) * inv_sub).sum())])
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    tmp = out + ".tmp.npz"
    np.savez_compressed(tmp, Lc=Lc, XC=XC, NROW=np.array([NROW]), ws=np.array([ws]), we=np.array([we]),
                        OLO=np.array([olo]), OHI=np.array([ohi]), **O)
    os.replace(tmp, out)
    return "%s %d | rows %d | molecules %d | pairs %d | ov pairs %d | control pairs %d | read %.0fs total %.0fs" % (
        chrom, wi, NROW, len(s), int(O["Hn"].sum() + O["Hc"].sum()), int(O["ovP"][:, 4].sum()),
        int(O["XHn"].sum() + O["XHc"].sum()), t1 - T0, time.time() - T0)
