"""Assemble the per-window count files into the caller's array directory.

Array directory layout (all indexed by cell = row of cells.tsv, and by global 500 kb bin = row of bins.parquet):
  cells.tsv        cell barcodes, in array order
  bins.parquet     gbin, chrom, start, end, Lc (clean bp of the bin)
  N_fu.npy         [cells, bins] int32 clean molecules
  E_fu.npy         [cells, bins, exposure columns] float32 exposures (memory-mapped by the caller)
  H_fu.npz         sparse same-cell pairs of the main channels: cell, bin, ch, n
  chan_fu.parquet  the raw channel table (ch, name, e = exposure column, d, cls, lo, hi, glo, ghi)
  X_fu.npz         different-cell control of the main channels: XH per raw channel, XE per exposure column, XC
  OV.npz           small-overlap pairs (cell, bin, o, d, n) and their control: XH [o, d], XE1, OLO, OHI, XC
"""
import os, json
import numpy as np, pandas as pd
from .constants import ONC, OC, GAPB, ILB, NONC, NOC, NGAP, NIL, NE, BIN


def channel_table():
    R = []
    for b, (lo, hi) in enumerate(ONC):
        for d in (0, 1): R.append(dict(name="n%d_%d%s" % (lo, hi, "cd"[d]), e=b, d=d, cls="nc", lo=lo, hi=hi, glo=0, ghi=0))
    for b, (lo, hi) in enumerate(OC):
        for d in (0, 1): R.append(dict(name="c%d_%d%s" % (lo, hi, "cd"[d]), e=NONC + b, d=d, cls="c", lo=lo, hi=hi, glo=0, ghi=0))
    for g, (glo, ghi) in enumerate(GAPB):
        for il, (lo, hi) in enumerate(ILB):
            for d in (0, 1):
                R.append(dict(name="s%d_%d_L%d_%d%s" % (glo, ghi, lo, hi, "cd"[d]), e=NONC + NOC + g * NIL + il, d=d,
                              cls="sh", lo=lo, hi=hi, glo=glo, ghi=ghi))
    CT = pd.DataFrame(R); CT.insert(0, "ch", np.arange(len(CT)))
    return CT


def build(counts_dir, out_dir, log=print):
    meta = json.load(open(os.path.join(counts_dir, "count_meta.json")))
    cells = pd.read_csv(os.path.join(counts_dir, "cellmap.tsv"), sep="\t", header=None, names=["cell", "idx"])
    NC = len(cells)
    wins = [(w[0], w[1], w[2], w[3], os.path.join(counts_dir, "windows", "%s.%d.npz" % (w[0], w[1])))
            for w in meta["windows"]]
    miss = [f for *_, f in wins if not os.path.exists(f)]
    if miss:
        raise SystemExit("missing %d window files, e.g. %s (re-run tn5linx count)" % (len(miss), miss[0]))
    os.makedirs(out_dir, exist_ok=True)
    rows, off = [], 0
    for ch, wi, ws, we, f in wins:
        nb = (we - ws + BIN - 1) // BIN
        for j in range(nb): rows.append((off + j, ch, ws + j * BIN, min(ws + (j + 1) * BIN, we)))
        off += nb
    NB = off
    bins = pd.DataFrame(rows, columns=["gbin", "chrom", "start", "end"])
    CT = channel_table()
    N = np.zeros((NC, NB), np.int32)
    E = np.lib.format.open_memmap(os.path.join(out_dir, "E_fu.npy"), mode="w+", dtype=np.float32, shape=(NC, NB, NE))
    XH = np.zeros(len(CT)); XE = np.zeros(NE); sp = []; Lc = np.zeros(NB); off = 0; XCc = None
    olo = ohi = None; ovP = []; ovXH = None; ovXE1 = 0.0
    for ch, wi, ws, we, f in wins:
        z = np.load(f)
        nb = z["Nc"].shape[1]
        N[:, off:off + nb] = z["Nc"]
        Lc[off:off + nb] = z["Lc"]; XCc = z["XC"]
        Eb = np.zeros((NC, nb, NE), np.float32)
        Eb[..., :NONC] = z["En"]; Eb[..., NONC:NONC + NOC] = z["Ec"]; Eb[..., NONC + NOC:] = z["Es"].reshape(NC, nb, -1)
        E[:, off:off + nb] = Eb
        XE[:NONC] += z["XEn"]; XE[NONC:NONC + NOC] += z["XEc"]; XE[NONC + NOC:] += z["XEs"].reshape(-1)
        XH[:2 * NONC] += z["XHn"].reshape(-1); XH[2 * NONC:2 * NONC + 2 * NOC] += z["XHc"].reshape(-1)
        XH[2 * NONC + 2 * NOC:] += z["XHs"].reshape(-1)
        for Hx, ch0 in ((z["Hn"].reshape(NC, nb, -1), 0), (z["Hc"].reshape(NC, nb, -1), 2 * NONC),
                        (z["Hs"].reshape(NC, nb, -1), 2 * NONC + 2 * NOC)):
            idx = np.nonzero(Hx)
            if len(idx[0]): sp.append(np.stack([idx[0], idx[1] + off, ch0 + idx[2], Hx[idx]], 1).astype(np.int64))
        # ov channels
        if olo is None:
            olo, ohi = int(z["OLO"][0]), int(z["OHI"][0]); ovXH = np.zeros((ohi - olo + 1, 2))
        P = z["ovP"].astype(np.int64)
        P[:, 1] += off
        ovP.append(P)
        ovXH += z["ovXH"]; ovXE1 += float(z["ovXE1"][0])
        off += nb
    E.flush(); del E
    sp = np.concatenate(sp) if sp else np.zeros((0, 4), np.int64)
    np.save(os.path.join(out_dir, "N_fu.npy"), N)
    np.savez(os.path.join(out_dir, "H_fu.npz"), cell=sp[:, 0].astype(np.int32), bin=sp[:, 1].astype(np.int32),
             ch=sp[:, 2].astype(np.int16), n=sp[:, 3].astype(np.int32))
    np.savez(os.path.join(out_dir, "X_fu.npz"), XH=XH, XE=XE, XC=XCc)
    CT.to_parquet(os.path.join(out_dir, "chan_fu.parquet"))
    bins["Lc"] = Lc; bins.to_parquet(os.path.join(out_dir, "bins.parquet"))
    cells[["cell"]].to_csv(os.path.join(out_dir, "cells.tsv"), sep="\t", index=False)
    # OV.npz: pairs aggregated over (cell, bin, o, d)
    P = np.concatenate(ovP) if ovP else np.zeros((0, 5), np.int64)
    NOV = ohi - olo + 1
    key = ((P[:, 0] * off + P[:, 1]) * NOV + (P[:, 2] - olo)) * 2 + P[:, 3]
    uk, inv = np.unique(key, return_inverse=True); n = np.bincount(inv, weights=P[:, 4]).astype(np.int64)
    d = uk % 2; q = uk // 2; o = q % NOV + olo; q //= NOV; bn = q % off; cell = q // off
    np.savez(os.path.join(out_dir, "OV.npz"), cell=cell.astype(np.int32), bin=bn.astype(np.int32), o=o.astype(np.int16),
             d=d.astype(np.int8), n=n.astype(np.int32), XH=ovXH, XE1=np.array(ovXE1), OLO=np.array(olo),
             OHI=np.array(ohi), XC=XCc)
    log("arrays %s: cells %d, bins %d, channels %d, molecules %d, pairs %d, ov pairs %d, control pairs %d"
        % (out_dir, NC, NB, len(CT), int(N.sum()), int(sp[:, 3].sum()), int(n.sum()), int(XH.sum())))
