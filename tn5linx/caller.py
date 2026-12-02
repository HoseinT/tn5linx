"""`tn5linx call`: the profile-mixture copy-number caller (pm_caller v3 with the capped pi background).

Model, per cell i, depth segment s, channel j (overlap bin x read-1 orientation x pair class):

    mu_isj = a_i * N_is * S_j  +  X_j * E_isj * F(c_is; pi),      F(c) = 1 - 1/(max(c, 1) + pi)
    c_is   = lambda_i * r_is (continuous) or the integer call k_is (physical copies: replicated sisters count)
    y_isj  ~ Poisson(mu_isj)

  N = clean molecules of the segment, E = exposure (expected pairs per unit rate under random placement), r = relative
  depth of the segment. Library-wide: S_j (same-copy profile), X_j (cross-copy profile, anchored to the different-cell
  control), pi in [0, pi_max]. Per cell: a_i (same-copy efficiency), lambda_i, integer copies per segment.

Fit: alternate (E) per-cell lambda, a and integer calls (depth Gaussian x coincidence likelihood) and (M) library S, X,
pi by Poisson ML over confidently called segments of lattice-consistent learning cells, until calls and profiles are
stable; then truth-free diagnostics and, if flagged, a refit seeded on the depth lattice (guard). See docs/METHOD.md.
"""
import os, sys, json, time
import numpy as np, pandas as pd
from scipy.special import gammaln
from .constants import BIN, is_x
from .sphase import excess_segment_z, read_nseg

# chrX arm segments (GRCh37 / hs37d5 coordinates; pseudo-autosomal regions and the centromere left out)
CHRX_GRCH37 = [(3_500_000, 6_000_000), (8_500_000, 58_000_000), (62_000_000, 88_000_000), (92_000_000, 154_500_000)]
OMIN, OMAX = 8, 400          # non-contained o-bins and contained lengths used as channels
DEPTH_LEARN_RMS = 0.3        # guard refit: learning cells must have depth-lattice rms below this


def add_call_parser(sp):
    p = sp.add_parser("call", help="fit the library and call absolute copy number per cell and segment")
    g = p.add_argument_group("inputs")
    g.add_argument("--arrays", required=True, help="array directory from `tn5linx build`")
    g.add_argument("--segments", required=True, help="segments (.parquet or .tsv): cell, chrom, start_pos, end_pos "
                   "[, r, sig_r, use, amp, k_call]; see README")
    g.add_argument("--out", required=True, help="output prefix: <out>_cells.tsv, _segments.parquet, _params.npz, ...")
    g.add_argument("--cells", default=None, help="TSV with a 'cell' column: call only these cells (default: all cells of "
                   "the arrays). Needed if the array directory has no cells.tsv; then it must list the cells in array order")
    g.add_argument("--labels", default=None, help="optional TSV with columns cell and --label-col (e.g. FACS gate)")
    g.add_argument("--label-col", default="label", help="label column of --labels (default 'label')")
    g.add_argument("--ctl", default=None, help="control npz of the main channels (default <arrays>/X_fu.npz)")
    g.add_argument("--ov-file", default=None, help="small-overlap pairs + control (default <arrays>/OV.npz)")
    g.add_argument("--params", default=None, help="fixed library parameters (<run>_params.npz): no M step, no guard refit")
    g = p.add_argument_group("learning set")
    g.add_argument("--learn-exclude", default="none", choices=["none", "auto", "labels"],
                   help="cells excluded from learning the library parameters (all cells are called). none: learn from all "
                        "cells passing --learn-rms; auto: label-free S-phase exclusion from --nseg; labels: --exclude-labels")
    g.add_argument("--nseg", default=None, help="--learn-exclude auto: per-cell fine segment counts (TSV cell, nseg) or a "
                   "per-cell segmentation whose rows are counted per cell")
    g.add_argument("--auto-z", type=float, default=3.0, help="--learn-exclude auto: exclude cells with robust z above this")
    g.add_argument("--auto-floor-pct", type=float, default=1.0,
                   help="--learn-exclude auto: percentile of nseg used as the floor of the excess (default 1)")
    g.add_argument("--exclude-labels", default="S,earlyS,midS,lateS", help="--learn-exclude labels: comma list")
    g.add_argument("--learn-rms", type=float, default=0.2, help="max lattice RMS (lambda_snap r - k) of learning cells")
    g.add_argument("--consensus-label", default=None, help="cells absent from --segments get the modal segmentation of the "
                   "cells with this label (default: of all cells that have segments)")
    g = p.add_argument_group("model")
    g.add_argument("--maxit", type=int, default=8); g.add_argument("--kmax", type=int, default=12)
    g.add_argument("--pi-max", type=float, default=0.3, help="upper bound of pi")
    g.add_argument("--pi-init", type=float, default=0.1, help="starting pi")
    g.add_argument("--pi-freeze-iters", type=int, default=2, help="first n M steps keep pi at --pi-init")
    g.add_argument("--fix-pi", type=float, default=None, help="fix pi instead of fitting it")
    g.add_argument("--ov", default="-4:7", help="small-overlap channels lo:hi (one channel per o x orientation); 'none' = off")
    g.add_argument("--anchor", default="ctl", choices=["ctl", "none"],
                   help="ctl: X fixed per channel to the different-cell control (channels with >= 1000 control pairs)")
    g.add_argument("--chrx-segments", default="grch37", help="chrX segments added for every cell: grch37 (4 arm segments), "
                   "none, or a BED file (chrom start end)")
    g = p.add_argument_group("diagnostics / guard")
    g.add_argument("--guard", default="refit", choices=["refit", "flag", "none"],
                   help="none = skip diagnostics; flag = compute and flag; refit = also refit seeded on the depth lattice when flagged")
    g.add_argument("--guard-kappa", type=float, default=0.03, help="flag if |kappa_free / kappa_ctl - 1| exceeds this")
    g.add_argument("--guard-dev", type=float, default=0.03, help="flag if the median per-channel |log X_free / X_ctl| exceeds this")
    g.add_argument("--guard-depth", type=float, default=0.35, help="flag if depth_agree (share of cells whose lambda_snap is "
                   "within 7.5 %% of the depth lattice) is below this (chance ~0.21)")
    g = p.add_argument_group("resampling (benchmarks)")
    g.add_argument("--thin", type=float, default=1.0, help="keep molecules with probability p (pairs with p^2)")
    g.add_argument("--half", type=int, default=-1, help="0 / 1: use only even / odd Mb of the genome")
    g.add_argument("--seed", type=int, default=1)
    p.add_argument("--quiet", action="store_true")


def _read_table(path):
    return pd.read_parquet(path) if str(path).endswith(".parquet") else pd.read_csv(path, sep="\t", keep_default_na=False,
                                                                                    na_values=["", "nan", "NaN", "NA"])


def call(args):
    T0 = time.time()

    def log(*a):
        if not args.quiet: print("[%6.0fs]" % (time.time() - T0), *a, flush=True)

    D = args.arrays
    # ------------------------------------------------------------------ cells and labels
    if os.path.exists(f"{D}/cells.tsv"):
        acells = pd.read_csv(f"{D}/cells.tsv", sep="\t", dtype=str, keep_default_na=False).cell.tolist()
    else:
        if not args.cells: raise SystemExit("the array directory has no cells.tsv: give --cells (in array order)")
        acells = pd.read_csv(args.cells, sep="\t", dtype=str, keep_default_na=False).cell.tolist()
    keepc = None
    if args.cells and os.path.exists(f"{D}/cells.tsv"):
        want = set(pd.read_csv(args.cells, sep="\t", dtype=str, keep_default_na=False).cell)
        keepc = np.array([i for i, c in enumerate(acells) if c in want], np.int64)
        if len(keepc) == len(acells): keepc = None
    cells = pd.DataFrame(dict(cell=acells))
    if args.labels:
        L = pd.read_csv(args.labels, sep="\t", dtype=str, keep_default_na=False)
        if args.label_col not in L.columns: raise SystemExit("--labels has no column " + args.label_col)
        cells["label"] = cells.cell.map(L.drop_duplicates("cell").set_index("cell")[args.label_col]).fillna("").astype(str)
    else:
        cells["label"] = ""
    if args.learn_exclude == "labels" and not args.labels: raise SystemExit("--learn-exclude labels needs --labels")
    if args.learn_exclude == "auto" and not args.nseg: raise SystemExit("--learn-exclude auto needs --nseg")
    NC = len(cells)
    bins = pd.read_parquet(f"{D}/bins.parquet")
    NB = len(bins)
    N = np.load(f"{D}/N_fu.npy").astype(np.float64)
    E = np.load(f"{D}/E_fu.npy", mmap_mode="r")
    Hz = np.load(f"{D}/H_fu.npz")
    hc, hb, hch, hn = Hz["cell"].astype(np.int64), Hz["bin"].astype(np.int64), Hz["ch"].astype(np.int64), Hz["n"].astype(np.int64)
    if N.shape[0] != NC: raise SystemExit("cell list (%d) does not match the arrays (%d cells)" % (NC, N.shape[0]))
    CTab = pd.read_parquet(f"{D}/chan_fu.parquet")
    NCH0 = len(CTab)
    # ---- small-overlap channels (cls 'ov'), appended after the raw channels
    OVLO = OVHI = None; OVZ = None
    ov_file = args.ov_file or f"{D}/OV.npz"
    if args.ov != "none":
        OVLO, OVHI = [int(x) for x in args.ov.split(":")]
        OVZ = np.load(ov_file)
        olo_f, ohi_f = int(OVZ["OLO"]), int(OVZ["OHI"])
        assert olo_f <= OVLO <= OVHI <= ohi_f, "ov range not in the ov file"
        E8 = int(CTab.index[(CTab.cls == "nc") & (CTab.lo == 8) & (CTab.hi == 8)][0])
        E8 = int(CTab.e.values[E8])                       # exposure column of o = 8 == E1 (one o value)
        add = [dict(ch=NCH0 + (o - OVLO) * 2 + d, name="ov%d%s" % (o, "cd"[d]), e=E8, d=d, cls="ov", lo=o, hi=o, glo=0, ghi=0)
               for o in range(OVLO, OVHI + 1) for d in (0, 1)]
        CTab = pd.concat([CTab, pd.DataFrame(add)[CTab.columns]], ignore_index=True)
        oo = OVZ["o"].astype(np.int64); mo = (oo >= OVLO) & (oo <= OVHI)
        hc = np.concatenate([hc, OVZ["cell"][mo].astype(np.int64)]); hb = np.concatenate([hb, OVZ["bin"][mo].astype(np.int64)])
        hch = np.concatenate([hch, NCH0 + (oo[mo] - OVLO) * 2 + OVZ["d"][mo].astype(np.int64)])
        hn = np.concatenate([hn, OVZ["n"][mo].astype(np.int64)])
    if keepc is not None:                              # subset of the array's cells, indices remapped
        remap = np.full(len(cells), -1, np.int64); remap[keepc] = np.arange(len(keepc))
        cells = cells.iloc[keepc].reset_index(drop=True); NC = len(cells); N = N[keepc]
        m = remap[hc] >= 0; hc, hb, hch, hn = remap[hc[m]], hb[m], hch[m], hn[m]
        E = np.asarray(E[keepc]) if E.shape[0] != NC else E
    rng = np.random.default_rng(args.seed)
    label = cells.label.values.astype(str)

    # ------------------------------------------------------------------ channels
    # raw channels -> model channels: orientation split, X tied across the two orientations (discordant fraction of
    # cross-copy pairs fixed at 0.5: exposure x 0.5 each), S free per orientation.
    cls_, lo_, hi_, glo_, d_ = CTab.cls.values, CTab.lo.values, CTab.hi.values, CTab.glo.values, CTab.d.values
    selr = ((cls_ == "nc") & (lo_ >= OMIN) & (hi_ <= OMAX)) | ((cls_ == "c") & (hi_ <= OMAX)) | (cls_ == "sh") | (cls_ == "ov")
    grpr = np.zeros(len(CTab), np.int64); grp_names = ["all"]
    key_r = np.array(["%s_%d_%d_%d" % (c, l, h, g) for c, l, h, g in zip(cls_, lo_, hi_, glo_)])
    mkey = np.array([k + "cd"[d] for k, d in zip(key_r, d_)])
    sel_keys = list(dict.fromkeys(mkey[selr]))
    kpos = {k: i for i, k in enumerate(sel_keys)}
    RAW2CH = np.array([kpos.get(k, -1) if sr else -1 for k, sr in zip(mkey, selr)])
    J = len(sel_keys)
    first = np.array([np.where(RAW2CH == j)[0][0] for j in range(J)])
    GRP = grpr[first]; NG = len(grp_names)
    CH_E = CTab.e.values[first]                        # exposure column of each model channel
    HFAC = np.full(J, 0.5)
    xkeys = list(dict.fromkeys(key_r[first])); XIDX = np.array([xkeys.index(k) for k in key_r[first]]); NX = len(xkeys)
    ch_name = np.array(sel_keys); ch_cls = cls_[first]; ch_lo = lo_[first]; ch_hi = hi_[first]; ch_glo = glo_[first]
    ch_d = d_[first]
    SMASK = np.ones(J)
    first_of_x = np.array([np.where(XIDX == x)[0][0] for x in range(NX)])
    log("channels", J, "X params", NX, list(ch_name[:4]), "...")
    hch = RAW2CH[hch]; m = hch >= 0; hc, hb, hch, hn = hc[m], hb[m], hch[m], hn[m]
    FIXX = None
    # ---- different-cell control per tied X parameter (used by the diagnostics; the anchor with --anchor ctl).
    CTL_FILE = args.ctl or f"{D}/X_fu.npz"
    CTL_OK = os.path.exists(CTL_FILE)
    XCTL_X = ANCH_X = KSEL = XCTL_N = None; KCTL = np.nan
    if CTL_OK:
        Zc = np.load(CTL_FILE)
        hf_ = 0.5
        xh_raw = np.zeros(len(CTab)); xe_raw = np.zeros(len(CTab))
        xh_raw[:NCH0] = Zc["XH"].astype(float); xe_raw[:NCH0] = Zc["XE"][CTab.e.values[:NCH0]].astype(float) * hf_
        if OVZ is not None:
            xo = OVZ["XH"][OVLO - int(OVZ["OLO"]):OVHI - int(OVZ["OLO"]) + 1].astype(float)        # [o, d]
            xh_raw[NCH0:] = xo.reshape(-1); xe_raw[NCH0:] = float(OVZ["XE1"]) * hf_
        xh_x = np.zeros(NX); xe_x = np.zeros(NX)
        for rr_, j_ in enumerate(RAW2CH):
            if j_ >= 0: xh_x[XIDX[j_]] += xh_raw[rr_]; xe_x[XIDX[j_]] += xe_raw[rr_]
        XCTL_X = np.where(xe_x > 0, xh_x / np.maximum(xe_x, 1e-30), np.nan)          # per tied X parameter
        XCTL_N = xh_x
        ANCH_X = (xh_x >= 1000) & np.isfinite(XCTL_X)
        KSEL = (ch_cls == "nc") & (ch_lo >= 45) & (ch_hi <= 400)                       # kappa channels (model channels)
        ks_x = np.isin(np.arange(NX), XIDX[KSEL])
        KCTL = xh_x[ks_x].sum() / xe_x[ks_x].sum()
        if args.anchor == "ctl":
            FIXX = "full"
        log("control", CTL_FILE, "kappa %.4f" % KCTL, "anchor", FIXX, "anchored X params", int(ANCH_X.sum()), "of", NX)
    else:
        assert args.anchor != "ctl", "no control file " + CTL_FILE

    def apply_xanchor(Xv):
        """project X onto the anchor: control values on the anchored parameters."""
        if FIXX is None: return Xv
        Xp = Xv[first_of_x].copy(); Xp[ANCH_X] = XCTL_X[ANCH_X]; return Xp[XIDX]

    # ------------------------------------------------------------------ thinning / half
    if args.half >= 0:
        keepb = ((bins.start.values // 1_000_000) % 2) == args.half
        N[:, ~keepb] = 0
        m = keepb[hb]; hc, hb, hch, hn = hc[m], hb[m], hch[m], hn[m]
    else:
        keepb = np.ones(NB, bool)
    p2 = args.thin ** 2
    if args.thin < 1:
        hn = rng.binomial(hn, p2); m = hn > 0; hc, hb, hch, hn = hc[m], hb[m], hch[m], hn[m]
        N = rng.binomial(N.astype(np.int64), args.thin).astype(np.float64)

    # ------------------------------------------------------------------ segments
    S0 = _read_table(args.segments)
    S0 = S0.rename(columns={"start": "start_pos", "end": "end_pos"})
    S0["cell"] = S0.cell.astype(str)
    S0 = S0[S0.cell.isin(set(cells.cell))]
    for c, dv in (("r", np.nan), ("sig_r", np.nan), ("use", True), ("amp", False)):
        if c not in S0.columns: S0[c] = dv
    S0["use"] = S0.use.astype(bool); S0["amp"] = S0.amp.astype(bool)
    cols = ["cell", "chrom", "start_pos", "end_pos", "r", "sig_r", "use", "amp"]
    S0 = S0[cols + [c for c in ("k_call", "conf_pooled") if c in S0.columns]].rename(
        columns={"k_call": "k_ref", "conf_pooled": "conf_ref"})
    S0["chrom"] = S0.chrom.astype(str)
    have = set(S0.cell)
    ci = {c: i for i, c in enumerate(cells.cell)}
    missing = [c for c in cells.cell if c not in have]
    bchrom = bins.chrom.values.astype(str); bstart = bins.start.values; bend = bins.end.values
    AUTOS = [c for c in dict.fromkeys(bchrom) if not is_x(c)]
    XNAME = next((c for c in dict.fromkeys(bchrom) if is_x(c)), None)
    if missing:
        # consensus segmentation: runs of the modal k_ref over the reference cells
        if "k_ref" not in S0.columns:
            raise SystemExit("%d cells have no segments and the segment file has no k_call column for a consensus" % len(missing))
        if args.consensus_label:
            gcells = set(cells.cell[label == args.consensus_label])
        else:
            gcells = set(cells.cell[cells.cell.isin(have)])
        Sg = S0[S0.cell.isin(gcells) & S0.use]
        modal = {}
        for ch_, g in Sg.groupby("chrom"):
            for r_ in g.itertuples():
                for b0 in range(r_.start_pos, r_.end_pos, BIN):
                    modal.setdefault((ch_, b0), []).append(r_.k_ref)
        runs = []
        for ch_ in AUTOS:
            cur = None
            for b in np.where(bchrom == ch_)[0]:
                v = modal.get((ch_, bstart[b]))
                k = int(pd.Series(v).mode().iloc[0]) if v and len(v) >= 0.5 * len(gcells) else None
                if cur is not None and k == cur[3] and k is not None:
                    cur[2] = bend[b]
                else:
                    if cur is not None and cur[3] is not None: runs.append(tuple(cur))
                    cur = [ch_, bstart[b], bend[b], k]
            if cur is not None and cur[3] is not None: runs.append(tuple(cur))
        add = []
        for c in missing:
            for ch_, a_, b_, k in runs:
                add.append((c, ch_, a_, b_, np.nan, np.nan, True, False, k) + ((np.nan,) if "conf_ref" in S0.columns else ()))
        S0 = pd.concat([S0, pd.DataFrame(add, columns=list(S0.columns))], ignore_index=True)
        log("consensus segmentation for", len(missing), "cells:", len(runs), "segments")
    XS = []
    if args.chrx_segments == "grch37":
        XS = [(XNAME, a_, b_) for a_, b_ in CHRX_GRCH37] if XNAME is not None else []
    elif args.chrx_segments != "none":
        xb = pd.read_csv(args.chrx_segments, sep="\t", header=None, comment="#")
        XS = [(str(r_[0]), int(r_[1]), int(r_[2])) for r_ in xb.itertuples(index=False)]
    if XS:
        S0 = S0[S0.chrom != XNAME]
        add = []
        for c in cells.cell:
            for ch_, a_, b_ in XS:
                add.append(dict(cell=c, chrom=ch_, start_pos=a_, end_pos=b_, r=np.nan, sig_r=np.nan, use=True, amp=False))
        S0 = pd.concat([S0, pd.DataFrame(add)], ignore_index=True)
    S0 = S0.sort_values(["cell", "chrom", "start_pos"]).reset_index(drop=True)
    S0["ci"] = S0.cell.map(ci).astype(np.int64)
    NS = len(S0)
    # bin -> segment map
    segid = np.full((NC, NB), -1, np.int64)
    bidx = {}
    for ch_ in np.unique(bchrom):
        w = np.where(bchrom == ch_)[0]; bidx[ch_] = (w, bstart[w])
    for g, r_ in enumerate(S0[["ci", "chrom", "start_pos", "end_pos"]].itertuples(index=False)):
        if r_.chrom not in bidx: continue
        w, st = bidx[r_.chrom]
        sl = w[(st >= r_.start_pos) & (st < r_.end_pos)]
        segid[r_.ci, sl] = g
    SEGC = S0.ci.values
    # aggregate
    Lc = bins.Lc.values
    Nseg = np.zeros(NS); Lseg = np.zeros(NS); Eseg = np.zeros((NS, E.shape[2])); Y = np.zeros((NS, J))
    for i in range(NC):
        g = segid[i]; ok = g >= 0
        np.add.at(Nseg, g[ok], N[i, ok]); np.add.at(Lseg, g[ok], Lc[ok] * keepb[ok])
        Ei = np.asarray(E[i])[ok] * p2
        if args.half >= 0: Ei = Ei * keepb[ok][:, None]
        np.add.at(Eseg, g[ok], Ei)
    g = segid[hc, hb]; ok = g >= 0
    np.add.at(Y, (g[ok], hch[ok]), hn[ok])
    Ys = Y; Es = Eseg[:, CH_E] * HFAC[None, :]           # per model channel (x 0.5 for one orientation)
    ISX = np.array([is_x(c) for c in S0.chrom.values], bool)
    # own-depth r, per-cell calibration to the scale of the given r (for chrX and consensus cells)
    own = np.zeros(NS)
    for i in range(NC):
        m = SEGC == i
        au = m & ~ISX & S0.use.values & ~S0.amp.values
        tot = Nseg[au].sum() / max(Lseg[au].sum(), 1)
        own[m] = (Nseg[m] / np.maximum(Lseg[m], 1)) / max(tot, 1e-12)
        ref = au & np.isfinite(S0.r.values.astype(float)) & (Lseg > 0)
        if ref.sum() >= 3:
            f = (S0.r.values[ref].astype(float) * Lseg[ref]).sum() / max((own[ref] * Lseg[ref]).sum(), 1e-12)
            own[m] *= f
    r0 = S0.r.values.astype(float)
    r = np.where(np.isfinite(r0), r0, own)
    sig = S0.sig_r.values.astype(float).copy()
    for i in range(NC):     # sig_r where missing: per-cell overdispersion from the segments that have one (default 3)
        m = SEGC == i
        ref = m & np.isfinite(sig) & (Nseg > 0) & S0.use.values
        phi = np.median(sig[ref] ** 2 * Nseg[ref]) if ref.sum() >= 3 else 3.0
        fill = m & ~np.isfinite(sig)
        sig[fill] = np.sqrt(max(phi, 1.0) / np.maximum(Nseg[fill], 1))
    USE = S0.use.values.astype(bool) & ~S0.amp.values.astype(bool) & (r >= 0.15) & (Lseg > 0)
    FITUSE = USE & ~ISX            # lambda = mean autosomal physical copies (chrX is called, and used in the M step)
    log("segments", NS, "used", int(USE.sum()), "pairs in channels", int(Ys.sum()), "molecules", int(Nseg.sum()))

    # ------------------------------------------------------------------ learning-eligible cells
    zex = np.full(NC, np.nan); auto_info = None
    if args.learn_exclude == "labels":
        learn_ok = ~np.isin(label, args.exclude_labels.split(","))
    elif args.learn_exclude == "auto":
        ns_ = read_nseg(args.nseg, cells.cell.values)
        zex, auto_info = excess_segment_z(ns_, N.sum(1), floor_pct=args.auto_floor_pct)
        learn_ok = np.isfinite(zex) & (zex <= args.auto_z)
        auto_info.update(z_max=args.auto_z, cells_without_nseg=int((~np.isfinite(ns_)).sum()),
                         excluded=int((np.isfinite(zex) & (zex > args.auto_z)).sum()))
        log("auto learning exclusion:", auto_info)
    else:
        learn_ok = np.ones(NC, bool)
    log("learning-eligible cells", int(learn_ok.sum()), "of", NC)

    # ------------------------------------------------------------------ model pieces
    def Ffun(c, th):
        """c: array of physical copies, th: pi (broadcast)."""
        c = np.maximum(c, 1.0)
        return 1 - 1 / (c + th)

    TH_RANGE = (0.0, args.pi_max)
    TINY = 1e-9
    ALPHA = 0.0

    def ll_terms(y, mu):
        return y * np.log(mu) - mu

    # ------------------------------------------------------------------ per-cell fit
    LGRID = np.exp(np.linspace(np.log(0.3), np.log(60), 90))

    def cell_fit(i, Sv, Xv, th, a0=1.0):
        m = np.where((SEGC == i))[0]
        mu_ = m[FITUSE[m]]
        out = dict(lam=np.nan, lo=np.nan, hi=np.nan, a=np.nan, edge=False, ll=np.nan, obs=0.0, exp=np.nan, npair=0.0)
        if len(mu_) < 2 or Ys[mu_].sum() < 1: return out
        y = Ys[mu_]; Nn = Nseg[mu_]; v = Es[mu_] * Xv[None, :]
        rr_ = r[mu_]
        Vg = np.zeros((len(mu_), NG))
        for gi in range(NG): Vg[:, gi] = v[:, GRP == gi].sum(1)
        sidx, jidx = np.nonzero(y > 0)
        ynz = y[sidx, jidx]; unz = Nn[sidx] * Sv[jidx]; vnz = v[sidx, jidx]; gnz = GRP[jidx]
        U = Nn.sum() * Sv.sum()

        def prof(lams, a_init):
            lams = np.atleast_1d(lams)
            c = lams[:, None] * rr_[None, :]                              # (L, s)
            Fg = Ffun(c[:, :, None], th[None, None, :])                    # (L, s, g)
            Wt = (Vg[None] * Fg).sum((1, 2))
            wnz = vnz[None, :] * Fg[:, sidx, gnz]                         # (L, nnz)
            a = np.full(len(lams), float(a_init))
            if U > 0:
                for _ in range(40):
                    den = a[:, None] * unz[None] + wnz + TINY
                    g1 = (ynz * unz / den).sum(1) - U
                    g2 = -(ynz * unz ** 2 / den ** 2).sum(1)
                    step = -g1 / np.minimum(g2, -1e-30)
                    a_new = np.clip(np.nan_to_num(a + step, nan=1.0, posinf=1e6), a * 0.1, a * 10 + 1e-12)
                    conv = np.max(np.abs(a_new - a) / np.maximum(a, 1e-30)) < 1e-6
                    a = a_new
                    if conv: break
            else:
                a[:] = 0
            mu = a[:, None] * unz[None] + wnz + TINY
            ll = (ynz * np.log(mu)).sum(1) - a * U - Wt
            return ll, a
        ll, aa = prof(LGRID, a0)
        k = int(np.argmax(ll))
        if k == 0 or k == len(LGRID) - 1:
            out.update(edge=True)
        x0 = np.log(LGRID[k]); step = np.log(LGRID[1] / LGRID[0]); ak = aa[k]
        for _ in range(3):                                  # local 7-point grids
            xs = x0 + np.linspace(-step, step, 7)
            lv, av = prof(np.exp(xs), ak)
            q = int(np.argmax(lv)); x0 = xs[q]; ak = av[q]; step = step / 3
        xs = x0 + np.array([-1, 0, 1]) * max(step, 0.002)
        lv, av = prof(np.exp(xs), ak)
        c2 = (lv[0] - 2 * lv[1] + lv[2]) / (xs[1] - xs[0]) ** 2       # d2 LL / d(log lambda)^2
        if c2 < 0:
            xv = xs[1] - (lv[2] - lv[0]) / (2 * (xs[1] - xs[0])) / c2   # parabola vertex
            if abs(xv - xs[1]) < step: x0 = xv
        lam = float(np.exp(x0))
        llh, ah = prof(lam, ak); llh = float(llh[0]); ah = float(ah[0])
        # 95% CI from the profile curvature, widened to the coarse-grid profile if that is wider
        sd = 1 / np.sqrt(-c2) if c2 < 0 else np.inf
        lo_ci, hi_ci = float(np.exp(x0 - 1.96 * sd)), float(np.exp(x0 + 1.96 * sd))
        inside = LGRID[ll >= llh - 1.92]
        if len(inside):
            lo_ci = min(lo_ci, float(inside.min())) if inside.min() < lam else lo_ci
            hi_ci = max(hi_ci, float(inside.max())) if inside.max() > lam else hi_ci
        if out["edge"]: lo_ci = hi_ci = np.nan
        out.update(lam=lam, lo=lo_ci, hi=hi_ci, a=ah, ll=llh, obs=float(y.sum()), npair=float(y.sum()))
        c = lam * rr_
        mu = ah * Nn[:, None] * Sv[None, :] + v * Ffun(c[:, None], th[GRP][None, :])
        out["exp"] = float(mu.sum())
        out["disp"] = float(((y - mu) ** 2 / np.maximum(mu, 1e-9))[mu > 1].sum() / max((mu > 1).sum() - 2, 1))
        return out

    def seg_ll(y, u, v, ks, thv):
        """Coincidence log-likelihood per segment (rows of y) for each physical copy number in ks."""
        ks = np.asarray(ks, float)
        Fk = Ffun(ks[:, None], thv[None, :])                           # (K, g)
        sidx, jidx = np.nonzero(y > 0)
        yn = y[sidx, jidx]; un = u[sidx, jidx]; vn = v[sidx, jidx]
        mu = un[:, None] + vn[:, None] * Fk[:, GRP[jidx]].T + TINY      # (nnz, K)
        out = np.zeros((len(y), len(ks)))
        np.add.at(out, sidx, yn[:, None] * np.log(mu))
        Vg = np.stack([v[:, GRP == g].sum(1) for g in range(NG)], 1)     # (s, g)
        out -= u.sum(1)[:, None] + Vg @ Fk.T
        return out

    def calls_for_cell(i, fit, Sv, Xv, th, kmax):
        """Integer physical copies per segment of cell i: depth Gaussian x coincidence likelihood."""
        m = np.where(SEGC == i)[0]
        lam, a = fit["lam"], fit["a"]
        if not np.isfinite(lam): return None
        sl = (fit["hi"] - fit["lo"]) / (2 * 1.96) if np.isfinite(fit["hi"]) else 0.1 * lam
        rr_ = r[m]; kc = lam * rr_
        HI = ~(kc <= 30)                                   # depth-only calls above k = 30 (1 - 1/c saturates)
        K = int(max(kmax, np.nanmax(kc[~HI]) * 1.6 + 6)) if (~HI).any() else kmax
        ks = np.arange(0, K + 1)
        s2 = (kc * sig[m]) ** 2 + (rr_ * sl) ** 2 + 0.02 ** 2
        dep = -(ks[None, :] - kc[:, None]) ** 2 / (2 * s2[:, None])
        y = Ys[m]; u = a * Nseg[m][:, None] * Sv[None, :]; v = Es[m] * Xv[None, :]
        co = seg_ll(y, u, v, ks, th)
        co[:, 0] = co[:, 1]
        tot = dep + co
        kcall = tot.argmax(1)
        best = tot[np.arange(len(m)), kcall]
        nb_ = np.full(len(m), -np.inf)
        for d in (-1, 1):
            kk = np.clip(kcall + d, 0, K); okk = (kcall + d >= 0) & (kcall + d <= K)
            nb_ = np.where(okk, np.maximum(nb_, tot[np.arange(len(m)), kk]), nb_)
        conf = (best - nb_) / np.log(10)
        kcall = np.where(HI, np.round(np.nan_to_num(kc, nan=0)).astype(int), kcall); conf = np.where(HI, np.nan, conf)
        # segment-only coincidence estimate (continuous k)
        kg = np.exp(np.linspace(0, np.log(300), 120))
        cg = seg_ll(y, u, v, kg, th)
        kb = cg.argmax(1); cmax = cg[np.arange(len(m)), kb]
        inside = cg >= cmax[:, None] - 1.92
        klo = np.where(inside.any(1), kg[np.argmax(inside, 1)], np.nan)
        khi = np.where(inside.any(1), kg[len(kg) - 1 - np.argmax(inside[:, ::-1], 1)], np.nan)
        # coincidence-only log10 odds of the call vs its better neighbour
        kq = np.minimum(kcall, K)
        lo_ = np.where(kq > 1, co[np.arange(len(m)), np.maximum(kq - 1, 0)], -np.inf)   # k = 0 and 1 are identical
        hi_ = np.where(kq < K, co[np.arange(len(m)), np.minimum(kq + 1, K)], -np.inf)
        cconf = (co[np.arange(len(m)), kq] - np.maximum(lo_, hi_)) / np.log(10)
        cconf = np.where(HI, np.nan, cconf)
        exp_call = (u + v * Ffun(np.maximum(kcall, 1)[:, None].astype(float), th[GRP][None, :])).sum(1)
        return dict(seg=m, k_cont=kc, k_call=kcall, conf=conf, conf_coinc=cconf, k_coinc=kg[kb], k_coinc_lo=klo,
                    k_coinc_hi=khi, obs=y.sum(1), exp=exp_call)

    def lattice_snap(i, fit, Sv, Xv, th):
        """lambda maximising coincidence LL (a fixed) + depth lattice term, within +-25% of the coincidence lambda."""
        m = np.where(SEGC == i)[0]; mu_ = m[FITUSE[m]]
        if not np.isfinite(fit["lam"]) or len(mu_) < 2: return np.nan, np.nan
        rr_ = r[mu_]; s_ = np.maximum(fit["lam"] * rr_ * sig[mu_], 0.05)
        lams = fit["lam"] * np.exp(np.linspace(np.log(0.75), np.log(1.25), 161))
        y = Ys[mu_]; Nn = Nseg[mu_]; v = Es[mu_] * Xv[None, :]
        a = fit["a"] if np.isfinite(fit["a"]) else 0.0
        sidx, jidx = np.nonzero(y > 0)
        ynz = y[sidx, jidx]; unz = a * Nn[sidx] * Sv[jidx]; vnz = v[sidx, jidx]; gnz = GRP[jidx]
        Vg = np.stack([v[:, GRP == gg].sum(1) for gg in range(NG)], 1)
        c = lams[:, None] * rr_[None, :]                                    # (L, s)
        Fg = Ffun(c[:, :, None], th[None, None, :])                         # (L, s, g)
        llc = (ynz[None] * np.log(unz[None] + vnz[None] * Fg[:, sidx, gnz] + TINY)).sum(1) - a * (Nn.sum() * Sv.sum()) \
            - (Vg[None] * Fg).sum((1, 2))
        lowk = fit["lam"] * rr_ < 60                                          # no lattice information above ~60 copies
        kk = np.arange(0, int(c[:, lowk].max() + 4) if lowk.any() else 4)
        lat = np.log(np.exp(-(c[:, lowk, None] - kk[None, None, :]) ** 2 / (2 * s_[None, lowk, None] ** 2)).sum(2) + 1e-300).sum(1)
        tot = llc + lat
        q = int(np.argmax(tot))
        return float(lams[q]), float(llc.max() - llc[q])

    # ------------------------------------------------------------------ library (M) step
    def m_step(cells_ok, kcall_seg, Sv, Xv, th, avec, n_em=150, fit_theta=True):
        """Poisson ML of S, X (per channel), pi and a (per cell) on segments with integer physical copies."""
        g = np.where(cells_ok[SEGC] & np.isfinite(kcall_seg) & (kcall_seg >= 1) & USE)[0]
        avec = np.where(np.isfinite(avec) & (avec > 0) & (avec < 1e6), avec, 1.0)
        # segments of one cell with the same integer state are pooled: a sum of Poissons is Poisson
        key = SEGC[g] * 10000 + kcall_seg[g].astype(np.int64)
        uk, inv = np.unique(key, return_inverse=True)
        y = np.zeros((len(uk), J)); e = np.zeros((len(uk), J))
        np.add.at(y, inv, Ys[g]); np.add.at(e, inv, Es[g])
        Nn = np.bincount(inv, weights=Nseg[g], minlength=len(uk))
        cc = (uk % 10000).astype(float); cid = (uk // 10000).astype(np.int64)
        if Sv.max() < 1e-5:          # first M step: S from the residual excess over the cross-copy term
            F = Ffun(cc[:, None], th[GRP][None, :]); u0 = (avec[cid] * Nn)
            Sv = np.maximum(y.sum(0) - (e * F * Xv[None, :]).sum(0), 0.02 * y.sum(0)) / max(u0.sum(), 1e-30) * SMASK

        def run(thv, Sv, Xv, avec, n):
            F = Ffun(cc[:, None], thv[GRP][None, :])
            w0 = e * F
            for it in range(n):
                u0 = (avec[cid] * Nn)[:, None]
                mu = u0 * Sv[None, :] + w0 * Xv[None, :] + TINY
                q = y / mu
                Sv = Sv * (q * u0).sum(0) / np.maximum(u0.sum(), 1e-30)
                num = np.bincount(cid, weights=Nn * (q * Sv[None, :]).sum(1), minlength=NC)
                den = np.bincount(cid, weights=Nn * Sv.sum(), minlength=NC)
                avec = np.where(den > 0, avec * num / np.maximum(den, 1e-30), avec)
                sc = np.median(avec[cells_ok & (den > 0)]); avec = avec / sc; Sv = Sv * sc
                Xp = Xv[first_of_x] * np.bincount(XIDX, weights=(q * w0).sum(0), minlength=NX) / \
                    np.maximum(np.bincount(XIDX, weights=w0.sum(0), minlength=NX), 1e-30)
                Xv = Xp[XIDX]                          # X tied across orientations
                Xv = apply_xanchor(Xv)
            u0 = (avec[cid] * Nn)[:, None]
            mu = u0 * Sv[None, :] + w0 * Xv[None, :] + TINY
            return ll_terms(y, mu).sum(), Sv, Xv, avec
        if fit_theta:
            lo, hi = TH_RANGE
            for gi in range(NG):
                gr = (np.sqrt(5) - 1) / 2; x0, x1 = lo, hi
                cache = {}

                def f(x):
                    tv = th.copy(); tv[gi] = x
                    if x not in cache: cache[x] = run(tv, Sv.copy(), Xv.copy(), avec.copy(), 40)
                    return cache[x][0]
                for _ in range(18):
                    xa = x1 - gr * (x1 - x0); xb = x0 + gr * (x1 - x0)
                    if f(xa) > f(xb): x1 = xb
                    else: x0 = xa
                th = th.copy(); th[gi] = (x0 + x1) / 2
        ll, Sv, Xv, avec = run(th, Sv, Xv, avec, n_em)
        return Sv, Xv, th, avec, ll, len(g)   # number of segments behind the (cell, k) rows

    # ------------------------------------------------------------------ initial values
    if args.params:
        P = np.load(args.params, allow_pickle=True)
        Sv, Xv, th = P["S"], P["X"], P["theta"]
        assert float(P["alpha"]) == 0.0 if "alpha" in P else True, "only Poisson parameter files are supported"
        assert list(P["channels"]) == list(ch_name), "channel set differs from --params"
        iters = 1
    else:
        # X = control (anchored) or 1, pi = --pi-init, S ~ 0 (learned in the first M step)
        Xv = np.ones(J); th = np.full(NG, args.pi_init)
        if args.fix_pi is not None: th = np.full(NG, args.fix_pi)
        if FIXX is not None: Xv = np.where(np.isfinite(XCTL_X[XIDX]), XCTL_X[XIDX], 1.0); Xv = apply_xanchor(Xv)
        Sv = np.full(J, 1e-6) * SMASK
        iters = args.maxit
    avec = np.ones(NC)
    init_mask = np.ones(J, bool)
    if not args.params:
        # first E step uses chance-like channels only (14-26 and >= 45 bp), S = 0
        init_mask = ((ch_cls == "nc") & (ch_lo >= 14) & (ch_hi <= 26)) | ((ch_cls != "sh") & (ch_lo >= 45))

    def e_step(Sx, Xx, thx, final=False, mask=None):
        """Per cell: continuous lambda, lattice-refined lambda_snap, integer calls at lambda_snap (joint MAP; used for
        learning and as the main call); with final=True also the calls at the continuous lambda."""
        nonlocal Ys, Es
        Ys_full, Es_full = Ys, Es
        if mask is not None:
            Ys = Ys_full * mask[None, :]; Es = Es_full * mask[None, :]; Sx = Sx * mask
        FITS, CALLS, CCONT = [], {}, {}
        kseg = np.full(NS, np.nan); rms = np.full(NC, np.nan)
        try:
            for i in range(NC):
                f_ = cell_fit(i, Sx, Xx, thx, avec[i])
                if np.isfinite(f_["lam"]):
                    if np.isfinite(f_["a"]) and 1e-8 < f_["a"] < 1e6: avec[i] = f_["a"]
                    snap, dsnap = lattice_snap(i, f_, Sx, Xx, thx)
                    f_["snap"], f_["dsnap"] = snap, dsnap
                    fs = dict(f_)
                    if np.isfinite(snap):
                        fs["lam"] = snap; fs["lo"] = f_["lo"] * snap / f_["lam"]; fs["hi"] = f_["hi"] * snap / f_["lam"]
                    cl = calls_for_cell(i, fs, Sx, Xx, thx, args.kmax)
                    CALLS[i] = cl; kseg[cl["seg"]] = cl["k_call"]
                    q = USE[cl["seg"]] & ~ISX[cl["seg"]]
                    if q.sum() >= 3:
                        w = Lseg[cl["seg"]][q]
                        rms[i] = np.sqrt((w * (cl["k_cont"][q] - cl["k_call"][q]) ** 2).sum() / w.sum())
                    if final: CCONT[i] = calls_for_cell(i, f_, Sx, Xx, thx, args.kmax)
                else:
                    f_["snap"], f_["dsnap"] = np.nan, np.nan
                FITS.append(f_)
        finally:
            Ys, Es = Ys_full, Es_full
        return FITS, CALLS, CCONT, kseg, rms

    def alternate(Sv, Xv, th, iters, dscale=None, depth_iters=0, tag="main"):
        """E step (per-cell lambda, lambda_snap, joint-MAP calls), M step (S, X, pi, a), until stable; then the final
        E step. dscale (per-cell lambda on the depth lattice) replaces the learning-set calls by round(dscale r) for the
        first depth_iters M steps (guard refit)."""
        nonlocal avec
        hist = []
        prev_k = None
        GOODX = None
        for it in range(iters):
            FITS, CALLS, CCONT, kseg, rms = e_step(Sv, Xv, th, final=False,
                                                   mask=init_mask if (it == 0 and not init_mask.all()) else None)
            lam = np.array([f["lam"] for f in FITS])
            if args.params:
                break
            confv = np.full(NS, np.nan)
            for i, cl in CALLS.items(): confv[cl["seg"]] = cl["conf"]
            cells_ok = learn_ok & np.isfinite(lam) & (rms < args.learn_rms)
            kfit = np.where(confv >= 1.0, kseg, np.nan)
            dsc = None
            if dscale is not None and it < depth_iters:
                dsc = dscale
            if dsc is not None:
                kd = np.round(dsc[SEGC] * r)
                okd_ = USE & ~ISX & np.isfinite(kd) & (kd >= 1)
                kfit = np.where(okd_, kd, np.nan)
                dr = np.full(NC, np.nan)
                for i in range(NC):
                    q = (SEGC == i) & okd_
                    if q.sum() >= 3:
                        w = Lseg[q]; dr[i] = np.sqrt((w * (dsc[i] * r[q] - kd[q]) ** 2).sum() / w.sum())
                cells_ok = learn_ok & np.isfinite(dsc) & (dr < DEPTH_LEARN_RMS)
                log(tag, "depth-lattice learning set: cells", int(cells_ok.sum()), "median depth rms", float(np.nanmedian(dr)))
            Sv_old, Xv_old = Sv.copy(), Xv.copy()
            Sv, Xv, th, avec, llM, nseg_fit = m_step(cells_ok, kfit, Sv, Xv, th, avec,
                                                     fit_theta=args.fix_pi is None and it >= args.pi_freeze_iters)
            Xv = np.maximum(Xv, 1e-8)
            if GOODX is None: GOODX = Ys.sum(0) >= 100
            dX = np.max(np.abs(np.log(Xv[GOODX] / np.maximum(Xv_old[GOODX], 1e-8)))) if GOODX.any() else 0.0
            if prev_k is not None:
                both = np.isfinite(prev_k) & np.isfinite(kseg) & USE
                chg = (Lseg[both] * (prev_k[both] != kseg[both])).sum() / Lseg[both].sum()
            else:
                chg = np.nan
            prev_k = kseg.copy()
            hist.append(dict(it=it, cells_learn=int(cells_ok.sum()), segs_learn=nseg_fit, llM=float(llM), theta=[float(t) for t in th],
                             dlogX=float(dX), frac_changed=float(chg), lam_med=float(np.nanmedian(lam)),
                             snap_med=float(np.nanmedian([f["snap"] for f in FITS])), depth_seeded=dsc is not None))
            log(tag, "iter", it, hist[-1])
            if it >= 3 and dX < 1e-2 and np.isfinite(chg) and chg < 1e-2:
                break
        if not args.params:
            FITS, CALLS, CCONT, kseg, rms = e_step(Sv, Xv, th, final=True)
            lam = np.array([f["lam"] for f in FITS])
        return dict(Sv=Sv, Xv=Xv, th=th, avec=avec.copy(), hist=hist, FITS=FITS, CALLS=CALLS, CCONT=CCONT, kseg=kseg, rms=rms, lam=lam)

    # ------------------------------------------------------------------ truth-free diagnostics
    LGD = np.round(np.arange(2.0, 18.0001, 0.005), 4)
    DL1 = np.full(NC, np.nan); DRMS1 = np.full(NC, np.nan)
    for i in range(NC):                       # depth-only lattice scale per cell
        q = (SEGC == i) & USE & ~ISX & (Lseg >= 2e6) & np.isfinite(r)
        if q.sum() < 3: continue
        cc_ = LGD[:, None] * r[q][None, :]; w = Lseg[q]
        rmsc = np.sqrt(((cc_ - np.round(cc_)) ** 2 * w[None, :]).sum(1) / w.sum())
        oc = (LGD >= 2.6) & (LGD < 5.2)
        qq = np.where(oc)[0][np.argmin(rmsc[oc])]
        DL1[i] = LGD[qq]; DRMS1[i] = rmsc[qq]

    def depth_diag(F):
        """per cell: nearest member of {lam_d1 x 2^k} to lambda_snap; on-lattice if within 7.5 %; depth rms at
        lambda_snap; Mb share of used autosomal segments with k_call = round(member x r)."""
        ls = np.array([f.get("snap", np.nan) for f in F["FITS"]])
        near = np.full(NC, np.nan); agree = np.full(NC, np.nan); drms = np.full(NC, np.nan); kcd = np.full(NC, np.nan)
        for i in range(NC):
            if not (np.isfinite(ls[i]) and np.isfinite(DL1[i])): continue
            mem = DL1[i] * 2.0 ** np.arange(-2, 4)
            nr = mem[np.argmin(np.abs(np.log(ls[i] / mem)))]
            near[i] = nr; agree[i] = float(abs(np.log(ls[i] / nr)) < np.log(1.075))
            q = (SEGC == i) & USE & ~ISX & (Lseg >= 2e6) & np.isfinite(r)
            x = ls[i] * r[q]; w = Lseg[q]
            drms[i] = np.sqrt(((x - np.round(x)) ** 2 * w).sum() / w.sum())
            q2 = (SEGC == i) & USE & ~ISX & np.isfinite(r) & np.isfinite(F["kseg"])
            if q2.sum(): kcd[i] = (Lseg[q2] * (F["kseg"][q2] == np.round(nr * r[q2]))).sum() / Lseg[q2].sum()
        ok = learn_ok & np.isfinite(agree)
        return dict(lam_d1=DL1, near=near, agree=agree, depth_rms=drms, kcall_depth=kcd,
                    summary=dict(depth_agree=float(np.mean(agree[ok])) if ok.any() else np.nan,
                                 kcall_depth_median=float(np.nanmedian(kcd[ok])) if ok.any() else np.nan,
                                 depth_rms_fit_median=float(np.nanmedian(drms[ok])) if ok.any() else np.nan,
                                 depth_rms_d1_median=float(np.nanmedian(DRMS1[ok])) if ok.any() else np.nan, cells=int(ok.sum())))

    def kappa_of(Xv):
        w = Es.sum(0)
        return float((Xv[KSEL] * w[KSEL]).sum() / max(w[KSEL].sum(), 1e-30))

    def ctl_dev(Xp, which="main"):
        """median |log(control rate / X)| over anchored X params: main = nc 14-400 + contained; ov = the ov channels"""
        cl_ = ch_cls[first_of_x]; lo__ = ch_lo[first_of_x]; hi__ = ch_hi[first_of_x]
        sel = (((cl_ == "nc") & (lo__ >= 14) & (hi__ <= 400)) | (cl_ == "c")) if which == "main" else (cl_ == "ov")
        sel = sel & ANCH_X
        return float(np.median(np.abs(np.log(XCTL_X[sel] / np.maximum(Xp[sel], 1e-30))))) if sel.any() else np.nan

    def ctl_diag(F, probe=True):
        """control agreement of the fit's X and of a free-X probe M step on the fit's final calls and learning set (X
        free; S, a and pi re-fitted): kappa ratio and per-channel deviation."""
        nonlocal FIXX
        if not CTL_OK: return {}
        out = dict(kappa_ctl=float(KCTL), kappa_fit=kappa_of(F["Xv"]), dev_fit=ctl_dev(F["Xv"][first_of_x]),
                   dev_fit_ov=ctl_dev(F["Xv"][first_of_x], "ov"), theta_fit=[float(t) for t in F["th"]])
        out["kappa_ratio_fit"] = out["kappa_fit"] / KCTL
        if probe and not args.params:
            confv = np.full(NS, np.nan)
            for i, cl in F["CALLS"].items(): confv[cl["seg"]] = cl["conf"]
            cells_ok = learn_ok & np.isfinite(F["lam"]) & (F["rms"] < args.learn_rms)
            if cells_ok.sum() >= 5:
                kfit = np.where(confv >= 1.0, F["kseg"], np.nan)
                F0 = FIXX; FIXX = None
                try:
                    Sx, Xx, thx, _, llx, nfit = m_step(cells_ok, kfit, F["Sv"].copy(), F["Xv"].copy(), F["th"].copy(),
                                                       F["avec"].copy(), n_em=150, fit_theta=args.fix_pi is None)
                finally:
                    FIXX = F0
                out.update(kappa_free=kappa_of(Xx), kappa_ratio=kappa_of(Xx) / KCTL, dev_free=ctl_dev(Xx[first_of_x]),
                           dev_free_ov=ctl_dev(Xx[first_of_x], "ov"), theta_free=[float(t) for t in thx], probe_cells=int(cells_ok.sum()))
        return out

    def diagnose(F, tag):
        if args.guard == "none": return None
        dd = depth_diag(F); cd = ctl_diag(F)
        kr = cd.get("kappa_ratio", cd.get("kappa_ratio_fit", np.nan)); dv = cd.get("dev_free", cd.get("dev_fit", np.nan))
        flags = dict(kappa=bool(np.isfinite(kr) and abs(kr - 1) > args.guard_kappa),
                     dev=bool(np.isfinite(dv) and dv > args.guard_dev),
                     depth=bool(np.isfinite(dd["summary"]["depth_agree"]) and dd["summary"]["depth_agree"] < args.guard_depth),
                     pi_bound=bool(args.fix_pi is None and
                                   (np.max(F["th"]) >= 0.95 * args.pi_max or np.min(F["th"]) <= 0.005)))
        D_ = dict(tag=tag, control=cd, depth=dd["summary"], flags=flags, n_flags=int(sum(flags.values())))
        log("diagnostics", tag, json.dumps(D_, default=float))
        return D_, dd

    def prof_ll(i, lams, Sv, Xv, th, a0):
        """Poisson profile log-likelihood of cell i at the given lambdas (a re-profiled)."""
        m = np.where((SEGC == i))[0]; mu_ = m[FITUSE[m]]
        if len(mu_) < 2 or Ys[mu_].sum() < 1: return np.full(len(lams), np.nan)
        y = Ys[mu_]; Nn = Nseg[mu_]; v = Es[mu_] * Xv[None, :]; rr_ = r[mu_]
        Vg = np.stack([v[:, GRP == gi].sum(1) for gi in range(NG)], 1)
        sidx, jidx = np.nonzero(y > 0)
        ynz = y[sidx, jidx]; unz = Nn[sidx] * Sv[jidx]; vnz = v[sidx, jidx]; gnz = GRP[jidx]
        U = Nn.sum() * Sv.sum()
        lams = np.asarray(lams, float)
        c = lams[:, None] * rr_[None, :]
        Fg = Ffun(c[:, :, None], th[None, None, :])
        Wt = (Vg[None] * Fg).sum((1, 2)); wnz = vnz[None, :] * Fg[:, sidx, gnz]
        a = np.full(len(lams), float(a0) if np.isfinite(a0) else 1.0)
        if U > 0:
            for _ in range(60):
                den = a[:, None] * unz[None] + wnz + TINY
                g1 = (ynz * unz / den).sum(1) - U; g2 = -(ynz * unz ** 2 / den ** 2).sum(1)
                a = np.clip(np.nan_to_num(a - g1 / np.minimum(g2, -1e-30), nan=1.0, posinf=1e6), a * 0.1, a * 10 + 1e-12)
        else:
            a[:] = 0
        return (ynz * np.log(a[:, None] * unz[None] + wnz + TINY)).sum(1) - a * U - Wt

    def guard_seed(F):
        """per-cell depth-lattice scale for the guard refit: the member of {lam_d1 x 2^k} with the highest coincidence
        likelihood under the fit's S, X (control-anchored) and pi."""
        dsc = np.full(NC, np.nan)
        for i in range(NC):
            if not np.isfinite(DL1[i]): continue
            mem = DL1[i] * 2.0 ** np.arange(-2, 4); mem = mem[(mem > LGRID[0]) & (mem < LGRID[-1])]
            ll = prof_ll(i, mem, F["Sv"], F["Xv"], F["th"], F["avec"][i])
            if np.isfinite(ll).any(): dsc[i] = mem[int(np.nanargmax(ll))]
        return dsc

    # ------------------------------------------------------------------ fit
    S_INIT, X_INIT, TH_INIT = Sv.copy(), Xv.copy(), th.copy()
    FIT = alternate(Sv, Xv, th, iters)
    DIAG, DDEP = (diagnose(FIT, "main") or (None, None))
    GUARD = dict(mode=args.guard, triggered=False, chosen="main")
    if args.guard == "refit" and DIAG is not None and DIAG["n_flags"] > 0 and not args.params:
        GUARD["triggered"] = True
        seed = guard_seed(FIT)
        log("guard: flags", DIAG["flags"], "-> refit seeded on the depth lattice; seed median", float(np.nanmedian(seed)))
        avec = np.ones(NC)
        FIT2 = alternate(S_INIT.copy(), X_INIT.copy(), TH_INIT.copy(), args.maxit, dscale=seed, depth_iters=2, tag="guard")
        DIAG2, DDEP2 = diagnose(FIT2, "guard")
        sc1 = (DIAG["n_flags"], -np.nan_to_num(DIAG["depth"]["depth_agree"], nan=-1))
        sc2 = (DIAG2["n_flags"], -np.nan_to_num(DIAG2["depth"]["depth_agree"], nan=-1))
        GUARD["alternative"] = DIAG2
        if sc2 < sc1:
            GUARD["alternative"] = DIAG; GUARD["chosen"] = "guard"; FIT, DIAG, DDEP = FIT2, DIAG2, DDEP2
        log("guard: chosen", GUARD["chosen"])
    Sv, Xv, th, avec, hist = FIT["Sv"], FIT["Xv"], FIT["th"], FIT["avec"], FIT["hist"]
    FITS, CALLS, CCONT, kseg, rms, lam = FIT["FITS"], FIT["CALLS"], FIT["CCONT"], FIT["kseg"], FIT["rms"], FIT["lam"]

    # ------------------------------------------------------------------ overdispersion check (Poisson vs NB)
    def nb_alpha():
        g = np.where(np.isfinite(kseg) & USE & (kseg >= 1))[0]
        y = Ys[g]; mu = avec[SEGC[g]][:, None] * Nseg[g][:, None] * Sv[None, :] + Es[g] * Xv[None, :] * \
            Ffun(np.maximum(kseg[g], 1)[:, None], th[GRP][None, :]) + TINY
        best = (0.0, (y * np.log(mu) - mu - gammaln(y + 1)).sum())
        for al in np.exp(np.linspace(np.log(1e-4), np.log(1.0), 41)):
            rr = 1 / al
            l = (gammaln(y + rr) - gammaln(rr) - gammaln(y + 1) + rr * np.log(rr / (rr + mu)) + y * np.log(mu / (rr + mu))).sum()
            if l > best[1]: best = (al, l)
        pois = (y * np.log(mu) - mu - gammaln(y + 1)).sum()
        pear = ((y - mu) ** 2 / mu)[mu > 1].sum() / max((mu > 1).sum(), 1)
        pch = ((y - mu) ** 2 / mu * (mu > 1)).sum(0) / np.maximum((mu > 1).sum(0), 1)
        return best[0], best[1] - pois, pear, pch
    alpha_hat, dll_nb, pearson, pear_ch = nb_alpha() if not args.params else (np.nan, np.nan, np.nan, np.full(J, np.nan))
    log("Poisson vs NB: alpha_hat %.4g, dLL %.1f, Pearson chi2/df (mu > 1) %.3f" % (alpha_hat, dll_nb, pearson))

    # ------------------------------------------------------------------ outputs
    rows = []
    for i in range(NC):
        f = FITS[i]; cl = CALLS.get(i)
        snap, dsnap = f.get("snap", np.nan), f.get("dsnap", np.nan)
        pc = pcont = pcc = np.nan
        cc_ = CCONT.get(i)
        if cl is not None:
            q = USE[cl["seg"]] & ~ISX[cl["seg"]]
            w = Lseg[cl["seg"]][q]
            if w.sum() > 0:
                pc = (w * cl["k_call"][q]).sum() / w.sum(); pcont = (w * cl["k_cont"][q]).sum() / w.sum()
                if cc_ is not None: pcc = (w * cc_["k_call"][q]).sum() / w.sum()
        rows.append(dict(cell=cells.cell[i], label=label[i], lam=f["lam"], lam_lo=f["lo"], lam_hi=f["hi"], lam_edge=f["edge"],
                         lam_snap=snap, dLL_snap=dsnap, a=f["a"], ploidy_call=pc, ploidy_cont=pcont, ploidy_call_contlam=pcc,
                         pairs=f["obs"], expected=f["exp"], disp=f.get("disp", np.nan), ll=f["ll"], N=Nseg[SEGC == i].sum(),
                         lattice_rms=rms[i] if i < len(rms) else np.nan, learn_eligible=bool(learn_ok[i]), z_excess=zex[i]))
    CT = pd.DataFrame(rows)
    CT["qc_pass"] = np.isfinite(CT.lam) & np.isfinite(CT.lam_lo) & np.isfinite(CT.lam_hi) & ~CT.lam_edge.astype(bool) & \
        (CT.lam_hi / CT.lam_lo < 1.3) & (CT.pairs >= 500)
    # cycle state: G1 / G2 labels where present, else lambda relative to the library's main (G1) mode
    lg = np.log(CT.lam.values)
    ok = np.isfinite(lg)
    hgrid = np.linspace(np.nanmin(lg[ok]), np.nanmax(lg[ok]), 400)
    kde = np.exp(-(hgrid[:, None] - lg[ok][None, :]) ** 2 / (2 * 0.05 ** 2)).sum(1)
    lam_mode = float(np.exp(hgrid[np.argmax(kde)]))
    rel = CT.lam.values / lam_mode
    g_inf = np.where(rel < np.sqrt(2) * 1.05, 1, np.where(rel < 2 * np.sqrt(2), 2, 4))
    lab = {"G1": 1, "G2": 2}
    CT["cycle_g"] = [lab.get(x, gi if x == "" else np.nan) for x, gi in zip(label, g_inf)]
    CT["cycle_src"] = ["label" if x in lab else ("other label" if x not in ("", "nan") else "lambda/mode") for x in label]
    CT["g_inferred"] = g_inf; CT["lam_mode"] = lam_mode
    CT["ploidy_G1eq"] = CT.ploidy_call / CT.cycle_g
    if DDEP is not None:          # per-cell depth-lattice diagnostics
        CT["lam_d1"] = DDEP["lam_d1"]; CT["lam_depth_near"] = DDEP["near"]; CT["depth_agree"] = DDEP["agree"]
        CT["depth_rms_fit"] = DDEP["depth_rms"]; CT["kcall_depth"] = DDEP["kcall_depth"]
    od = os.path.dirname(os.path.abspath(args.out)); os.makedirs(od, exist_ok=True)
    CT.to_csv(args.out + "_cells.tsv", sep="\t", index=False, float_format="%.6g")
    seg = S0[["cell", "chrom", "start_pos", "end_pos", "use", "amp"] + [c for c in ("k_ref", "conf_ref") if c in S0.columns]].copy()
    seg["r"] = r; seg["sig_r"] = sig; seg["Mb"] = Lseg / 1e6; seg["N"] = Nseg; seg["used"] = USE
    for c in ["k_cont", "k_call", "conf", "conf_coinc", "k_coinc", "k_coinc_lo", "k_coinc_hi", "obs", "exp"]:
        seg[c] = np.nan
    for i, cl in CALLS.items():
        for c in ["k_cont", "k_call", "conf", "conf_coinc", "k_coinc", "k_coinc_lo", "k_coinc_hi", "obs", "exp"]:
            seg.loc[cl["seg"], c] = cl[c]
    seg["k_call_contlam"] = np.nan; seg["conf_contlam"] = np.nan
    for i, cl in CCONT.items():
        seg.loc[cl["seg"], "k_call_contlam"] = cl["k_call"]; seg.loc[cl["seg"], "conf_contlam"] = cl["conf"]
    seg["cycle_g"] = CT.cycle_g.values[SEGC]
    seg["k_G1eq"] = seg.k_call / seg.cycle_g
    seg.to_parquet(args.out + "_segments.parquet")
    np.savez(args.out + "_params.npz", S=Sv, X=Xv, theta=th, alpha=ALPHA, channels=np.array(list(ch_name)), XIDX=XIDX,
             Xp=Xv[first_of_x], grp=GRP, grp_names=np.array(grp_names), bg="pi", model="mix")
    prof = pd.DataFrame(dict(channel=list(ch_name), cls=ch_cls, lo=ch_lo, hi=ch_hi, gap_lo=ch_glo, disc=ch_d, xidx=XIDX,
                             S=Sv, X=Xv, pearson=pear_ch, pairs=Ys.sum(0), exposure=Es.sum(0),
                             X_ctl=(XCTL_X[XIDX] if CTL_OK else np.nan), ctl_pairs=(XCTL_N[XIDX] if CTL_OK else np.nan),
                             anchored=((ANCH_X[XIDX] & (FIXX == "full")) if CTL_OK else False)))
    prof.to_csv(args.out + "_profiles.tsv", sep="\t", index=False, float_format="%.6g")
    from . import __version__
    meta = dict(tool="tn5linx", version=__version__, args=vars(args), pi=float(th[0]), alpha_hat=float(alpha_hat),
                dLL_nb=float(dll_nb), pearson=float(pearson), lam_mode=lam_mode, history=hist,
                x_anchor=(dict(mode=FIXX, ctl=CTL_FILE, kappa_ctl=float(KCTL), n_anchored=int(ANCH_X.sum())) if FIXX else None),
                ov=(dict(lo=OVLO, hi=OVHI, file=ov_file) if OVZ is not None else None), learn_exclude=args.learn_exclude,
                auto_exclusion=auto_info, learn_eligible=int(learn_ok.sum()),
                diagnostics=DIAG, guard=GUARD, cells=NC, runtime_s=time.time() - T0)
    meta["args"] = {k: v for k, v in meta["args"].items() if k != "func"}
    json.dump(meta, open(args.out + "_meta.json", "w"), indent=1, default=float)
    log("done", args.out, "median lambda", np.nanmedian(CT.lam), "pi", th)
