"""`tn5linx count`: run the window counter over the genome (parallel, resumable)."""
import os, json, time
import multiprocessing as mp
import numpy as np, pandas as pd
from .constants import WIN, N_CONTROL, CONTROL_SEED, default_chroms
from .genome import chrom_sizes, windows
from .count import count_window


def read_cell_list(path):
    """first column of a TSV (header 'cell' optional) -> list of barcodes"""
    d = pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False)
    v = d.iloc[:, 0].tolist()
    if v and v[0] in ("cell", "barcode"): v = v[1:]
    return v


def _job(a):
    try:
        return count_window(*a[0], **a[1])
    except Exception as e:                      # reported, the window stays missing (re-run resumes)
        return "FAIL %s %s: %r" % (a[0][6], a[0][7], e)


def _print(*a):
    print(*a, flush=True)


def run(args, log=_print):
    sizes = chrom_sizes(args.genome)
    chroms = args.chroms.split(",") if args.chroms else default_chroms(list(sizes))
    cells = read_cell_list(args.cells)
    if len(set(cells)) != len(cells): raise SystemExit("duplicate barcodes in " + args.cells)
    NC = len(cells)
    os.makedirs(os.path.join(args.out, "windows"), exist_ok=True)
    cmap = os.path.join(args.out, "cellmap.tsv")
    pd.DataFrame(dict(cell=cells, idx=np.arange(NC))).to_csv(cmap, sep="\t", header=False, index=False)
    if args.control_cells:
        ctl = read_cell_list(args.control_cells)
        pos = {c: i for i, c in enumerate(cells)}
        bad = [c for c in ctl if c not in pos]
        if bad: raise SystemExit("%d control cells not in --cells, e.g. %s" % (len(bad), bad[0]))
        XC = np.sort(np.array([pos[c] for c in ctl], np.int64))
    else:
        XC = np.sort(np.random.default_rng(CONTROL_SEED).permutation(NC)[:min(args.n_control, NC)])
    pd.DataFrame(dict(cell=[cells[i] for i in XC])).to_csv(os.path.join(args.out, "control_cells.tsv"), sep="\t", index=False)
    olo, ohi = [int(x) for x in args.ov.split(":")]
    W = windows(sizes, chroms, WIN)
    json.dump(dict(fragments=os.path.abspath(args.fragments), format=args.format, dedup=args.dedup, cells=NC,
                   control=len(XC), chroms=chroms, ov=[olo, ohi], windows=W),
              open(os.path.join(args.out, "count_meta.json"), "w"), indent=1)
    jobs = []
    for ch, wi, ws, we in W:
        out = os.path.join(args.out, "windows", "%s.%d.npz" % (ch, wi))
        if os.path.exists(out) and not args.force: continue
        jobs.append(((args.fragments, args.format, cmap, NC, XC, args.mask, ch, wi, sizes[ch], out),
                     dict(dedup=args.dedup, olo=olo, ohi=ohi)))
    log("count: %d cells, %d control cells, %d windows (%d to do), %d workers" % (NC, len(XC), len(W), len(jobs), args.jobs))
    t0 = time.time(); nfail = 0
    if args.jobs <= 1:
        it = map(_job, jobs)
    else:
        pool = mp.get_context("fork").Pool(args.jobs, maxtasksperchild=1)
        it = pool.imap_unordered(_job, jobs)
    for k, msg in enumerate(it):
        nfail += msg.startswith("FAIL")
        log("[%d/%d %.0fs] %s" % (k + 1, len(jobs), time.time() - t0, msg))
    if args.jobs > 1: pool.close(); pool.join()
    if nfail: raise SystemExit("%d windows failed; re-run the same command to retry them" % nfail)
