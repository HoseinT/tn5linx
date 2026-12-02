"""`tn5linx simulate`: synthetic single-cell Tn5 fragments with known copy number (for the example and the tests).

Per cell, every physical copy of every chromosome is cut by Tn5 at the points of a Poisson process (rate 1/gap_mean
per bp). Each insertion duplicates 9 bp, so consecutive fragments of one copy overlap by exactly 9 bp (the same-copy
signal). Fragments of 45..1499 bp are captured independently with probability `capture`. A small fraction of
molecules (`ambient`) is drawn from a copy of another genome (ambient DNA / doublet background). Read 1 is on the left
or the right end at random. Fragments of different copies overlap at random: that is the copy-number signal.

Cells: G1 cells carry the base karyotype; G2 cells carry every copy twice (replicated sisters). The base karyotype is
diploid with a few gains and losses shared by all cells, plus one private event per cell.
Outputs (in --out): fragments.tsv.gz (+ .tbi; native format), genome.sizes, cells.tsv (cell, label, true_ploidy),
segments.tsv (true breakpoints per cell, no depth columns), truth.tsv (per cell and segment: true physical copies).
"""
import os, subprocess
import numpy as np, pandas as pd


def add_simulate_parser(sp):
    p = sp.add_parser("simulate", help="write a synthetic dataset with known copy number")
    p.add_argument("--out", required=True)
    p.add_argument("--cells", type=int, default=40)
    p.add_argument("--chroms", type=int, default=3, help="number of autosomes")
    p.add_argument("--chrom-len", type=int, default=15_000_000)
    p.add_argument("--gap-mean", type=float, default=300.0, help="mean distance between Tn5 insertions on one copy (bp)")
    p.add_argument("--capture", type=float, default=0.12, help="capture probability of a fragment")
    p.add_argument("--ambient", type=float, default=0.03, help="fraction of molecules from another genome")
    p.add_argument("--g2-frac", type=float, default=0.4)
    p.add_argument("--seed", type=int, default=1)


def _cut(rng, L, gap_mean, capture):
    """fragments (start, end) of one copy: consecutive insertions, 9-bp overlap, length filter, capture."""
    n = rng.poisson(L / gap_mean)
    x = np.sort(rng.integers(0, L - 9, n))
    s, e = x[:-1], x[1:] + 9
    ln = e - s
    k = (ln >= 45) & (ln < 1500) & (rng.random(len(s)) < capture)
    return s[k], e[k]


def simulate(out, n_cells=40, n_chroms=3, chrom_len=15_000_000, gap_mean=300.0, capture=0.12, ambient=0.03,
             g2_frac=0.4, seed=1):
    rng = np.random.default_rng(seed)
    os.makedirs(out, exist_ok=True)
    chroms = [str(i + 1) for i in range(n_chroms)]
    # base karyotype: list of (chrom, start, end, copies) per chromosome, breakpoints on 500 kb multiples
    base = {}
    for c in chroms:
        cuts = sorted(rng.choice(np.arange(4, chrom_len // 500_000 - 4), 2, replace=False) * 500_000)
        cn = [2, int(rng.choice([1, 3])), 2]
        base[c] = [(0, cuts[0], cn[0]), (cuts[0], cuts[1], cn[1]), (cuts[1], chrom_len, cn[2])]
    rows, segs, truth, cells = [], [], [], []
    for i in range(n_cells):
        cell = "cell%03d" % i
        g2 = rng.random() < g2_frac
        mult = 2 if g2 else 1
        kar = {c: list(v) for c, v in base.items()}
        # one private event: a 3-6 Mb gain or loss on a random chromosome
        c = chroms[rng.integers(n_chroms)]
        ln = int(rng.integers(6, 13)) * 500_000; st = int(rng.integers(1, (chrom_len - ln) // 500_000)) * 500_000
        new = []
        for a, b, k in kar[c]:
            pts = sorted(set([a, b] + [p for p in (st, st + ln) if a < p < b]))
            for a2, b2 in zip(pts[:-1], pts[1:]):
                inside = a2 >= st and b2 <= st + ln
                new.append((a2, b2, max(1, k + (1 if (i % 2 == 0) else -1)) if inside else k))
        kar[c] = new
        tot = 0.0; totL = 0.0
        for c in chroms:
            for a, b, k in kar[c]:
                segs.append((cell, c, a, b)); truth.append((cell, c, a, b, k * mult))
                tot += k * mult * (b - a); totL += b - a
            # fragments: copies of each karyotype interval
            for a, b, k in kar[c]:
                for _ in range(k * mult):
                    s, e = _cut(rng, b - a, gap_mean, capture)
                    rows.append(pd.DataFrame(dict(chrom=c, start=s + a, end=e + a, cell=cell)))
            # ambient molecules: one extra genome copy, thinned
            s, e = _cut(rng, chrom_len, gap_mean, capture * ambient * 2)
            rows.append(pd.DataFrame(dict(chrom=c, start=s, end=e, cell=cell)))
        cells.append((cell, "G2" if g2 else "G1", tot / totL))
    F = pd.concat(rows, ignore_index=True)
    F["mapq"] = 60
    F["read1_left"] = rng.integers(0, 2, len(F))
    F["chrom_i"] = F.chrom.astype(int)
    F = F.sort_values(["chrom_i", "start", "end"]).drop(columns="chrom_i")
    fr = os.path.join(out, "fragments.tsv")
    F[["chrom", "start", "end", "cell", "mapq", "read1_left"]].to_csv(fr, sep="\t", header=False, index=False)
    subprocess.run(["bgzip", "-f", fr], check=True)
    subprocess.run(["tabix", "-f", "-p", "bed", fr + ".gz"], check=True)
    with open(os.path.join(out, "genome.sizes"), "w") as f:
        for c in chroms: f.write("%s\t%d\n" % (c, chrom_len))
    pd.DataFrame(cells, columns=["cell", "label", "true_ploidy"]).to_csv(os.path.join(out, "cells.tsv"), sep="\t", index=False)
    pd.DataFrame(segs, columns=["cell", "chrom", "start_pos", "end_pos"]).to_csv(os.path.join(out, "segments.tsv"), sep="\t", index=False)
    pd.DataFrame(truth, columns=["cell", "chrom", "start_pos", "end_pos", "true_copies"]).to_csv(
        os.path.join(out, "truth.tsv"), sep="\t", index=False)
    return len(F)


def simulate_cli(args):
    n = simulate(args.out, args.cells, args.chroms, args.chrom_len, args.gap_mean, args.capture, args.ambient,
                 args.g2_frac, args.seed)
    print("simulated %d molecules, %d cells -> %s" % (n, args.cells, args.out))
