"""tn5linx command line: count -> build -> call (plus segment, simulate)."""
import argparse, sys
from . import __version__
from .constants import N_CONTROL, OV_LO, OV_HI


def p_count(sp):
    p = sp.add_parser("count", help="count same-cell overlapping pairs, exposures, depth and the control, per window")
    p.add_argument("--fragments", required=True, help="bgzipped, tabix-indexed fragment file (see README)")
    p.add_argument("--format", default="native", choices=["native", "extended"],
                   help="native: chrom start end cell mapq read1_left [u5_fwd u5_rev]; extended: 20-column per-read format")
    p.add_argument("--dedup", default="rep", choices=["rep", "dupbit"],
                   help="extended format only: representative flag in column 16 (rep) or SAM duplicate bit clear (dupbit)")
    p.add_argument("--cells", required=True, help="cells to count, one barcode per line (first column); defines array order")
    p.add_argument("--control-cells", default=None,
                   help="cells whose pooled different-cell pairs form the control (default: %d random cells, fixed seed)" % N_CONTROL)
    p.add_argument("--n-control", type=int, default=N_CONTROL)
    p.add_argument("--genome", required=True, help=".fai or chrom.sizes")
    p.add_argument("--mask", default=None, help="BED of excluded territory (gaps, blacklist); merged intervals")
    p.add_argument("--chroms", default=None, help="comma list (default 1..22,X with the genome's naming)")
    p.add_argument("--ov", default="%d:%d" % (OV_LO, OV_HI), help="small-overlap range counted, lo:hi")
    p.add_argument("-j", "--jobs", type=int, default=4, help="parallel windows")
    p.add_argument("--force", action="store_true", help="recount windows that already exist")
    p.add_argument("--out", required=True, help="counts directory")


def p_build(sp):
    p = sp.add_parser("build", help="assemble window counts into the caller's array directory")
    p.add_argument("--counts", required=True); p.add_argument("--out", required=True)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="tn5linx", description="absolute single-cell copy number from Tn5 coincidences")
    ap.add_argument("--version", action="version", version="tn5linx " + __version__)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p_count(sp); p_build(sp)
    from .caller import add_call_parser
    add_call_parser(sp)
    from .segment import add_segment_parser
    add_segment_parser(sp)
    from .simulate import add_simulate_parser
    add_simulate_parser(sp)
    args = ap.parse_args(argv)
    if args.cmd == "count":
        from .run_count import run
        run(args)
    elif args.cmd == "build":
        from .build import build
        build(args.counts, args.out)
    elif args.cmd == "call":
        from .caller import call
        call(args)
    elif args.cmd == "segment":
        from .segment import segment_cli
        segment_cli(args)
    elif args.cmd == "simulate":
        from .simulate import simulate_cli
        simulate_cli(args)


if __name__ == "__main__":
    main()
