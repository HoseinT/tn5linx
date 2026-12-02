# tn5linx

**Absolute copy number of single cells from Tn5 fragment coincidences.**

Read depth from single-cell whole-genome sequencing gives *relative* copy number. A cell with every chromosome
duplicated has the same depth profile as the original cell, and depth alone cannot tell a G1 cell from a G2 cell. A
whole-genome doubling is also invisible. tn5linx sets the *absolute* scale from a second, independent signal: how
often two sequenced molecules of the same cell overlap on the genome.

It works with tagmentation-based single-cell DNA libraries (Tn5 transposase; for example DLP+, ACT or similar
protocols) that are sequenced paired-end and keep the cell barcode.

## Why overlaps measure copy number

One physical copy of the genome (one chromatid) is cut by Tn5 into fragments that tile it. Fragments of **the same
copy** cannot overlap one another. The exception is a fixed 9-bp overlap between neighbours, because Tn5 duplicates
9 bp at each insertion. Fragments of **different copies** of the same region (the other homolog, or the sister
chromatid after replication) are placed independently, so they overlap by chance. The rate of chance overlaps can be
predicted from the fragment-length distribution.

In a region with c copies, a share of about 1 − 1/c of all random pairs of molecules falls on different copies.
So the cross-copy overlap rate per unit "exposure" grows like 1 − 1/c:
- 0 at one copy;
- 1/2 at two copies;
- 3/4 at four copies;
- and so on.

The depth profile r (relative copy number along the genome) fixes the *shape*. Only one scale λ makes
c = λ·r consistent with the observed overlap counts in every segment. That λ, and the integer copy numbers it
implies, are absolute. A G2 cell, with sister chromatids, comes out at twice the copies of its G1 state without being
told its phase.

Two library-wide profiles are needed to turn counts into copies:
- **X**, the cross-copy rate per overlap channel. tn5linx measures X directly from pairs of molecules of *different
  cells*, which can only be different copies. This is the "different-cell control".
- **S**, the same-copy rate per molecule (mostly the 9-bp neighbour overlaps). S is learned from the data.

A small background term π absorbs ambient DNA and doublets. Details and equations: [docs/METHOD.md](docs/METHOD.md).

## Install

```bash
pip install .            # from a clone of this repository
# or, for development and tests:
pip install -e ".[test]"
```

Requirements:
- Python ≥ 3.9, with numpy, pandas, pyarrow and scipy (installed automatically).
- `tabix` and `bgzip` (htslib) and `awk` on the `PATH`, for counting.
- Linux or macOS.

## Quick start

```bash
# 0. synthetic example (40 cells, known copy number, ~13 MB); examples/run_example.sh runs all steps
tn5linx simulate --out example

# 1. count same-cell overlapping pairs, exposures, depth and the different-cell control (per 10 Mb window)
tn5linx count --fragments example/fragments.tsv.gz --cells example/cells.tsv \
              --genome example/genome.sizes --out example/counts -j 4
# 2. assemble the caller's arrays
tn5linx build --counts example/counts --out example/arrays
# 3. (optional) a per-cell depth segmentation, if you have none
tn5linx segment --arrays example/arrays --out example/segments_auto.tsv
# 4. fit and call
tn5linx call --arrays example/arrays --segments example/segments.tsv --out example/run/sim
```

On real data, pass the genome's `.fai` and a mask BED with `--genome hs37d5.fa.fai --mask mask.bed`, and use
`-j 8` or more. Counting is the expensive step: about 4–10 CPU-minutes per 10 Mb window for 500–2,000 cells.

## Inputs

### Fragment file (`tn5linx count --fragments`)
The file must be bgzip-compressed, sorted by chromosome and start, and tabix-indexed (`tabix -p bed`).

**Native format** (`--format native`, the default): one row per deduplicated, properly paired fragment,
tab-separated, no header.

| col | name | meaning |
|---|---|---|
| 1 | chrom | chromosome (must match the genome file) |
| 2 | start | 0-based leftmost position of the fragment |
| 3 | end | end position (exclusive); fragment length = end − start |
| 4 | cell | cell barcode |
| 5 | mapq | mapping quality (fragments with MAPQ < 40 are ignored) |
| 6 | read1_left | 1 if read 1 is the left (forward) read of the pair, else 0 |
| 7 | u5_fwd | *optional*: unclipped 5' position of the forward read (`.` = start + 1) |
| 8 | u5_rev | *optional*: unclipped 5' position of the reverse read (`.` = end) |

Columns 7–8 matter only if reads are soft-clipped. Pairs that share one 5' end form their own channel class. Pairs
that share both ends are treated as duplicates.

**Extended format** (`--format extended`): a 20-column, one-row-per-read format written by some DLP-style
pipelines. The columns used are:
- 2 start, 4 cell, 8 TLEN (molecules = rows with TLEN > 0), 9 proper-pair flag (1), 10 SAM flag (bit 64 = read 1,
  bit 1024 = duplicate), 11 MAPQ, 12/13 u5 positions of the forward and reverse reads.
- Deduplication: either column 16 = 1 marks the representative of a duplicate set (`--dedup rep`), or the SAM
  duplicate bit must be clear (`--dedup dupbit`).

Fixed molecule filters (both formats):
- MAPQ ≥ 40;
- 45 ≤ length < 1,500 bp;
- the fragment midpoint is outside the mask.

### Cells (`--cells`)
A TSV whose first column is the cell barcode (a header named `cell` is skipped). Its row order defines the array
order.

### Genome and mask
- `--genome`: a `.fai` or `chrom.sizes` file. By default the chromosomes are 1–22 and X, with or without a `chr`
  prefix, as found in the file; override with `--chroms`.
- `--mask`: an optional, merged BED of territory to exclude (assembly gaps, blacklist).
  - A molecule is masked if its midpoint is masked.
  - A 100 kb block is "clean" if ≥ 80 % of it is unmasked.
  - Pairs are counted only when the left molecule is in a clean block.

### Control cells (`--control-cells`)
The **different-cell control** pools the molecules of a set of control cells. It counts overlapping pairs of
molecules from *different* cells, under the same rules as same-cell pairs. These pairs are pure cross-copy events,
and they fix the cross-copy profile X.
- Default: 400 cells drawn at random with a fixed seed (all cells if there are fewer).
- `--control-cells FILE`: give the list explicitly, one barcode per line.
- Use cells of the library being called (same chemistry and fragment-length distribution). Any cycle phase is fine.

### Segments (`tn5linx call --segments`)
Copy number is called per segment. A segment is a genomic interval of a cell, assumed to have one copy number.
Segment file (`.parquet` or `.tsv`), one row per segment:

| column | required | meaning |
|---|---|---|
| cell, chrom, start_pos, end_pos | yes | the interval (`start`/`end` are accepted); bins of 500 kb are assigned by their start |
| r | no | relative depth (1 = the cell's mean). Missing: computed from the cell's own molecules |
| sig_r | no | standard error of r. Missing: sqrt(φ/N), with φ from the cell's other segments (default 3) |
| use | no | False = do not use the segment (default True) |
| amp | no | True = amplicon, excluded from fits (default False) |
| k_call | no | integer copy number from another caller. Used only to build a consensus segmentation (below) |

Where segments can come from:
- any depth-based CNV segmentation, joint or per cell, at 500 kb or coarser;
- `tn5linx segment`, a minimal per-cell segmentation built into the tool.

Two special cases:
- **Cells without segments** get a consensus segmentation: runs of the modal `k_call` over the cells that have
  segments. `--consensus-label G1` restricts this to cells with that label.
- **chrX:** chrX is called on fixed arm segments that replace any chrX rows of the segment file. By default these
  are four GRCh37 segments, X:3.5–6, 8.5–58, 62–88 and 92–154.5 Mb, leaving out the pseudo-autosomal regions and
  the centromere (`--chrx-segments grch37`). For GRCh38 or any other assembly, give a BED file
  (`chrom start end`, e.g. `chrX 2800000 58000000` and `chrX 61100000 155600000`), or use `none` to skip chrX.
  The chromosome name may be `X` or `chrX`.

### Labels (optional; `--labels`, `--label-col`)
A TSV with a `cell` column and a label column, for example FACS gates. The caller runs without labels. When given,
they are used:
- to exclude labelled cells from learning (`--learn-exclude labels --exclude-labels S,earlyS,midS,lateS`);
- for a labelled consensus segmentation (`--consensus-label`);
- for the `cycle_g` column (G1 → 1, G2 → 2).

### Segment counts for label-free S-phase exclusion (`--nseg`, with `--learn-exclude auto`)
Per-cell counts of segments from a *fine*, per-cell segmentation. Accepted forms:
- a table with columns `cell, nseg`;
- the segmentation itself, whose rows are counted per cell.

## The learning set
The library parameters (S, X, π) are learned from **learning cells**. All cells are *called* either way.
A learning cell must:
1. pass `--learn-exclude`:
   - `none` (default): every cell is eligible;
   - `auto`: label-free S-phase exclusion (below);
   - `labels`: cells with the labels in `--exclude-labels` are excluded;
2. have a finite λ;
3. have a lattice RMS below `--learn-rms`. The lattice RMS is the length-weighted RMS of λ_snap·r − k over the
   autosomal segments, i.e. how close the cell's depth sits to an integer lattice.

**`--learn-exclude auto`** keeps replicating cells out of learning without labels. A replicating cell has
early- and late-replicating domains at two copy levels, so a fine per-cell segmentation finds many extra breakpoints
in it. The procedure:
1. excess = nseg − floor, where the floor is the 1st percentile of nseg in the library;
2. regress log(excess + 1) on log(depth), fitted on the cells with the lower 60 % of residuals, and iterate to a
   fixed point;
3. compute a robust z = (residual − mode) / (RMS of the residuals below the mode);
4. exclude cells with z > `--auto-z` (default 3) from learning.

The floor percentile is `--auto-floor-pct` (default 1).

Validation is in [docs/BENCHMARKS.md](docs/BENCHMARKS.md):
- on HCT116 diploid, it excludes 90 % of mid-S and 93 % of late-S cells, and 2–6 % of G1/G2 cells;
- on HCT116 tetraploid, it excludes 80 % of mid-S and 35 % of late-S cells;
- it does **not** separate the S-phase wells of the PEO1 FUCCI library (z ≈ 1.8 against ≈ 0 for G1/G2, below the
  cut-off);
- use it when S-phase cells are a minority of the library.

## Outputs (`tn5linx call --out PREFIX`)

**`PREFIX_cells.tsv`**: one row per cell.

| column | meaning |
|---|---|
| lam, lam_lo, lam_hi, lam_edge | λ: physical copies at relative depth 1, from the coincidences alone. 95 % CI; `lam_edge` = maximum at the search-grid edge (0.3–60) |
| lam_snap, dLL_snap | λ refined towards the integer depth lattice (within ±25 %), and the coincidence log-likelihood it costs |
| a | same-copy efficiency of the cell (library median 1) |
| ploidy_call | **DNA content**: length-weighted mean integer copy number over used autosomal segments, in physical copies (G2 = 2 × G1) |
| ploidy_cont | the same with the continuous c = λ·r |
| ploidy_call_contlam | ploidy_call with the calls made at λ instead of λ_snap |
| pairs, expected, disp | observed and fitted pairs in the channels; Pearson dispersion |
| N | molecules in the cell's segments |
| lattice_rms | length-weighted RMS of (λ_snap·r − k) |
| learn_eligible, z_excess | passed `--learn-exclude`; robust z of `--learn-exclude auto` |
| qc_pass | finite CI, lam_hi/lam_lo < 1.3, not at the grid edge, ≥ 500 pairs |
| cycle_g, cycle_src, g_inferred, lam_mode | replication state: 1 / 2 from G1/G2 labels if given; otherwise inferred from λ relative to the KDE mode of λ (`lam_mode`). The inference assumes that the most common λ mode is G1 |
| ploidy_G1eq | ploidy_call / cycle_g |
| lam_d1, lam_depth_near, depth_agree, depth_rms_fit, kcall_depth | depth-lattice diagnostics (below) |

**`PREFIX_segments.parquet`**: one row per cell and segment.
- `r`, `sig_r`, `Mb`, `N`, `used`;
- `k_call`: integer physical copies, joint MAP of the depth and coincidence likelihoods at λ_snap;
- `conf`: log10 odds of the call against the better neighbouring integer;
- `conf_coinc`, `k_coinc` (with `_lo`/`_hi`): the same and a 95 % interval from the coincidences alone;
- `k_cont` = λ_snap·r;
- `k_call_contlam`;
- `obs`, `exp`: pairs;
- `k_G1eq` = k_call / cycle_g.

**`PREFIX_params.npz`**: the library parameters S, X and π (`theta`), and the channel list. Reuse them on another
library or subset with `--params` (no M step).

**`PREFIX_profiles.tsv`**: per channel, S, X, the control rate `X_ctl`, control pairs, observed pairs, exposure and
Pearson χ².

**`PREFIX_meta.json`**: arguments, the per-iteration history, π, the diagnostics and flags, the guard decision, and
the auto-exclusion summary.

### Guard flags (in `meta.diagnostics.flags`)
Diagnostics that need no truth, computed after the fit:

| flag | raised when | what it means |
|---|---|---|
| `kappa` | \|κ_free/κ_ctl − 1\| > 0.03 (`--guard-kappa`) | A probe M step with X *free* is run on the final calls. If the calls sit on the wrong lattice (e.g. all halved), a free X departs from the control. κ is the exposure-weighted X over the non-contained 45–400 bp channels |
| `dev` | median per-channel \|log X_free/X_ctl\| > 0.03 (`--guard-dev`) | the same, channel by channel |
| `depth` | depth_agree < 0.35 (`--guard-depth`) | Too few cells have λ_snap within 7.5 % of their depth-only lattice scales {lam_d1·2^k}; chance is about 0.21 |
| `pi_bound` | π ≥ 0.95·π_max, or π ≤ 0.005 | π is at its bound |

With `--guard refit` (the default), any flag triggers a second fit:
- it is seeded per cell on the depth lattice (the member of {lam_d1·2^k} with the highest coincidence likelihood);
- the fit with fewer flags is kept (on a tie, the one with the higher depth_agree);
- the choice is recorded in `meta.guard`.

`--guard flag` only reports the flags; `--guard none` skips the diagnostics.

## Main parameters (`tn5linx call`)

| parameter | default | meaning |
|---|---|---|
| `--learn-exclude` | `none` | learning-set exclusion: `none`, `auto` or `labels` |
| `--learn-rms` | 0.2 | maximum lattice RMS of learning cells. Use 0.4 for shallow or high-ploidy libraries |
| `--maxit` | 8 | maximum E/M iterations. Use 12 for libraries that converge slowly |
| `--pi-max`, `--pi-init`, `--pi-freeze-iters` | 0.3, 0.1, 2 | π is searched in [0, π_max], starts at 0.1, and is held fixed for the first 2 M steps |
| `--fix-pi` | – | fix π instead of fitting it |
| `--ov` | `-4:7` | small-overlap channels, one per overlap o and orientation; `none` = off |
| `--anchor` | `ctl` | X fixed to the control per channel (channels with ≥ 1,000 control pairs); `none` = X free |
| `--guard` | `refit` | `refit`, `flag` or `none` |
| `--kmax` | 12 | minimum top of the integer range; it is raised automatically for high-copy segments |
| `--params` | – | fixed library parameters from an earlier run |
| `--thin`, `--half`, `--seed` | – | molecule thinning and genome halves, for benchmarking |

`tn5linx count`:
- `--ov -4:7`: the small-overlap range counted;
- `--n-control 400`;
- `-j`: parallel windows.

## Tests

```bash
pytest            # needs tabix/bgzip; simulates a small dataset and runs count -> build -> call (~30 s)
```

## Citation

A manuscript is in preparation.

## License

tn5linx is released under the MIT License; see [LICENSE](LICENSE).
