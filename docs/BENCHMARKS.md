# Benchmarks

The capped-π caller (as packaged in tn5linx 0.1.0) was evaluated on two cell lines with an orthogonal truth for the
cell-cycle phase. No sequencing data are distributed with this repository.

| library | cells | sequencing | phase truth |
|---|---|---|---|
| **HCT116 diploid** (HD) | 1,849 (769 G1, 780 G2, 300 S: 100 each early/mid/late) | DLP+-type single-cell WGS, FACS-sorted by DNA content | FACS gate |
| **HCT116 tetraploid** (HT) | 1,784 (775 G1, 709 G2, 300 S) | as HD | FACS gate |
| **PEO1 FUCCI** (PF) | 574 wells (286 G1, 288 G2); 286 S wells kept separate | public data, ENA PRJEB61928 (from the scAbsolute study) | FUCCI reporter sort |
| **PEO1 PLOIDY** (PP) | 287 wells holding 1–5 cells | ENA PRJEB61928 | number of sorted cells per well |

## Metrics

- **Truth.** Truth for a cell = D_modal × g. D_modal is the modal G1 DNA content of the line, computed from the
  depth profiles on a known-karyotype scale: HCT116 2.045, PEO1 3.311. g = 1 for G1, 2 for G2, and the number of
  cells for PLOIDY wells. The PEO1 D_modal uses a base-3 depth scale, so the PEO1 truth shares a scale convention
  with the depth profiles.
- **acc05_cont.** Share of the cells with |`ploidy_cont` − truth| < 0.5, where `ploidy_cont` is the
  length-weighted mean of λ_snap·r over used autosomal segments. This is the headline metric.
- **acc05_call.** The same, with the integer calls (`ploidy_call`).
- **acc_g1g2.** G1 against G2 from λ. The threshold is the geometric midpoint of the two gates' median λ; cells with
  no λ count as wrong.
- **Medians.** Median λ and median `ploidy_cont` per gate.
- **se_half.** Split-half standard error of log λ: the robust SD of (log λ_h0 − log λ_h1)/2, with the library
  parameters fixed and the genome split into even and odd megabases (`--half 0/1`).
- **Thinning.** The same fit on molecules thinned to 1/2 and 1/4 (`--thin`), with the library parameters fixed.
- **Sample.** Evaluated cells are those with a reference depth profile. S cells are not scored.

**Use of labels.** All numbers in the "original v3" rows were produced with FACS labels in two places:
- **HCT116:** the S-gated cells (earlyS/midS/lateS) were excluded from learning the library parameters, and the
  consensus segmentation of the S cells, which have no segments of their own, came from the G1 cells.
- **PEO1 FUCCI:** the label exclusion (gate S) had no effect, because the FUCCI G1/G2 library contains no S wells.
  The PF fit was therefore effectively label-free.
- **PLOIDY:** no labels were used. The library parameters were transferred from PF.

In every case the labels never enter the per-cell calls. The cell-cycle phase is read off λ afterwards.

## Results of the original v3 (capped π) runs

| library | acc05_cont | acc05_call | acc_g1g2 | median λ G1 / G2 | median DNA G1 / G2 (truth) | se_half G1 / G2 | π |
|---|---|---|---|---|---|---|---|
| HD | 0.981 | 0.981 | 0.990 | 1.91 / 3.87 | 2.05 / 4.09 (2.04 / 4.09) | 0.023 / 0.028 | 0.131 |
| HT | 0.585 | 0.585 | 0.981 | 3.93 / 7.08 | 3.73 / 6.90 (3.84 / 7.67) | 0.073 / 0.034 | 0.300 (cap) |
| PF | 0.864 | 0.857 | 0.995 | 3.11 / 5.87 | 3.32 / 6.48 (3.31 / 6.62) | 0.006 / 0.005 | 0.300 (cap) |

Notes:
- HT's low acc05_cont comes from integer noise in shallow tetraploid wells (k = 3/4 and 7/8). The G1/G2 octave is
  right in 98 % of the cells.
- π sits at the cap of 0.3 for HT and PEO1. When π is free, the HT G1 cells collapse to about 1.2 copies; the cap
  prevents this (docs/METHOD.md §5.4).
- **Control diagnostics** pass in every fitted run: κ ratio 0.995–1.005, dev ≤ 0.010.

**Depth thinning** (library parameters fixed):

| library | depth | acc05_cont | acc_g1g2 |
|---|---|---|---|
| HD | 1 / 1/2 / 1/4 | 0.981 / 0.959 / 0.910 | 0.990 / 0.989 / 0.979 |
| HT | 1 / 1/2 / 1/4 | 0.585 / 0.501 / 0.377 | 0.981 / 0.943 / 0.876 |
| PF | 1 / 1/2 / 1/4 | 0.864 / 0.876 / 0.876 | 0.995 / 0.993 / 0.993 |

**PEO1 PLOIDY wells** (library parameters from PF):
- median DNA content for wells with 1–5 cells: 3.22 / 6.57 / 9.13 / 10.27 / 11.55, against a truth of
  3.31 × n;
- Spearman(n, DNA) = 0.947;
- wells with 4–5 cells are under-called (acc05_cont 0.02 and 0 for n = 4 and 5, against 0.83 for n = 1).

**Previous version (v2: no control anchor, no small-overlap channels, π up to 3).** v2 matched v3 on HCT116
diploid: acc05_cont 0.982, acc_g1g2 0.990. On PEO1 it put every cell on the wrong octave: acc05_cont 0.007, with
median DNA G1/G2 of 4.76/10.85. Anchoring X to the different-cell control fixes this.

## Regression check of the packaged tool

The packaged `tn5linx call` was run on the same inputs as the original v3 runs:
- **HD:** the original 500 kb arrays.
- **PF:** the PF arrays had been deleted, so they were rebuilt with `tn5linx count` + `build` from the original
  fragment file. The checks against the original are:
  - the caller's input totals: 368,508 segments, 1,196,985,641 pairs in channels, 2,902,879,673 molecules;
  - the per-cell small-overlap pairs, identical to the original file (84,104,087 pairs).

  To save compute, the PF recount used a 2-cell control, and the original 400-well control was then supplied with
  `--ctl` and `--ov-file`.
- **Counter, control included:** checked separately on a full HCT116 window. Every array is bit-identical to the
  research counters, including the 400-cell control pairs and exposures.

Columns: cells with |DNA content − truth| < 0.5 (`ploidy_cont`, `ploidy_call`); G1/G2 accuracy from λ; median λ.

| library | run | labels used | learning cells | acc05_cont | acc05_call | acc_g1g2 | median λ G1 / G2 | π | max per-cell difference vs original |
|---|---|---|---|---|---|---|---|---|---|
| HD | original v3 | FACS: S excluded, G1 consensus | 1,534 | 0.9813 | 0.9813 | 0.9897 | 1.9136 / 3.8731 | 0.1311 | – |
| HD | tn5linx, `--learn-exclude labels` | same | 1,534 | 0.9813 | 0.9813 | 0.9897 | 1.9136 / 3.8731 | 0.1311 | **0** (λ, λ_snap, a, DNA content; 0 of 427,150 segment calls differ) |
| HD | tn5linx, no labels (default) | none | 1,703 | 0.9813 | 0.9813 | 0.9897 | 1.8949 / 3.8520 | 0.1463 | G1/G2 cells: median \|Δ DNA\| 0.14 % |
| HD | tn5linx, `--learn-exclude auto` | none | 1,571 | 0.9813 | 0.9813 | 0.9897 | 1.9024 / 3.8613 | 0.1389 | G1/G2 cells: median \|Δ DNA\| 0.13 %, max 0.3 % |
| PF | original v3 | FACS: S excluded (none present) | 541 | 0.8641 | 0.8571 | 0.9948 | 3.1127 / 5.8701 | 0.2999 (cap) | – |
| PF | tn5linx, `--learn-exclude labels` | same | 541 | 0.8641 | 0.8571 | 0.9948 | 3.1127 / 5.8701 | 0.2999 (cap) | **0** (0 of 368,508 segment calls differ) |
| PF | tn5linx, no labels / auto | none | 541 | identical to the row above | | | | | |

**Why the labelled runs match exactly.** The packaged caller performs the same floating-point operations in the same
order as the original script.

**Why PF without labels and with `auto` gives the same fit.** The PF library has no S wells:
- the label exclusion removes no cell;
- `--learn-exclude auto` also excludes no cell (maximum z below 3, see below);
- all cells have their own segments, so no consensus segmentation is built.

The learning-eligible set is therefore the same 574 cells in all three modes, and the fit is the same. Only the
label-derived output columns `label` and `cycle_src` differ. One fit, the labelled one, was run.

**What changes on HD without labels.** Two things:
1. The 300 S-phase cells are no longer excluded from learning, and the final learning set grows from 1,534 to
   1,703 cells. π moves from 0.131 to 0.146, and λ moves down by about 0.7 % (median).
2. The S cells, which have no segments of their own, get a consensus segmentation from all cells with segments
   (127 segments), instead of from the G1 cells (129 segments).

The headline metrics on G1/G2 cells are unchanged to four decimals. In 23 % of the G1/G2 cells at least one segment
call changes; DNA content changes by a median of 0.14 %. With `auto`, 269 cells are excluded (G1 5.9 %, G2 2.1 %,
early S 25 %, mid S 90 %, late S 93 %), and the fit moves halfway back towards the labelled fit (π 0.139).

## Label-free learning-set exclusion (`--learn-exclude auto`)

**Input.** The per-cell segment counts came from a fine per-cell segmentation: a two-step optimal partitioning of
the cell's molecule counts at block resolution (median block about 1.4 kb), with a variance term for uneven
pseudo-bulk coverage and penalty β = 15. This segmentation is not part of tn5linx. Any fine per-cell segmentation
can be supplied with `--nseg`. Depth = the cell's clean molecules. The z-rule is the default (§5.5 of METHOD.md:
floor = 1st percentile, trend on the lower 60 %, KDE-mode / lower-half-SD z, cut at z > 3).

**Share of cells excluded, by FACS gate:**

| library | G1 | G2 | early S | mid S | late S | AUC, mid/late S vs G1/G2 |
|---|---|---|---|---|---|---|
| HCT116 diploid | 0.059 | 0.021 | 0.25 | 0.90 | 0.93 | 0.968 |
| HCT116 tetraploid | 0.030 | 0.006 | 0.08 | 0.80 | 0.35 | 0.895 |
| PEO1 FUCCI, G1/G2 and S wells pooled | 0 | 0 | 0 of 286 S wells | | | 0.939 (S vs G1/G2) |

**PEO1: the z-statistic ranks S wells high but never crosses the cut-off.**
- The AUC is 0.939. The median z is 1.77 for S wells against 0.15 for G1/G2 wells, and no well has z > 3.
- The raw segment count alone separates the wells slightly better (AUC 0.962). The depth trend does not help here,
  because the S wells are as deep as the G2 wells.
- The result does not depend on the depth definition: clean molecules and the sum of the segment counts give the
  same z to within 0.01.
- It does not depend on the z reference either: median/MAD instead of KDE mode / lower-half SD gives the same AUC,
  and again no well has z > 3.
- It does depend on two other choices:
  - **The segmentation.** Without the coverage-variance term the AUC drops to 0.83–0.84.
  - **The floor.** With floor = the library *minimum* (0th percentile) instead of the 1st percentile, 66 % of the
    PEO1 S wells exceed z = 3 against 1.6 % of G1/G2 wells. On HCT116 tetraploid, the same change raises the share
    of G1 cells excluded from 3 % to 11 %.

  The log(excess + 1) transform makes the residual spread of the cells near the floor large, and on PEO1, where the
  G1/G2 segment counts are broad (G1 404 ± 33, G2 447 ± 66), this inflates the lower-half SD.
- The default (1st percentile) was **not** changed to fit PEO1. `--auto-floor-pct` exposes the choice.

**Conclusion.**
- The rule is validated on HCT116, where it removes 80–93 % of mid-S cells at a small cost in G1/G2 cells.
- It does not generalise to PEO1 at the default settings.
- In the PEO1 FUCCI G1/G2 library itself there are no S wells, so the rule excludes no cells there and the fit is
  unchanged.
- Treat `auto` as a heuristic. Check the `z_excess` distribution, which is written to the cells table.

## Python versions

The test suite passes on Python 3.10 (numpy 2.2, pandas 2.3, scipy 1.15, pyarrow 25). It also passes on Python 3.9
with the minimum supported versions (numpy 1.22, pandas 1.4, scipy 1.8, pyarrow 8).
