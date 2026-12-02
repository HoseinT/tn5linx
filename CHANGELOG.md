# Changelog

## 0.1.0 (unreleased)

First standalone release. The caller is the profile-mixture caller "v3 with capped π", packaged without changes to
its numerics.

### Model (unchanged from the research code)
- Same-copy profile S, cross-copy profile X anchored per channel to the different-cell control, background
  F(c) = 1 − 1/(c + π).
- Small-overlap channels o = −4…7.
- π in [0, 0.3], started at 0.1 and frozen for the first 2 M steps.
- Truth-free diagnostics (κ ratio, dev, depth_agree, pi_bound) and the depth-lattice guard refit.

### New
- One command line: `tn5linx count | build | segment | call | simulate`.
- Every input is an argument: fragment file, genome, mask, cells, control cells, segments, labels. There are no
  built-in paths or dataset tables.
- `tn5linx count` merges the two research counters (main channels and small-overlap channels) into one pass per
  window. Its outputs are identical to theirs, checked bit for bit on the real data.
- Fragment input in a documented 6–8-column native format, besides the extended per-read format.
- Labels (e.g. FACS gates) are optional. By default every cell that passes the lattice-RMS filter is used to learn
  the library parameters.
- `--learn-exclude auto`: label-free exclusion of S-phase cells from learning (excess fine-segment counts), with
  `--auto-z` (default 3) and `--auto-floor-pct` (default 1).
- `--learn-exclude labels`, `--consensus-label`: the former label-based behaviour, now opt-in.
- `--cells`: call a subset of the cells in an array directory.
- `--chrx-segments grch37|none|BED`.
- `tn5linx segment`: a minimal per-cell depth segmentation.
- `tn5linx simulate`: synthetic data with known copy number; pytest suite.

### Removed (not used by the capped-π configuration)
- Alternative channel sets and models (`--cv V0|V1`, `--model ctl14|bands|mixnoS`, `--omin/--omax/--o400`).
- Alternative background forms and their comparison (`--bg none|contam|const`, `--skip-bgcmp`).
- The negative-binomial likelihood option (`--lik nb`, `--nb-cells`). The NB overdispersion *check* is kept.
- The κ-only anchor (`--fix-x-mode kappa`), and the aliases `--fix-x` and `--v2`.
- `--depth-scale/--depth-iters/--depth-learn-rms` (an external depth-seed file). The guard's internal depth seeding
  is kept, at the same constant of 0.3.
- `--constrained-base/--spo-maxk`: the constrained-multiplier block, an evaluation-only table for comparison with
  another tool (scPlOver-style multipliers, the `acc05_cons` and `acc_mult` benchmark columns). It needed a column
  from an external caller and did not affect the calls; it may return as a separate evaluation script.
- `--gates` (replaced by `--cells`), `--no-x` (replaced by `--chrx-segments none`), and the `PM_ARRAYS` /
  `PM_MAXCELLS` environment variables.
- The nick-group (`gap1`) molecule set and its arrays, which only the removed channel sets used.

### Renamed
- `--fix-theta` → `--fix-pi`.
- The output column `gate` → `label`; cycle_src `S label` → `other label`.
- The output meta key `theta` → `pi`. The params file keeps `theta`, for compatibility.
