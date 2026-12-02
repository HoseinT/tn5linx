# tn5linx: method

This document describes the model and the fitting procedure of `tn5linx call`, and the counting that feeds it
(`tn5linx count` / `build`). Function names refer to `tn5linx/caller.py` and `tn5linx/count.py`.

---

## 1. Idea

Two molecules of the same cell that overlap on the genome come either from **the same physical copy** of that region or
from **two different copies** (another homolog, or the sister chromatid after replication).

- Same-copy overlaps are restricted by the tagmentation chemistry. Tn5 duplicates 9 bp at every insertion, so
  neighbouring fragments of one copy overlap by about 9 bp. Their number scales with the number of molecules.
- Overlaps between different copies happen by chance. Among all overlapping pairs, the share that crosses copies is
  about 1 − 1/c, where c is the number of copies.

The caller counts overlapping pairs in many overlap-length *channels*. It uses a library-wide shape for each kind of
pair: S for same-copy, X for cross-copy. For each cell it finds the copy-number scale λ that best explains that cell's
counts, and from λ the integer copy number of each segment. Read depth gives only the *relative* copy number r. The
coincidence counts set the *absolute* scale.

---

## 2. Model

For cell *i*, segment *s* and channel *j*:

```
μ_isj = a_i · N_is · S_j  +  X_j · E_isj · F(c_is ; π)

F(c)  = 1 − 1/(max(c, 1) + π)
c_is  = λ_i · r_is          (continuous; the integer call k_is replaces it in the M step and the calls)
y_isj ~ Poisson(μ_isj)
```

| symbol | what it is | scope | how it is obtained |
|---|---|---|---|
| y_isj | observed overlapping same-cell pairs | cell × segment × channel | counted (§3) |
| N_is | clean molecules of the segment | cell × segment | counted |
| E_isj | exposure: expected pairs per unit rate under random placement | cell × segment × channel | from the cell's own fragment-length histogram (§3.2) |
| r_is | relative depth of the segment (1 = cell average) | cell × segment | input, or the cell's own depth (§4) |
| S_j | same-copy profile: same-copy pairs per molecule | library × channel | ML in the M step (§5.3) |
| X_j | cross-copy profile: cross-copy pairs per unit exposure | library × tied X parameter | **fixed to the different-cell control** (§5.2) |
| π | additive copy offset in F | library | golden-section search in [0, π_max], frozen early (§5.4) |
| a_i | same-copy efficiency of the cell | cell | profiled in the E step, EM in the M step, median-normalised to 1 |
| λ_i | absolute scale: physical copies at r = 1 | cell | E step (§6.1) |
| k_is | integer physical copies of the segment | cell × segment | E step (§6.3) |

Notes:
- c counts **physical** copies. A G2 cell has twice the copies of its G1 state, because sister chromatids count. The
  caller is never told the cell-cycle phase; G1/G2 is read off λ afterwards (§7).
- F(1) = π/(1 + π), so π is the cross-copy-like background left at a single copy. It covers ambient DNA, doublets
  and imperfect same-copy modelling. As c grows, F → 1 and π matters less.

---

## 3. Counting (`tn5linx count`, `tn5linx build`)

### 3.1 Molecules and pairs
- **Molecules:** one per deduplicated, properly paired fragment, with:
  - MAPQ ≥ 40;
  - length 45–1499 bp;
  - midpoint outside the mask.

  A molecule belongs to the 10 Mb window that contains its midpoint, and to the 500 kb bin and 100 kb block of the
  midpoint. A 100 kb block is *clean* if ≥ 80 % of it is unmasked.
- **Pairs:** two molecules of the same cell, with s₁ ≤ s₂ and e = s + length. Their **overlap** is
  o = min(e₁, e₂) − s₂, and the pair is counted when:
  - o ≥ 0;
  - both midpoints lie in one 500 kb bin;
  - the left molecule lies in a clean block.
- **Channels:**
  - **non-contained (`nc`, e₂ > e₁):** o-bins 8, 9, …, 13, 14–17, 18–21, 22–26, 27–29, 30–34, 35–39, 40–44,
    45–59, …, 350–400;
  - **contained (`c`, e₂ ≤ e₁):** binned by the inner molecule's length, 45–59, …, 300–400;
  - **one 5' end shared (`sh`):** the gap between the free ends (12 bins, 1–1499 bp) × inner length (6 bins). Pairs
    sharing both 5' ends are treated as duplicates and dropped. `nc` and `c` take only pairs sharing no 5' end;
  - **small overlap (`ov`):** one channel per o = −4 … +7 (pairs without a shared end), so adjacent and slightly
    overlapping molecules are resolved base by base.
- **Orientation:** each channel is split by read-1 orientation: concordant if read 1 is on the same side in both
  molecules, discordant otherwise.
- **Model channel set:** 228 channels with 114 tied X parameters. X is shared by the two orientations; S is free per
  orientation.

### 3.2 Exposure E
E is the expected number of ordered coincidences per unit rate under independent uniform placement. It is
**cell-specific**: it is computed for every cell and every 100 kb block from **that cell's own fragment-length
histogram in that block**. It is then summed over the clean blocks of a 500 kb bin, and over the bins of a segment.

With n(=o), n(≥o), n(>o) the block's molecule counts by length, h the length histogram and L the clean bp of the
block:

- non-contained: E(o) = Σ_blocks [n(≥o)·n(>o) − n(>o)] / L, minus the part of these placements that share a start;
- contained: E_c(o) = Σ_blocks n(=o) · Σ_{t>o} (t − o − 1) h(t) / L;
- one end shared: E_s(gap, inner) = 2 Σ_blocks Σ_{a ∈ inner} n(a) Σ_{g ∈ gap} n(a + g) / L;
- `ov` channels use the o = 8 column, E₁ = Σ (n² − n)/L. This is the same for every o when all molecules are
  ≥ 45 bp.

Each orientation receives half of the exposure of the tied X term (factor 0.5).

### 3.3 Different-cell control (the X anchor)
The same counting is applied to pairs of molecules from **different cells** within a fixed set of control cells
(default 400 random cells). The control exposure is the cross-cell part of the pooled exposure,
XE = Σ_blocks [(Σ_c n_c)² − Σ_c n_c²]/L, per channel.

Molecules of different cells can only be "different copies", so the control rate XH/XE (pairs per unit exposure) is a
measured, pure cross-copy profile. It also contains everything the cross-copy term must absorb that is not copy
number, such as Tn5 insertion-site preferences shared across cells (for example a period-5 ripple in o).

---

## 4. Segments: where c is evaluated

- Segments come from the input file: one row per cell and interval. Boundaries may be the same for all cells (a
  joint segmentation) or per cell. Each 500 kb bin is assigned to the segment that contains its start.
- **Cells absent from the file** get a consensus segmentation. This is the set of runs of the modal integer state
  (`k_call` column) over the reference cells: by default all cells with segments, or those with `--consensus-label`.
  Only bins covered by ≥ 50 % of the reference cells are kept.
- **chrX:** by default, four arm segments (GRCh37 coordinates X:3.5–6, 8.5–58, 62–88 and 92–154.5 Mb) for every
  cell.
- **r:**
  - the input r where given;
  - otherwise the cell's own depth: (N/L of the segment) / (N/L over its used autosomal segments);
  - when the cell has ≥ 3 input r values, own-depth r is rescaled to the scale of the input r.
- **sig_r:**
  - the input value where given;
  - otherwise sqrt(φ/N), where φ is the cell's median sig_r²·N over its segments with an input value (default 3,
    minimum 1).
- **Used segments:** `use` and not amplicon, r ≥ 0.15, and clean length > 0. λ is fitted on used **autosomal**
  segments only; chrX is called and is used in the M step.

---

## 5. Library parameters: S, X, π, a (M step, `m_step`)

### 5.1 Data the M step learns from
- **Learning cells:** they must pass `--learn-exclude`:
  - `none` (default): every cell is eligible;
  - `auto`: label-free S-phase exclusion, §5.5;
  - `labels`: given labels are excluded.

  They must also have a finite λ, and a lattice RMS below `--learn-rms` (default 0.2). The lattice RMS is the
  length-weighted RMS of λ_snap·r − k over used autosomal segments.
- **Segments:** integer call k ≥ 1, call confidence ≥ 1 (log10 odds against the better neighbouring integer), used.
- **Pooling:** segments of one cell with the same k are pooled into a (cell, k) row by summing y, N and E. This is
  exact, because a sum of Poissons with means a·N·S + X·E·F(k) is Poisson with the summed N and E.

### 5.2 X: fixed to the control (`--anchor ctl`)
- X starts at the control rate. After every EM update, each tied X parameter with **≥ 1,000 control pairs** is reset
  to its control value. The few low-count parameters stay EM-fitted.
- Why: with X free, X and the copy scale trade off against each other. A wrong lattice, e.g. all calls halved, fits
  almost as well with a rescaled X. Pinning X to a measured cross-copy rate removes that freedom.

### 5.3 S and a (EM)
- In the first M step, S is initialised from the excess pairs over the cross-copy term:
  S = max(y − X·E·F, 0.02·y) / Σ a·N.
- Then multiplicative EM updates, with q = y/μ and u₀ = a·N:
  - S_j ← S_j · Σ_rows q·u₀ / Σ u₀;
  - a_i ← a_i · Σ_rows N·Σ_j q·S_j / Σ_rows N·Σ_j S_j;
  - **normalisation:** a is divided by its median over the learning cells and S is multiplied by the same factor;
  - X: the EM update of the tied parameters, then the anchor (§5.2).
- Each M step runs 150 EM iterations at the chosen π.

### 5.4 π: the capped rule

| setting | flag | default |
|---|---|---|
| search range | `--pi-max` | [0, 0.3] |
| start value | `--pi-init` | 0.1 |
| frozen M steps | `--pi-freeze-iters` | 2 (M steps 0 and 1 keep π = 0.1) |

- **How π is fitted:** from M step 2 on, golden-section search over [0, π_max] with 18 rounds. Each candidate π is
  scored by the Poisson log-likelihood after 40 EM iterations of S, X and a at that π. The midpoint of the final
  bracket is taken.
- **Why the cap:** π and λ trade off against each other through c + π. With a wide range (up to 3), π can run to the
  upper end while c drops: G1 cells of a tetraploid line were called at about 1.2 copies instead of 4, with
  c + π ≈ 4. A small π is the physically meaningful regime.
- **Why the freeze:** the first two M steps learn S and a from the initial calls. With π held fixed, the early calls
  cannot pull π towards the degenerate solution before S is established.
- `--fix-pi v` fixes π completely.

### 5.5 Label-free learning-set exclusion (`--learn-exclude auto`)
A replicating cell has replication-timing domains at two copy levels. A *fine* per-cell segmentation therefore finds
many more breakpoints in it than in a G1 or G2 cell of the same depth. With nseg the per-cell segment count (input
`--nseg`) and depth = the cell's clean molecules:

```
excess = nseg − P1(nseg)                       (1st percentile over the library)
y = log(excess + 1),   x = log(depth)
fit y = α + β x by least squares on the cells whose residual is in the lower 60 %; iterate to a fixed point
z = (residual − mode) / sd_low                 mode: Gaussian-KDE mode of the residuals (Silverman bandwidth on the
                                               lower 60 %); sd_low: RMS of the residuals below the mode
learning-eligible: z ≤ 3   (--auto-z)
```

Excluded cells are still called; only the library parameters ignore them. Cells without an nseg value are not
eligible. Validation and limits are in [BENCHMARKS.md](BENCHMARKS.md). The rule needs S-phase cells to be a minority,
and a segmentation fine enough to resolve replication domains (the validation used a block-resolution per-cell
segmentation with about 300–700 segments per cell).

---

## 6. Per-cell quantities (E step, `e_step`)

### 6.1 λ and a: profile likelihood (`cell_fit`)
- λ is scanned on a log grid of 90 points over 0.3–60. At each λ, c = λ·r on the used autosomal segments, a is
  profiled by Newton steps (up to 40), and the Poisson log-likelihood is summed over all channels.
- The grid maximum is refined by 3 rounds of 7-point local grids and a parabola vertex.
- 95 % CI from the curvature, widened to the coarse-grid profile where that is wider (ΔLL = 1.92).
- A maximum at the grid edge is flagged `lam_edge` and gets no CI.
- **First iteration only:** the E step uses only the chance-like channels (nc 14–26 bp, and ≥ 45 bp outside the
  shared-end class), with S ≈ 0. This gives a starting λ that does not depend on the unknown same-copy profile.

### 6.2 Lattice snap (`lattice_snap`)
- λ_snap maximises the coincidence LL (a fixed) **plus** a depth-lattice term, within ±25 % of λ, on 161 grid points.
- Lattice term: Σ_s log Σ_k exp(−(λ·r_s − k)² / 2σ_s²), with σ_s = max(λ·r_s·sig_r, 0.05), over segments with
  λ·r < 60.
- This pulls λ to a value where the segment depths land on integers. The coincidences keep it from jumping to another
  octave.

### 6.3 Integer calls (`calls_for_cell`)
- Joint MAP over k = 0…K for each segment, at λ_snap:
  - **depth term:** Gaussian in (k − λ·r), with variance (λ·r·sig_r)² + (r·σ_λ)² + 0.02², where σ_λ is the
    standard error of λ from its CI;
  - **coincidence term:** the segment's Poisson LL at c = k. k = 0 and k = 1 share the coincidence LL.
- Segments with λ·r > 30 are called from depth only, because 1 − 1/c saturates there.
- Per segment, the caller also reports:
  - `conf`: log10 odds of the call against the better neighbouring integer;
  - `conf_coinc`: the same from the coincidences only;
  - `k_coinc` with a 95 % interval: a segment-only coincidence estimate on a continuous grid;
  - `k_call_contlam`: the calls at the continuous λ (final pass only).

### 6.4 Alternation and convergence (`alternate`)
1. E step: λ, λ_snap and the calls for all cells.
2. M step: S, (X), π and a on the learning set (§5.1).
3. Stop when, after at least 4 iterations, both:
   - max |Δlog X| < 0.01 over channels with ≥ 100 pairs;
   - < 1 % of the used length changed its call.

   Otherwise stop at `--maxit` (default 8).
4. Final E step with the converged library parameters.

**Initial values:** X = the control, π = 0.1, S = 10⁻⁶ (effectively 0), a = 1.

---

## 7. Derived per-cell quantities

| quantity | definition |
|---|---|
| `ploidy_call` (DNA content) | length-weighted mean of k_call over used autosomal segments, in physical copies |
| `ploidy_cont` | the same with k = λ_snap·r |
| `cycle_g` | 1 / 2 from G1 / G2 labels where given. Otherwise inferred from λ/λ_mode, where λ_mode is the KDE mode of log λ (bandwidth 0.05): < √2·1.05 → 1, < 2√2 → 2, else 4. The inference assumes that the most common λ mode is the G1 state |
| `ploidy_G1eq` | ploidy_call / cycle_g |
| `qc_pass` | finite CI, λ_hi/λ_lo < 1.3, not at the grid edge, ≥ 500 pairs |

---

## 8. Truth-free diagnostics and the guard (`diagnose`)

| diagnostic | definition | flag if |
|---|---|---|
| `kappa_ratio` | After the final calls, one probe M step with **X free** (S, a and π refitted). κ = exposure-weighted X over nc 45–400 bp; ratio = κ_free/κ_control | \|ratio − 1\| > 0.03 |
| `dev_free` | median \|log(X_control/X_free)\| over the anchored nc 14–400 bp and contained parameters (`dev_free_ov` for the ov channels, reported only) | > 0.03 |
| `depth_agree` | Per cell, lam_d1 is the depth-only lattice scale: the best integer-lattice scale of the used autosomal segments ≥ 2 Mb, searched in [2.6, 5.2). The cell agrees if λ_snap is within 7.5 % of a member of {lam_d1·2^k}. depth_agree is the share of agreeing learning-eligible cells; chance is about 0.21 | < 0.35 |
| `pi_bound` | π ≥ 0.95·π_max, or π ≤ 0.005, when π is fitted | true |
| `kcall_depth` (reported) | Mb share of calls equal to round(lam_depth_near·r) | – |

The rationale: if the calls sit on the wrong lattice, a free X fitted to them departs from the control, and λ_snap
leaves the depth-only lattice.

**Guard (`--guard refit`, default):** if any flag is raised, the whole fit is repeated.
1. **Seed:** for each cell, the member of {lam_d1·2^k, k = −2…3} with the highest coincidence profile likelihood
   under the first fit's S, X and π.
2. **Restart:** S, X and π are reset to their initial values. The first 2 M steps learn from round(seed·r), using
   learning cells with a depth-lattice RMS < 0.3.
3. **Choice:** the fit with fewer flags is kept; on a tie, the one with the higher `depth_agree`.

When π ends at its cap, `pi_bound` fires in both fits, so `depth_agree` decides and the run takes about twice as long.

Runs with `--params` do no M step and no guard refit.

---

## 9. Overdispersion check

After the fit, the caller compares the Poisson likelihood of the final calls with a negative-binomial alternative,
var = μ + αμ², with α on a grid of 1e-4 to 1. It reports `alpha_hat`, `dLL_nb` and the Pearson χ²/df (μ > 1) in the
meta, and the per-channel Pearson χ² in the profiles. The fit itself is Poisson.

---

## 10. Known limitations

- **π at the cap.** On some libraries (in the benchmarks: HCT116 tetraploid and PEO1) the fit would prefer
  π > 0.3. The calls barely change, but `pi_bound` always fires and the guard always reruns.
- **Joint segments and S-phase cells.** Joint boundaries do not follow a cell's own replicated and unreplicated
  domains, so mid-S segments are called between integer states.
- **Learning cells.** Library parameters are learned from non-S, lattice-consistent cells. A library with few such
  cells (for example S-phase cells only) needs parameters transferred from another library (`--params`).
- **`depth_agree` is weak on shallow or high-copy libraries.** It is 0.60 on a correct HCT116 diploid fit;
  `kcall_depth` is the stronger depth check.
- **Unlabelled `cycle_g`** assumes the most common λ mode is the G1 state. Ignore it for libraries enriched in G2
  cells, and use λ directly.
- **Resolution.** The arrays are at 500 kb; segments shorter than one bin cannot be called.
