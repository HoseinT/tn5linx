#!/usr/bin/env bash
# Synthetic example: 40 cells (about 60 % G1, 40 % G2), three 15 Mb chromosomes, shared and private copy-number
# changes. Generates the data (about 13 MB, ~15 s), then runs count -> build -> call without labels and prints the
# recovered DNA content against the truth.
set -euo pipefail
cd "$(dirname "$0")"
D=data; O=out
[ -s $D/fragments.tsv.gz ] || tn5linx simulate --out $D --seed 1
tn5linx count --fragments $D/fragments.tsv.gz --cells $D/cells.tsv --genome $D/genome.sizes --out $O/counts -j 4
tn5linx build --counts $O/counts --out $O/arrays
tn5linx call --arrays $O/arrays --segments $D/segments.tsv --out $O/run/example
python - <<'PY'
import pandas as pd
c = pd.read_csv("out/run/example_cells.tsv", sep="\t")
t = pd.read_csv("data/cells.tsv", sep="\t")
m = c.merge(t, on="cell", suffixes=("", "_true"))
print(m[["cell", "label_true", "true_ploidy", "lam", "ploidy_call"]].to_string(index=False))
print("cells within 0.5 of the true DNA content: %.3f" % ((m.ploidy_call - m.true_ploidy).abs() < 0.5).mean())
PY
