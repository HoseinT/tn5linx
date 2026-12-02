"""End-to-end: simulate fragments with known copy number -> count -> build -> call, and check the recovered copy number."""
import shutil
import numpy as np, pandas as pd, pytest
from tn5linx.cli import main
from tn5linx.simulate import simulate

pytestmark = pytest.mark.skipif(not (shutil.which("tabix") and shutil.which("bgzip")), reason="needs tabix and bgzip (htslib)")


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    d = tmp_path_factory.mktemp("sim")
    simulate(str(d / "data"), n_cells=24, n_chroms=3, chrom_len=12_000_000, seed=3)
    main(["count", "--fragments", str(d / "data/fragments.tsv.gz"), "--cells", str(d / "data/cells.tsv"),
          "--genome", str(d / "data/genome.sizes"), "--out", str(d / "counts"), "-j", "2"])
    main(["build", "--counts", str(d / "counts"), "--out", str(d / "arrays")])
    return d


def score(d, stem):
    c = pd.read_csv(d / (stem + "_cells.tsv"), sep="\t")
    t = pd.read_csv(d / "data/cells.tsv", sep="\t")
    return c.merge(t, on="cell", suffixes=("", "_true"))


def test_call_without_labels(run):
    main(["call", "--arrays", str(run / "arrays"), "--segments", str(run / "data/segments.tsv"),
          "--out", str(run / "out/nolab"), "--quiet"])
    m = score(run, "out/nolab")
    assert len(m) == 24
    assert (m.label == "").all() or m.label.isna().all()
    # absolute DNA content (mean physical copies over autosomes) within 0.5 of the truth
    assert ((m.ploidy_call - m.true_ploidy).abs() < 0.5).mean() >= 0.95
    assert ((m.ploidy_cont - m.true_ploidy).abs() < 0.5).mean() >= 0.95
    # segment calls equal the true physical copies
    s = pd.read_parquet(run / "out/nolab_segments.parquet")
    t = pd.read_csv(run / "data/truth.tsv", sep="\t"); t["chrom"] = t.chrom.astype(str)
    j = s.merge(t, on=["cell", "chrom", "start_pos", "end_pos"])
    w = j.Mb
    assert (w * (j.k_call == j.true_copies)).sum() / w.sum() >= 0.95
    # replicated (G2) cells come out at twice the G1 scale without being told
    ratio = m.lam[m.label_true == "G2"].median() / m.lam[m.label_true == "G1"].median()
    assert 1.8 < ratio < 2.2


def test_call_with_labels_and_auto(run, tmp_path):
    main(["call", "--arrays", str(run / "arrays"), "--segments", str(run / "data/segments.tsv"),
          "--labels", str(run / "data/cells.tsv"), "--learn-exclude", "labels", "--out", str(run / "out/lab"), "--quiet"])
    m = score(run, "out/lab")
    assert ((m.ploidy_call - m.true_ploidy).abs() < 0.5).mean() >= 0.95
    assert set(m.cycle_src) == {"label"}
    main(["segment", "--arrays", str(run / "arrays"), "--out", str(run / "seg.tsv")])
    main(["call", "--arrays", str(run / "arrays"), "--segments", str(run / "seg.tsv"), "--learn-exclude", "auto",
          "--nseg", str(run / "seg.tsv"), "--out", str(run / "out/auto"), "--quiet"])
    m = score(run, "out/auto")
    assert ((m.ploidy_call - m.true_ploidy).abs() < 0.5).mean() >= 0.9
    assert m.z_excess.notna().all()


def test_params_transfer(run):
    main(["call", "--arrays", str(run / "arrays"), "--segments", str(run / "data/segments.tsv"),
          "--out", str(run / "out/base"), "--quiet"])
    main(["call", "--arrays", str(run / "arrays"), "--segments", str(run / "data/segments.tsv"),
          "--params", str(run / "out/base_params.npz"), "--guard", "flag", "--out", str(run / "out/fixed"), "--quiet"])
    a = score(run, "out/base"); b = score(run, "out/fixed")
    assert np.allclose(a.lam_snap.values, b.lam_snap.values, rtol=1e-6)
