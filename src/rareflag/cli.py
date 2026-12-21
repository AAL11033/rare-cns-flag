"""Command line: python -m rareflag <command> ...   (or `rareflag <command>` once installed)

  download     fetch GSE90496 files from GEO (about 9.2 GB in total)
  prepare      parse labels + stream the beta matrix into a probe pool (.npz)
  classes      list methylation classes and sample counts
  benchmark    run the leave-one-class-out rare-tumor flag benchmark
  download --validation, prepare-validation, validate
               external validation on GSE109379
  smoke        run everything on small synthetic data (no download)
"""

from __future__ import annotations

import argparse
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

DEFAULT_DATA = Path("data")


def _paths(data_dir: Path) -> dict[str, Path]:
    raw, proc = data_dir / "raw", data_dir / "processed"
    return {
        "series_matrix": raw / "GSE90496_series_matrix.txt.gz",
        "class_descriptions": raw / "GSE90496_methylationclassdescription.xlsx",
        "beta": raw / "GSE90496_beta.txt.gz",
        "probe_annotation": raw / "GPL13534_probes.csv.gz",
        "samples": proc / "samples.csv",
        "pool": proc / "pool.npz",
        "val_series_matrix": raw / "GSE109379_series_matrix.txt.gz",
        "val_beta": raw / "GSE109379_processed_data.txt.gz",
        "val_samples": proc / "val_samples.csv",
        "val_pool": proc / "val_pool.npz",
    }


def cmd_download(a):
    from .download import download_all, download_validation

    if a.open:
        from .download import download_open

        download_open(Path(a.data_dir), a.open)
    elif a.validation:
        download_validation(Path(a.data_dir))
    else:
        download_all(Path(a.data_dir), skip_beta=a.skip_beta)


def cmd_prepare_validation(a):
    import numpy as np

    from .metadata import parse_series_matrix
    from .preprocess import extract_probes

    p = _paths(Path(a.data_dir))
    meta = parse_series_matrix(p["val_series_matrix"])
    meta.to_csv(p["val_samples"], index=False)
    print(f"  external labels: {len(meta)} samples, {meta['label'].nunique()} classes -> {p['val_samples']}")
    # which probes does the external cohort have at all?
    import gzip

    with gzip.open(p["val_beta"], "rt") as fh:
        fh.readline()
        val_probes = [ln.split("\t", 1)[0] for ln in fh]
    probe_list = p["val_samples"].with_name("val_probes.txt")
    probe_list.write_text("\n".join(val_probes) + "\n")
    print(f"  external cohort has {len(val_probes):,} probes -> {probe_list}")

    pool_path = Path(a.pool or p["pool"])
    with np.load(pool_path) as z:
        probes, fill = z["probes"], z["X"].mean(axis=0)
    share = len(set(probes) & set(val_probes)) / len(probes)
    if share < 0.95:
        print(f"\n  STOP: only {share:.0%} of the probes in {pool_path.name} exist in the external cohort.\n"
              f"  Build a reference pool from the shared probes, then rerun this step:\n"
              f"    python -m rareflag prepare --include-file {probe_list} --out data/processed/pool_shared.npz\n"
              f"    python -m rareflag prepare-validation --pool data/processed/pool_shared.npz\n")
        raise SystemExit(1)
    stats = extract_probes(p["val_beta"], a.out or p["val_pool"], probes, fill)
    print(f"  external pool written: {stats}")


def cmd_validate(a):
    import numpy as np

    from .benchmark import resolve_holdouts
    from .preprocess import load_dataset
    from .validate import run_validation

    p = _paths(Path(a.data_dir))
    Xr, mr, pr = load_dataset(a.pool or p["pool"], p["samples"])
    Xv, mv, pv = load_dataset(a.val_pool or p["val_pool"], p["val_samples"])
    if list(pr) != list(pv):
        raise SystemExit("reference and external pools have different probes; rerun prepare-validation")
    with np.load(a.val_pool or p["val_pool"]) as z:
        found = z["found"].mean() if "found" in z else 1.0
    if found < 0.95:
        raise SystemExit(f"only {found:.0%} of pool probes were found in the external cohort; see prepare-validation")
    print(f"  reference {Xr.shape[0]} samples, external {Xv.shape[0]} samples, {Xr.shape[1]:,} probes")
    preset = None if (a.holdout or a.holdout_family) else a.preset
    holdouts = resolve_holdouts(mr, a.holdout, a.holdout_family, preset)
    out = Path(a.out) if a.out else Path("results") / time.strftime("validation_%Y%m%d_%H%M%S")
    run_validation(Xr, mr, Xv, mv, holdouts, _bench_config(a), out)
    print((out / "summary.md").read_text(encoding="utf-8"))


def cmd_open_test(a):
    import numpy as np

    from .opentest import align_probes, load_cohorts, run
    from .preprocess import load_dataset

    p = _paths(Path(a.data_dir))
    Xr, mr, pr = load_dataset(a.pool or p["pool"], p["samples"])
    cohorts = load_cohorts(Path(a.data_dir) / "open", pr, a.cohort or ["pinned", "bcor", "stjude"])
    Xr, pr, cohorts = align_probes(Xr, pr, cohorts)
    out = Path(a.out) if a.out else Path("results") / time.strftime("opentest_%Y%m%d_%H%M%S")
    run(Xr, mr, pr, cohorts, _bench_config(a), out, n_cal=a.n_cal, draws=a.draws)
    print((out / "summary.md").read_text(encoding="utf-8"))


def _open_data(a):
    """Reference pool + public cohorts on shared probes, prepared as in open-test. Cached in data/processed."""
    import numpy as np
    import pandas as pd

    from .opentest import align_probes, load_cohorts, prepare_cohorts
    from .preprocess import load_dataset

    p = _paths(Path(a.data_dir))
    Xr, mr, pr = load_dataset(a.pool or p["pool"], p["samples"])
    names = sorted(a.cohort)
    cache = Path(a.data_dir) / "processed" / f"open_{'_'.join(names)}.npz"
    z = np.load(cache, allow_pickle=False) if cache.exists() else None
    keep = np.isin(pr, z["probes"]) if z is not None else None
    if z is not None and not np.array_equal(pr[keep], z["probes"]):  # cached for another pool: columns would not line up
        print(f"  {cache.name} was made with a different probe pool; rebuilding it")
        z.close()
        z = None
    if z is not None:
        cohorts = {n: (z[f"X_{n}"], pd.read_csv(cache.with_name(cache.stem + f"_{n}.csv"))) for n in names}
        print(f"  cached cohorts {', '.join(names)}: {keep.sum():,} probes")
        return Xr[:, keep], mr, pr[keep], cohorts
    cohorts = load_cohorts(Path(a.data_dir) / "open", pr, names)
    Xr, pr, cohorts = align_probes(Xr, pr, cohorts)
    cohorts = prepare_cohorts(Xr, cohorts)
    np.savez(cache, probes=pr, **{f"X_{n}": X for n, (X, _) in cohorts.items()})
    for n, (_, lab) in cohorts.items():
        lab.to_csv(cache.with_name(cache.stem + f"_{n}.csv"), index=False)
    return Xr, mr, pr, cohorts


def cmd_new_types(a):
    import pandas as pd

    from . import newtypes as nt

    Xr, mr, pr, cohorts = _open_data(a)
    out = Path(a.out) if a.out else Path("results") / time.strftime("newtypes_%Y%m%d_%H%M%S")
    fs = clusters = recovery = metrics = None
    if "fewshot" in a.study:
        pred = nt.fewshot(Xr, mr, cohorts, ns=a.n, draws=a.draws, k_features=a.k_features,
                          n_estimators=a.n_estimators, seed=a.seed, checkpoint_dir=out / "checkpoints")
        fs = nt.summarize_fewshot(pred)
        nt.save(out, fewshot_predictions=pred, fewshot=fs)
    if "discover" in a.study:
        scores = pd.read_csv(Path(a.scores) / "scores.csv.gz")
        flagged = nt.flagged_from_scores(scores, a.method, a.false_alarm)
        lab, clusters, recovery, metrics = nt.discover(Xr, cohorts, flagged, k_features=a.k_features,
                                                       min_cluster=a.min_cluster, seed=a.seed)
        nt.save(out, discover_tumors=lab, discover_clusters=clusters, discover_recovery=recovery,
                discover_metrics=metrics)
    md = nt.to_markdown(fs, clusters, recovery, metrics)
    (out / "summary.md").write_text(md, encoding="utf-8")
    print(md)


def cmd_two_threshold(a):
    from .orflag import run

    _, md = run(a.run, a.n_cal, a.draws, a.false_alarm, a.seed)
    print(md)


def cmd_intervals(a):
    from .intervals import run

    run(a.results, a.boot, a.draws, a.false_alarm, a.seed)
    print((Path(a.results) / "intervals" / "summary.md").read_text(encoding="utf-8"))


def cmd_recalibrate(a):
    from .recalibrate import run

    _, md = run(a.run, a.n_cal, a.draws, a.false_alarm, a.seed)
    print(md)


def cmd_prepare(a):
    from .metadata import parse_series_matrix
    from .preprocess import build_feature_pool, load_exclusions

    p = _paths(Path(a.data_dir))
    meta = parse_series_matrix(a.series_matrix or p["series_matrix"])
    p["samples"].parent.mkdir(parents=True, exist_ok=True)
    meta.to_csv(p["samples"], index=False)
    print(f"  labels: {len(meta)} samples, {meta['label'].nunique()} classes -> {p['samples']}")
    if a.labels_only:
        return

    ann = a.annotation or (p["probe_annotation"] if p["probe_annotation"].exists() else None)
    if ann is None:
        print("  warning: no probe annotation found; X/Y and SNP probes will NOT be removed")
    exclude = load_exclusions(ann, a.exclude_file)
    print(f"  excluding {len(exclude):,} probes (X/Y chromosomes, SNP within 10 bp, extra list)")
    var_skip = None
    if a.variance_exclude_class or a.variance_exclude_family:
        m = meta["label"].isin(a.variance_exclude_class) | meta["family"].isin(a.variance_exclude_family)
        var_skip = set(meta.loc[m, "sample_id"])
        print(f"  ranking probes without {len(var_skip)} samples of {a.variance_exclude_class + a.variance_exclude_family}")
    include = None
    if a.include_file:
        include = {ln.strip() for ln in open(a.include_file) if ln.strip()}
        print(f"  only considering {len(include):,} probes listed in {a.include_file}")
    stats = build_feature_pool(
        a.beta or p["beta"], a.out or p["pool"], exclude=exclude,
        pool_size=a.pool_size, chunksize=a.chunksize, max_rows=a.max_rows,
        variance_exclude_samples=var_skip, include=include,
    )
    print(f"  pool written: {stats}")


def cmd_classes(a):
    p = _paths(Path(a.data_dir))
    meta = pd.read_csv(a.samples or p["samples"])
    names = _names(p)
    counts = meta.groupby(["family", "label"]).size().rename("n").reset_index()
    for _, r in counts.sort_values(["family", "label"]).iterrows():
        print(f"  {r['n']:4d}  {r['label']:<22} {names.get(r['label'], '')}")
    print(f"  {len(meta)} samples, {meta['label'].nunique()} classes, {meta['family'].nunique()} families")


def _names(p) -> dict[str, str]:
    if p["class_descriptions"].exists():
        from .metadata import read_class_descriptions

        return read_class_descriptions(p["class_descriptions"])
    return {}


def _bench_config(a):
    from .benchmark import BenchConfig

    return BenchConfig(
        model=a.model, k_features=a.k_features, pca_components=a.pca, knn_k=a.knn_k,
        repeats=a.repeats, test_frac=a.test_frac, seed=a.seed, C=a.C, false_alarm=a.false_alarm,
        n_estimators=a.n_estimators, combine=a.combine, calib_frac=a.calib_frac,
        baselines=getattr(a, "baselines", False),
    )


def cmd_benchmark(a):
    from .benchmark import resolve_holdouts, run_benchmark
    from .preprocess import load_dataset

    p = _paths(Path(a.data_dir))
    X, meta, _ = load_dataset(a.pool or p["pool"], a.samples or p["samples"])
    print(f"  data: {X.shape[0]} samples x {X.shape[1]:,} pooled probes, {meta['label'].nunique()} classes")
    preset = None if (a.holdout or a.holdout_family or a.all_classes) else a.preset
    holdouts = resolve_holdouts(meta, a.holdout, a.holdout_family, preset, a.all_classes)
    out = Path(a.out) if a.out else Path("results") / time.strftime("run_%Y%m%d_%H%M%S")
    run_benchmark(X, meta, holdouts, _bench_config(a), out, names=_names(p))
    print((out / "summary.md").read_text(encoding="utf-8"))


def cmd_smoke(a):
    """Synthetic end-to-end run: GEO-format files -> parser -> pool -> benchmark."""
    from .benchmark import resolve_holdouts, run_benchmark
    from .metadata import parse_series_matrix
    from .preprocess import build_feature_pool, load_dataset
    from .synthetic import make_synthetic, write_geo_like

    tmp = Path(a.out) if a.out else Path(tempfile.mkdtemp(prefix="rareflag_smoke_"))
    X, meta = make_synthetic(n_features=a.n_features, seed=a.seed)
    files = write_geo_like(tmp / "raw", X, meta)
    samples = parse_series_matrix(files["series_matrix"])
    samples.to_csv(tmp / "samples.csv", index=False)
    stats = build_feature_pool(files["beta"], tmp / "pool.npz", pool_size=min(2000, a.n_features), chunksize=500)
    print(f"  synthetic pool: {stats}")
    Xp, metap, _ = load_dataset(tmp / "pool.npz", tmp / "samples.csv")
    holdouts = resolve_holdouts(metap, classes=["FAR", "FAMA, C1"], families=["FAMB"])
    a.k_features = min(a.k_features, 1000)
    run_benchmark(Xp, metap, holdouts, _bench_config(a), tmp / "results")
    print((tmp / "results" / "summary.md").read_text(encoding="utf-8"))
    print(f"  smoke test files in {tmp}")


MRI_DIR = Path("data") / "mri"


def cmd_mri_download(a):
    from .mri.figshare import build_index, download

    slices = download(MRI_DIR / "raw")
    idx = build_index(slices)
    idx.to_csv(MRI_DIR / "index.csv", index=False)
    print(f"  {len(idx)} slices, {idx['pid'].nunique()} patient IDs -> {MRI_DIR / 'index.csv'}")


def cmd_mri_embed(a):
    from .mri.embed import embed_slices

    idx = pd.read_csv(MRI_DIR / "index.csv", dtype={"pid": str})
    for view in a.view:
        out = MRI_DIR / "emb" / f"{a.model}_{view}.npz"
        print(f"  {embed_slices(idx, a.model, view, out, batch_size=a.batch_size)} -> {out}")


def cmd_mri_benchmark(a):
    from .mri.bench import MRIConfig, load, run_all

    emb = Path(a.emb) if a.emb else MRI_DIR / "emb" / f"{a.model}_{a.view}.npz"
    E, meta = load(MRI_DIR / "index.csv", emb)
    print(f"  {E.shape[0]} slices x {E.shape[1]} dims, {meta['patient'].nunique()} patients")
    out = Path(a.out) if a.out else Path("results") / f"mri_{emb.stem}"
    run_all(E, meta, MRIConfig(pca_components=a.pca, C=a.C, n_folds=a.folds, seed=a.seed), out)
    print((out / "summary.md").read_text(encoding="utf-8"))


VOL_DIR = Path("data") / "mri3d"


def cmd_vol_index(a):
    from .mri.volumes import index_collection

    df = index_collection(a.root, a.label, a.collection, a.metadata, a.id_col, a.site_col, a.fallback_site_col,
                          patient_from=a.patient_from, site=a.site)
    skipped = df.attrs.get("skipped", [])
    out = VOL_DIR / "cases.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        old = pd.read_csv(out, dtype=str)
        old = old[old["collection"] != a.collection]  # re-indexing a collection replaces it
        df = pd.concat([old, df], ignore_index=True)
    df.to_csv(out, index=False)
    mine = df[df["collection"] == a.collection]
    print(f"  {a.collection}: {len(mine)} complete cases, {mine['patient'].nunique()} patients, label={a.label}")
    print("  sites: " + ", ".join(f"{k} ({v})" for k, v in mine.groupby('site')['patient'].nunique().items()))
    if skipped:
        print(f"  {len(skipped)} folders/cases skipped for missing t1c, t2f or mask, e.g. {skipped[0].get('case')}")
    print(f"  all collections -> {out}: " + ", ".join(f"{k} {v}" for k, v in df.groupby('label')['patient'].nunique().items()))


def cmd_vol_embed(a):
    from .mri.volumes import embed_cases

    cases = pd.read_csv(VOL_DIR / "cases.csv", dtype=str)
    out = VOL_DIR / "emb" / f"{a.model}_{a.n_slices}sl_{a.context}.npz"
    print(f"  {embed_cases(cases, a.model, out, n_slices=a.n_slices, context=a.context)} -> {out}")


def cmd_vol_benchmark(a):
    from .mri.bench import MRIConfig, experiments_by_site, run_all

    cases = pd.read_csv(VOL_DIR / "cases.csv", dtype=str)
    emb = Path(a.emb) if a.emb else VOL_DIR / "emb" / f"{a.model}_{a.n_slices}sl_{a.context}.npz"
    with np.load(emb) as z:
        E, ids = z["emb"].astype(np.float64), list(z["case"])
    meta = cases.set_index("case").loc[ids].reset_index()
    print(f"  {len(meta)} cases x {E.shape[1]} dims; patients per type: "
          + ", ".join(f"{k} {v}" for k, v in meta.groupby('label')['patient'].nunique().items()))
    out = Path(a.out) if a.out else Path("results") / f"mri3d_{emb.stem}"
    run_all(E, meta, MRIConfig(pca_components=a.pca, C=a.C, n_folds=a.folds, seed=a.seed), out,
            experiments_fn=experiments_by_site)
    print((out / "summary.md").read_text(encoding="utf-8"))


def cmd_vol_features(a):
    from .mri.features import feature_table, univariate_auroc

    cases = pd.read_csv(VOL_DIR / "cases.csv", dtype=str)
    out = VOL_DIR / "emb" / "features.npz"
    print(f"  {feature_table(cases, out, n_jobs=a.jobs)} -> {out}")
    uni = univariate_auroc(out.with_suffix(".csv"), VOL_DIR / "cases.csv")
    uni.round(3).to_csv(Path("results") / "mri3d_feature_auroc.csv")
    print("  single-feature AUROC, this type vs the rest (0.5 = no signal):")
    print(uni.round(2).to_string())


def cmd_brats_list(a):
    from .mri.synapse import list_entity

    for r in list_entity(a.entity, a.depth):
        size = f"{r['size_mb']:>10.1f} MB" if "size_mb" in r else " " * 13
        print(f"{'  ' * r['level']}{r['id']:<14}{size}  {r['type']:<10} {r['name']}{'  [' + r['error'] + ']' if 'error' in r else ''}")


def cmd_brats_download(a):
    from .mri.synapse import download

    out = Path(a.out or Path("data") / "brats" / a.entity)
    files = download(a.entity, out)
    print(f"  {len(files)} files in {out}")


def _add_bench_args(sp, k_default=10_000, repeats_default=3):
    g = sp.add_argument_group("benchmark settings")
    g.add_argument("--model", choices=["logreg", "rf", "rf_cal"], default="logreg",
                   help="rf_cal = random forest + calibration, closest to the Heidelberg classifier")
    g.add_argument("--n-estimators", type=int, default=500, help="trees for rf / rf_cal")
    g.add_argument("--k-features", type=int, default=k_default, help="probes used per fold (picked on training data)")
    g.add_argument("--pca", type=int, default=64, help="PCA size for mahalanobis/knn scores")
    g.add_argument("--knn-k", type=int, default=10)
    g.add_argument("--repeats", type=int, default=repeats_default)
    g.add_argument("--test-frac", type=float, default=0.2)
    g.add_argument("--C", type=float, default=0.1, help="inverse regularisation for logreg")
    g.add_argument("--false-alarm", type=float, default=0.05, help="false-alarm rate for the 'caught' metric")
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--combine", action="store_true",
                   help="also report combined flags (confidence OR distance); holds back part of training data")
    g.add_argument("--calib-frac", type=float, default=0.15, help="training share held back when --combine is set")
    g.add_argument("--baselines", action="store_true",
                   help="also score with published methods: 1D-SSA (St. Jude) and OpenMax (SNUH), on a small MLP")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="rareflag", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default=str(DEFAULT_DATA))
    sub = ap.add_subparsers(dest="cmd", required=True)

    sp = sub.add_parser("download", help="fetch GSE90496 from GEO")
    sp.add_argument("--skip-beta", action="store_true", help="only the small files (labels, names, probe annotation)")
    sp.add_argument("--validation", action="store_true", help="download the external cohort GSE109379 (~373 MB)")
    sp.add_argument("--open", nargs="+", choices=["pinned", "bcor", "stjude", "boldrini"],
                    help="download public cohorts for open-test (pinned ~190 MB, bcor ~430 MB, stjude ~2.9 GB, boldrini ~1.8 GB)")
    sp.set_defaults(func=cmd_download)

    sp = sub.add_parser("prepare-validation", help="labels + reference-pool probes for GSE109379")
    sp.add_argument("--pool", help="reference pool to copy the probe list from")
    sp.add_argument("--out")
    sp.set_defaults(func=cmd_prepare_validation)

    sp = sub.add_parser("validate", help="train on GSE90496, test unchanged on GSE109379")
    sp.add_argument("--pool")
    sp.add_argument("--val-pool")
    sp.add_argument("--holdout", action="append", default=[])
    sp.add_argument("--holdout-family", action="append", default=[])
    sp.add_argument("--preset", default="infant")
    sp.add_argument("--out")
    _add_bench_args(sp)
    sp.set_defaults(func=cmd_validate)

    sp = sub.add_parser("open-test", help="train on all of GSE90496, score public cohorts with new tumor types")
    sp.add_argument("--pool")
    sp.add_argument("--cohort", action="append", choices=["pinned", "bcor", "boldrini", "stjude"],
                    help="repeatable; default pinned, bcor and stjude. boldrini needs the series matrix as corrected on GEO on 18 Dec 2026; see opentest.py")
    sp.add_argument("--n-cal", type=int, nargs="+", default=[20, 50, 100])
    sp.add_argument("--draws", type=int, default=200)
    sp.add_argument("--out")
    _add_bench_args(sp)
    sp.set_defaults(func=cmd_open_test)

    sp = sub.add_parser("prepare", help="labels + probe pool")
    sp.add_argument("--series-matrix")
    sp.add_argument("--beta")
    sp.add_argument("--annotation", help="probe annotation CSV from `download` (default: data/raw/GPL13534_probes.csv.gz)")
    sp.add_argument("--exclude-file", help="extra probes to drop, one per line (e.g. cross-reactive probes)")
    sp.add_argument("--include-file", help="only consider probes listed here, one per line (e.g. val_probes.txt)")
    sp.add_argument("--out")
    sp.add_argument("--pool-size", type=int, default=40_000)
    sp.add_argument("--chunksize", type=int, default=10_000)
    sp.add_argument("--max-rows", type=int, help="read only the first N probes (quick trial)")
    sp.add_argument("--labels-only", action="store_true", help="only write samples.csv")
    sp.add_argument("--variance-exclude-class", action="append", default=[],
                    help="ignore this class when ranking probes (leakage-free pool for a held-out class)")
    sp.add_argument("--variance-exclude-family", action="append", default=[],
                    help="ignore this family when ranking probes")
    sp.set_defaults(func=cmd_prepare)

    sp = sub.add_parser("classes", help="list classes and counts")
    sp.add_argument("--samples")
    sp.set_defaults(func=cmd_classes)

    sp = sub.add_parser("benchmark", help="leave-one-class-out rare-tumor flag benchmark")
    sp.add_argument("--pool")
    sp.add_argument("--samples")
    sp.add_argument("--holdout", action="append", default=[], help='class to hide, e.g. "ETMR" (repeatable)')
    sp.add_argument("--holdout-family", action="append", default=[], help='family to hide, e.g. "ATRT" (repeatable)')
    sp.add_argument("--preset", default="infant", help="used when no --holdout/--holdout-family is given")
    sp.add_argument("--all-classes", action="store_true", help="hide every class in turn (slow)")
    sp.add_argument("--out", help="results directory (default results/run_<time>)")
    _add_bench_args(sp)
    sp.set_defaults(func=cmd_benchmark)

    sp = sub.add_parser("mri-download", help="MRI: fetch the Figshare brain tumor dataset (~880 MB) and index it")
    sp.set_defaults(func=cmd_mri_download)

    sp = sub.add_parser("mri-embed", help="MRI: embed slices with a pretrained image model")
    sp.add_argument("--model", default="dinov2_vitb14", choices=["dinov2_vits14", "dinov2_vitb14", "biomedclip"])
    sp.add_argument("--view", action="append", choices=["crop", "full"], help="repeatable; default both")
    sp.add_argument("--batch-size", type=int, default=32)
    sp.set_defaults(func=lambda a: cmd_mri_embed(a) if a.view else cmd_mri_embed(argparse.Namespace(**{**vars(a), "view": ["crop", "full"]})))

    sp = sub.add_parser("mri-benchmark", help="MRI: hide-one-tumor-type benchmark with site and random controls")
    sp.add_argument("--model", default="dinov2_vitb14")
    sp.add_argument("--view", default="crop", choices=["crop", "full"])
    sp.add_argument("--emb", help="embedding .npz (overrides --model/--view)")
    sp.add_argument("--pca", type=int, default=32)
    sp.add_argument("--C", type=float, default=0.1)
    sp.add_argument("--folds", type=int, default=5)
    sp.add_argument("--seed", type=int, default=0)
    sp.add_argument("--out")
    sp.set_defaults(func=cmd_mri_benchmark)

    sp = sub.add_parser("recalibrate", help="simulate per-site threshold recalibration from a validation run's scores")
    sp.add_argument("--run", required=True, help="validation output folder containing scores.csv.gz")
    sp.add_argument("--n-cal", type=int, nargs="+", default=[10, 20, 50, 100, 200])
    sp.add_argument("--draws", type=int, default=50)
    sp.add_argument("--false-alarm", type=float, default=0.05)
    sp.add_argument("--seed", type=int, default=0)
    sp.set_defaults(func=cmd_recalibrate)

    sp = sub.add_parser("new-types", help="recognise new tumor types from a few examples, and find candidate new types")
    sp.add_argument("--study", nargs="+", choices=["fewshot", "discover"], default=["fewshot", "discover"])
    sp.add_argument("--pool")
    sp.add_argument("--cohort", nargs="+", default=["bcor", "pinned", "stjude"], choices=["pinned", "bcor", "stjude"])
    sp.add_argument("--n", type=int, nargs="+", default=[1, 2, 3, 5, 10], help="examples of the new type to add")
    sp.add_argument("--draws", type=int, default=5, help="random draws of the examples per n")
    sp.add_argument("--k-features", type=int, default=10_000)
    sp.add_argument("--n-estimators", type=int, default=500)
    sp.add_argument("--scores", default="results/opentest_rf_cal", help="open-test run whose flags are clustered")
    sp.add_argument("--method", default="combo_msp_maha", help="flag used to pick tumors for discovery")
    sp.add_argument("--false-alarm", type=float, default=0.05)
    sp.add_argument("--min-cluster", type=int, default=5)
    sp.add_argument("--seed", type=int, default=0)
    sp.add_argument("--out")
    sp.set_defaults(func=cmd_new_types)

    sp = sub.add_parser("two-threshold", help="per-site thresholds for confidence and distance separately (from saved scores)")
    sp.add_argument("--run", required=True, help="a validate or open-test output folder")
    sp.add_argument("--n-cal", type=int, nargs="+", default=[20, 50, 100])
    sp.add_argument("--draws", type=int, default=200)
    sp.add_argument("--false-alarm", type=float, default=0.05)
    sp.add_argument("--seed", type=int, default=0)
    sp.set_defaults(func=cmd_two_threshold)

    sp = sub.add_parser("intervals", help="bootstrap 95%% confidence intervals for the main numbers (from saved scores)")
    sp.add_argument("--results", default="results", help="folder holding the saved runs")
    sp.add_argument("--boot", type=int, default=1000, help="bootstrap replicates")
    sp.add_argument("--draws", type=int, default=50, help="local calibration draws per replicate")
    sp.add_argument("--false-alarm", type=float, default=0.05)
    sp.add_argument("--seed", type=int, default=0)
    sp.set_defaults(func=cmd_intervals)

    sp = sub.add_parser("vol-index", help="3D MRI: index one downloaded collection (NIfTI) with its tumor type")
    sp.add_argument("--root", required=True, help="folder you downloaded/unzipped the collection into")
    sp.add_argument("--label", required=True, help="tumor type, e.g. pediatric_hgg, adult_glioma, metastasis")
    sp.add_argument("--collection", required=True, help="collection name, e.g. BraTS-PEDs")
    sp.add_argument("--metadata", help="optional metadata TSV/CSV with a site column")
    sp.add_argument("--id-col", default="BraTS-SubjectID")
    sp.add_argument("--site-col", default="Organization")
    sp.add_argument("--fallback-site-col", default="Source", help="used where the site column is blank")
    sp.add_argument("--patient-from", choices=["case", "folder"], default="case",
                    help="folder: patient id is the case's folder name (several scans per patient folder)")
    sp.add_argument("--site", help="site name for all cases without a metadata site (default: collection)")
    sp.set_defaults(func=cmd_vol_index)

    sp = sub.add_parser("vol-embed", help="3D MRI: embed every indexed case (tumor slices, T1c + FLAIR)")
    sp.add_argument("--model", default="biomedclip", choices=["dinov2_vits14", "dinov2_vitb14", "biomedclip"])
    sp.add_argument("--n-slices", type=int, default=5)
    sp.add_argument("--context", choices=["crop", "masked"], default="crop",
                    help="masked: blank everything beyond a 5-pixel margin around the tumor")
    sp.set_defaults(func=cmd_vol_embed)

    sp = sub.add_parser("vol-benchmark", help="3D MRI: hide-one-type benchmark with site and random controls")
    sp.add_argument("--model", default="biomedclip")
    sp.add_argument("--n-slices", type=int, default=5)
    sp.add_argument("--context", choices=["crop", "masked"], default="crop",
                    help="masked: blank everything beyond a 5-pixel margin around the tumor")
    sp.add_argument("--emb")
    sp.add_argument("--pca", type=int, default=32)
    sp.add_argument("--C", type=float, default=0.1)
    sp.add_argument("--folds", type=int, default=5)
    sp.add_argument("--seed", type=int, default=0)
    sp.add_argument("--out")
    sp.set_defaults(func=cmd_vol_benchmark)

    sp = sub.add_parser("vol-features", help="3D MRI: tumor shape and intensity features for every indexed case")
    sp.add_argument("--jobs", type=int, default=6)
    sp.set_defaults(func=cmd_vol_features)

    sp = sub.add_parser("brats-list", help="BraTS: list files under a Synapse ID (needs `synapse config` first)")
    sp.add_argument("entity", help="Synapse ID, e.g. syn12345678")
    sp.add_argument("--depth", type=int, default=2)
    sp.set_defaults(func=cmd_brats_list)

    sp = sub.add_parser("brats-download", help="BraTS: download a Synapse file or folder")
    sp.add_argument("entity", help="Synapse ID of a file or folder")
    sp.add_argument("--out", help="default data/brats/<entity>")
    sp.set_defaults(func=cmd_brats_download)

    sp = sub.add_parser("smoke", help="synthetic end-to-end test, no download")
    sp.add_argument("--n-features", type=int, default=3000)
    sp.add_argument("--out")
    _add_bench_args(sp, k_default=1000, repeats_default=2)
    sp.set_defaults(func=cmd_smoke)

    a = ap.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    sys.exit(main())
