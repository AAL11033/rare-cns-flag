"""Bootstrap 95% confidence intervals for the main numbers, from saved scores (nothing is refitted).

Tumors are resampled with replacement, separately within each group (held-out reference tumors,
external known tumors, external new-type tumors, hidden-class tumors). A tumor keeps all of its
scores (every method and every repeat), so detectors are compared on the same resampled tumors
(paired), and the three repeats are not treated as independent tumors. In each replicate every
statistic is recomputed exactly as in the original analysis:

  reference threshold  (1 - false_alarm) quantile of the resampled held-out reference tumors
  local thresholds     fresh random draws of N resampled known tumors (rareflag.recalibrate /
                       rareflag.orflag rules); false alarms on the remaining known tumors

The interval is the 2.5th to 97.5th percentile over replicates. When a share is 0% or 100% (for
example all 20 EP300::BCOR tumors flagged), resampling tumors that all agree shows no spread, so
the exact Clopper-Pearson interval on the number of tumors is reported instead, widened by the
percentile interval where replicates did vary (a re-set threshold can still move the share).

No interval is given for false alarms under local thresholds. Those thresholds are set to hit the
target by construction, and resampling with replacement puts duplicated tumors exactly at the
threshold, which biases the bootstrap downward. Their spread between labs is reported instead by
rareflag.recalibrate and rareflag.orflag (the rate 1 lab in 10 exceeds).

Hidden-type benchmark (GSE90496): when the run saved the held-out known tumors' scores
(known_scores.csv.gz, written by rareflag.benchmark), hidden tumors and each repeat's known tumors
are both resampled and the threshold is re-set in every replicate, as for the other cohorts.
Older runs saved only the hidden tumors' scores. For those, the flagged tumors are recovered as
the k highest scores in each repeat (k = caught share x n) and only hidden tumors are resampled,
so the intervals leave out the threshold's own uncertainty and are somewhat too narrow.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

CONF, DIST, COMB = "msp", "mahalanobis", "combo_msp_maha"
TWO = "two_thresholds"  # orflag "or_matched_local": confidence OR distance, each with its own threshold


# ---------------------------------------------------------------- small exact helpers
def auroc(known: np.ndarray, unknown: np.ndarray) -> float:
    """Mann-Whitney AUROC (ties count one half); same value as sklearn's roc_auc_score."""
    k = np.sort(known)
    lo, hi = np.searchsorted(k, unknown, "left"), np.searchsorted(k, unknown, "right")
    return float((lo + 0.5 * (hi - lo)).sum() / (len(k) * len(unknown)))


def clopper_pearson(x: int, n: int, level: float = 0.95) -> tuple[float, float]:
    a = (1 - level) / 2
    lo = 0.0 if x == 0 else float(beta.ppf(a, x, n - x + 1))
    hi = 1.0 if x == n else float(beta.ppf(1 - a, x + 1, n - x))
    return lo, hi


def matched_thresholds(cal: np.ndarray, false_alarm: float, steps: int = 41) -> np.ndarray:
    """orflag.matched_thresholds for many calibration sets at once. cal: (draws, n, 2) -> (draws, 2)."""
    levels = np.linspace(false_alarm / 2, false_alarm, steps)
    t = np.stack([np.quantile(cal, 1.0 - a, axis=1) for a in levels])  # (steps, draws, 2)
    rate = (cal[None] > t[:, :, None, :]).any(axis=3).mean(axis=2)  # (steps, draws)
    over = rate[1:] > false_alarm  # orflag raises the level until the union first exceeds the budget
    first = np.where(over.any(axis=0), over.argmax(axis=0), steps - 1)  # index into levels[1:]
    return t[first, np.arange(cal.shape[0])]  # level just before the first excess


def local_stats(known: np.ndarray, unk: np.ndarray, n: int, draws: int, rng: np.random.Generator,
                false_alarm: float, cols: list[str]) -> dict[str, tuple[float, float]]:
    """Mean (false alarm, caught) over `draws` local calibrations, per score column and for the
    two-threshold rule. known/unk: (rows, len(cols))."""
    nk = len(known)
    idx = np.argsort(rng.random((draws, nk)), axis=1)
    cal = known[idx[:, :n]]  # (draws, n, m)
    t = np.quantile(cal, 1.0 - false_alarm, axis=1)  # (draws, m)
    fa = ((known[None] > t[:, None]).sum(1) - (cal > t[:, None]).sum(1)) / (nk - n)
    caught = (unk[None] > t[:, None]).mean(1)
    out = {c: (float(fa[:, j].mean()), float(caught[:, j].mean())) for j, c in enumerate(cols)}
    if CONF in cols and DIST in cols:
        j = [cols.index(CONF), cols.index(DIST)]
        t2 = matched_thresholds(cal[:, :, j], false_alarm)[:, None]  # (draws, 1, 2)
        f_all = (known[None][..., j] > t2).any(-1).sum(1)
        f_cal = (cal[..., j] > t2).any(-1).sum(1)
        out[TWO] = (float(((f_all - f_cal) / (nk - n)).mean()), float((unk[None][..., j] > t2).any(-1).mean()))
    return out


def _resample(n: int, rng: np.random.Generator | None) -> np.ndarray:
    """Counts of each of n items in one bootstrap draw (all ones when rng is None: the original data)."""
    return np.ones(n, int) if rng is None else np.bincount(rng.integers(0, n, n), minlength=n)


# ---------------------------------------------------------------- open-world cohorts
class OpenWorld:
    """Saved open-test scores as arrays: per repeat, held-out reference tumors and external
    tumors (same row order in every repeat), one column per method."""

    def __init__(self, scores: pd.DataFrame, methods: list[str]):
        s = scores[scores["method"].isin(methods) & (scores["status"] != "skip")].copy()
        self.methods = methods
        ref = s[s["cohort"] == "reference"].copy()
        ref["pos"] = ref.groupby(["repeat", "method"], sort=False).cumcount()
        self.repeats = sorted(s["repeat"].unique())
        self.ref = [ref[ref["repeat"] == r].pivot(index="pos", columns="method", values="score")[methods].to_numpy()
                    for r in self.repeats]
        ext = s[s["cohort"] != "reference"]
        w = ext.pivot_table(index=["cohort", "status", "sample_id"], columns=["repeat", "method"], values="score")
        self.meta = w.index.to_frame(index=False)
        self.ext = [w[r][methods].to_numpy() for r in self.repeats]
        assert not any(np.isnan(x).any() for x in self.ext + self.ref)
        # strata resampled separately: each cohort's known tumors, each cohort's new-type tumors
        self.strata = {k: np.flatnonzero((self.meta["cohort"] == k[0]) & (self.meta["status"] == k[1]))
                       for k in self.meta.groupby(["cohort", "status"], sort=False).groups}

    def stats(self, rng, draws: int, false_alarm: float, n_cal: dict[str, int], local_seed_rng) -> dict:
        rows = np.concatenate([np.repeat(ix, _resample(len(ix), rng)) for ix in self.strata.values()])
        meta = self.meta.iloc[rows].reset_index(drop=True)
        ref_rows = [np.repeat(np.arange(len(x)), _resample(len(x), rng)) for x in self.ref]
        out = {}
        acc = {}
        for i, _ in enumerate(self.repeats):
            ref, ext = self.ref[i][ref_rows[i]], self.ext[i][rows]
            thr = np.quantile(ref, 1.0 - false_alarm, axis=0)
            for c in meta["cohort"].unique():
                k = ext[((meta["cohort"] == c) & (meta["status"] == "known")).to_numpy()]
                u = ext[((meta["cohort"] == c) & (meta["status"] == "novel")).to_numpy()]
                for j, m in enumerate(self.methods):
                    acc.setdefault((c, "reference", m, "caught"), []).append(float((u[:, j] > thr[j]).mean()))
                    if len(k):
                        acc.setdefault((c, "reference", m, "false_alarm"), []).append(float((k[:, j] > thr[j]).mean()))
                        acc.setdefault((c, "reference", m, "auroc"), []).append(auroc(k[:, j], u[:, j]))
                if c in n_cal:
                    if not len(k):  # PINNED: no known tumors of its own; the other cohorts' known tumors set it
                        k = ext[((meta["cohort"] != c) & (meta["status"] == "known")).to_numpy()]
                    n = n_cal[c]
                    for m, (fa, cg) in local_stats(k, u, n, draws, local_seed_rng, false_alarm, self.methods).items():
                        acc.setdefault((c, f"local N={n}", m, "false_alarm"), []).append(fa)
                        acc.setdefault((c, f"local N={n}", m, "caught"), []).append(cg)
        for key, v in acc.items():
            out[key] = float(np.mean(v))
        return out

    def n_tumors(self, cohort: str, statistic: str) -> int:
        st = "known" if statistic == "false_alarm" else "novel"
        return int(((self.meta["cohort"] == cohort) & (self.meta["status"] == st)).sum())


# ---------------------------------------------------------------- external validation (GSE109379)
class Validation:
    """Saved validation scores: one unit per hidden class and repeat (classes only, as in the paper)."""

    def __init__(self, scores: pd.DataFrame, methods: list[str]):
        s = scores[(scores["kind"] == "class") & scores["method"].isin(methods)]
        w = s.pivot_table(index=["holdout", "repeat", "group", "sample_id"], columns="method", values="score")[methods]
        self.methods = methods
        idx = w.index.to_frame(index=False)
        self.ref_ids = np.unique(idx.loc[idx["group"] == "ref_known", "sample_id"])
        self.unk_ids = np.unique(idx.loc[idx["group"] == "val_unknown", "sample_id"])
        val = np.unique(idx.loc[idx["group"] != "ref_known", "sample_id"])
        self.oth_ids = np.setdiff1d(val, self.unk_ids)
        self.units = []
        X = w.to_numpy()
        for (h, r), g in idx.groupby(["holdout", "repeat"], sort=False):
            part = {}
            for grp in ("ref_known", "val_known", "val_unknown"):
                gi = g.index[g["group"] == grp]
                part[grp] = (X[gi], idx.loc[gi, "sample_id"].to_numpy())
            self.units.append(part)
        self.n_unknown_tumors = len(self.unk_ids)

    def stats(self, rng, draws: int, false_alarm: float, n_cals: list[int], local_rng) -> dict:
        c_ref = dict(zip(self.ref_ids, _resample(len(self.ref_ids), rng)))
        c_ext = dict(zip(self.unk_ids, _resample(len(self.unk_ids), rng)))
        c_ext.update(zip(self.oth_ids, _resample(len(self.oth_ids), rng)))
        acc = {}
        for u in self.units:
            ref, kn, un = [np.repeat(x, [cnt[i] for i in ids], axis=0) for (x, ids), cnt in
                           zip((u["ref_known"], u["val_known"], u["val_unknown"]), (c_ref, c_ext, c_ext))]
            if not len(un):  # this class's external tumors all left out of the replicate
                continue
            thr = np.quantile(ref, 1.0 - false_alarm, axis=0)
            for j, m in enumerate(self.methods):
                acc.setdefault(("reference", m, "false_alarm"), []).append(((kn[:, j] > thr[j]).mean(), 1))
                acc.setdefault(("reference", m, "caught"), []).append(((un[:, j] > thr[j]).mean(), len(un)))
            for n in n_cals:
                for m, (fa, cg) in local_stats(kn, un, n, draws, local_rng, false_alarm, self.methods).items():
                    acc.setdefault((f"local N={n}", m, "false_alarm"), []).append((fa, 1))
                    acc.setdefault((f"local N={n}", m, "caught"), []).append((cg, len(un)))
        # false alarms: mean over units; caught: pooled over hidden tumors (weighted), as in recalibrate/orflag
        return {("GSE109379 hidden classes",) + k: float(np.average([a for a, _ in v], weights=[w for _, w in v]))
                for k, v in acc.items()}


# ---------------------------------------------------------------- hidden-type benchmark (GSE90496)
def hidden_flags(pred: pd.DataFrame, per_repeat: pd.DataFrame, methods: list[str]) -> pd.DataFrame:
    """Recover which hidden tumors were flagged: the k highest scores per holdout, repeat and method,
    k = caught share x n. Returns one row per hidden tumor and repeat with a 0/1 column per method."""
    out = pred[["holdout", "repeat", "sample_id"]].copy()
    for m in methods:
        out[m] = 0
        for (h, r), g in pred.groupby(["holdout", "repeat"], sort=False):
            rate = per_repeat.loc[(per_repeat.holdout == h) & (per_repeat.repeat == r) & (per_repeat.method == m),
                                  "detect_at_fa"].iloc[0]
            k = int(round(rate * len(g)))
            s = g[f"score_{m}"].sort_values(ascending=False)
            if 0 < k < len(s) and s.iloc[k - 1] == s.iloc[k]:
                raise ValueError(f"tied scores at the threshold for {h}, repeat {r}, {m}")
            out.loc[s.index[:k], m] = 1
    return out


def hidden_stats(flags: pd.DataFrame, methods: list[str], rng) -> dict:
    out = {}
    for h, g in flags.groupby("holdout", sort=False):
        per_tumor = g.groupby("sample_id")[methods].mean()  # share of repeats flagged
        w = _resample(len(per_tumor), rng)
        for m in methods:
            out[(f"GSE90496 hidden: {h}", "reference", m, "caught")] = float(np.average(per_tumor[m], weights=w)) \
                if w.sum() else np.nan
    return out


class Hidden:
    """Hidden-type benchmark with the held-out known tumors' scores saved. Per holdout and repeat:
    the hidden tumors (same tumors, same order, in every repeat) and that repeat's known test tumors."""

    MEAN = "mean of hidden types"

    def __init__(self, pred: pd.DataFrame, known: pd.DataFrame, methods: list[str], kinds: dict[str, str]):
        self.methods, self.kinds = methods, kinds
        cols = [f"score_{m}" for m in methods]
        self.units, self.n = {}, {}
        for h, g in pred.groupby("holdout", sort=False):
            un, kn, ids = [], [], None
            for r, gr in g.groupby("repeat", sort=True):
                gr = gr.sort_values("sample_id")
                if ids is not None and list(gr["sample_id"]) != ids:
                    raise ValueError(f"hidden tumors differ between repeats for {h}")
                ids = list(gr["sample_id"])
                k = known[(known["holdout"] == h) & (known["repeat"] == r)]
                if not len(k):
                    raise ValueError(f"no known-tumor scores for {h}, repeat {r}")
                un.append(gr[cols].to_numpy())
                kn.append(k[cols].to_numpy())
            self.units[h], self.n[h] = (un, kn), len(ids)
        # distinct tumors behind the mean: a hidden family is made of tumors already counted in its classes
        self.n[self.MEAN] = sum(n for h, n in self.n.items() if kinds.get(h) == "class")

    def stats(self, rng, false_alarm: float) -> dict:
        out, per_type = {}, {}
        for h, (un, kn) in self.units.items():
            rows = np.repeat(np.arange(self.n[h]), _resample(self.n[h], rng))  # same hidden tumors in every repeat
            caught, auc = [], []
            for u, k in zip(un, kn):
                u, k = u[rows], k[np.repeat(np.arange(len(k)), _resample(len(k), rng))]
                caught.append((u > np.quantile(k, 1.0 - false_alarm, axis=0)).mean(axis=0))
                auc.append([auroc(k[:, j], u[:, j]) for j in range(len(self.methods))])
            for j, m in enumerate(self.methods):
                for stat, v in (("caught", caught), ("auroc", auc)):
                    val = float(np.mean([x[j] for x in v]))
                    out[(f"GSE90496 hidden: {h}", "reference", m, stat)] = val
                    per_type.setdefault((m, stat), []).append(val)
        # unweighted mean over every hidden class and family, as quoted in the paper. A hidden family
        # is resampled separately from its own classes, so this interval is slightly too narrow.
        for (m, stat), v in per_type.items():
            out[(f"GSE90496 hidden: {self.MEAN}", "reference", m, stat)] = float(np.mean(v))
        return out


# ---------------------------------------------------------------- bootstrap driver
def bootstrap(stat_fn, n_boot: int, seed: int) -> tuple[dict, pd.DataFrame]:
    """stat_fn(rng_or_None, local_rng) -> {key: value}. Returns the estimate on the original data
    and one row per replicate."""
    est = stat_fn(None, np.random.default_rng(seed))
    rng, local = np.random.default_rng(seed + 1), np.random.default_rng(seed + 2)
    reps = pd.DataFrame([stat_fn(rng, local) for _ in range(n_boot)])
    return est, reps


def interval_rows(est: dict, reps: pd.DataFrame, n_tumors) -> list[dict]:
    rows = []
    for key, e in est.items():
        x = reps[key].dropna().to_numpy()
        lo, hi = np.percentile(x, [2.5, 97.5])
        how = "bootstrap"
        n = n_tumors(key)
        if key[1].startswith("local") and key[3] == "false_alarm":  # see the module docstring
            lo, hi, how = np.nan, np.nan, "none"
        if how != "none" and key[-1] in ("caught", "false_alarm") and e in (0.0, 1.0) and n:
            # a share at its limit: resampling tumors that all agree shows no spread, so the exact
            # interval on the tumor count is used, widened by the bootstrap where replicates did vary
            cl, ch = clopper_pearson(int(round(e * n)), n)
            lo, hi, how = min(lo, cl), max(hi, ch), "exact"
        rows.append({"cohort": key[0], "threshold": key[1], "method": key[2], "statistic": key[3],
                     "estimate": e, "low": lo, "high": hi, "interval": how, "n_tumors": n_tumors(key)})
    return rows


def differences(reps: pd.DataFrame, est: dict, pairs) -> list[dict]:
    """Paired differences a - b over the same replicates (same resampled tumors)."""
    rows = []
    for label, a, b in pairs:
        d = (reps[a] - reps[b]).dropna().to_numpy()
        lo, hi = np.percentile(d, [2.5, 97.5])
        rows.append({"comparison": label, "estimate": est[a] - est[b], "low": lo, "high": hi,
                     "share_of_replicates_above_0": float((d > 0).mean())})
    return rows


OPEN_METHODS = [CONF, DIST, COMB, "ssa1d", "openmax", "maha_mlp", "msp_mlp"]
NAMES = {CONF: "Confidence", DIST: "Mahalanobis", COMB: "Single combined", TWO: "Two thresholds",
         "ssa1d": "1D-SSA", "openmax": "OpenMax", "maha_mlp": "Mahalanobis (network)", "msp_mlp": "Network confidence"}


def run(results: str | Path, n_boot: int = 1000, draws: int = 50, false_alarm: float = 0.05, seed: int = 0,
        log=print) -> tuple[pd.DataFrame, pd.DataFrame]:
    results = Path(results)
    out_dir = results / "intervals"
    out_dir.mkdir(exist_ok=True)

    log("open-world cohorts ...")
    ow = OpenWorld(pd.read_csv(results / "opentest_baselines" / "scores.csv.gz", keep_default_na=False,
                               na_values=[""]), OPEN_METHODS)
    n_cal = {"bcor": 20, "stjude": 100, "pinned": 100}
    est_o, reps_o = bootstrap(lambda r, l: ow.stats(r, 200 if r is None else draws, false_alarm, n_cal, l), n_boot, seed)

    # The Brazilian cohort was scored in its own run (added after GEO corrected its sample titles).
    extra = results / "opentest_boldrini" / "scores.csv.gz"
    ow_b, est_b, reps_b = None, {}, None
    if extra.exists():
        log("open-world cohort added later (boldrini) ...")
        ow_b = OpenWorld(pd.read_csv(extra, keep_default_na=False, na_values=[""]), OPEN_METHODS)
        est_b, reps_b = bootstrap(lambda r, l: ow_b.stats(r, 200 if r is None else draws, false_alarm,
                                                          {"boldrini": 100}, l), n_boot, seed)

    log("external validation ...")
    va = Validation(pd.read_csv(results / "validation_baselines" / "scores.csv.gz"), OPEN_METHODS)
    est_v, reps_v = bootstrap(lambda r, l: va.stats(r, 200 if r is None else draws, false_alarm, [50, 100], l),
                              n_boot, seed)

    log("hidden-type benchmark ...")
    full = results / "infant_known_scores"  # run that also saved the known tumors' scores
    hidden_full = (full / "known_scores.csv.gz").exists()
    if hidden_full:
        per = pd.read_csv(full / "per_repeat.csv")
        hm = [m for m in OPEN_METHODS if m in set(per["method"])]
        hid = Hidden(pd.read_csv(full / "predictions.csv"), pd.read_csv(full / "known_scores.csv.gz"), hm,
                     dict(zip(per["holdout"], per["kind"])))
        est_h, reps_h = bootstrap(lambda r, l: hid.stats(r, false_alarm), n_boot, seed)
        n_hidden = hid.n
    else:
        hm = [CONF, DIST, COMB]
        flags = hidden_flags(pd.read_csv(results / "infant_rf_cal_combined" / "predictions.csv"),
                             pd.read_csv(results / "infant_rf_cal_combined" / "per_repeat.csv"), hm)
        est_h, reps_h = bootstrap(lambda r, l: hidden_stats(flags, hm, r), n_boot, seed)
        n_hidden = flags.groupby("holdout")["sample_id"].nunique()
    def n_tumors(key):
        if key[0].startswith("GSE90496"):
            return int(n_hidden[key[0].split(": ", 1)[1]])
        if key[0].startswith("GSE109379"):
            return va.n_unknown_tumors if key[3] == "caught" else 0
        if key[1].startswith("local") and key[3] == "false_alarm":
            return 0
        return (ow_b if key[0] == "boldrini" else ow).n_tumors(key[0], key[3])

    table = pd.DataFrame(interval_rows(est_o, reps_o, n_tumors)
                         + (interval_rows(est_b, reps_b, n_tumors) if ow_b is not None else [])
                         + interval_rows(est_v, reps_v, n_tumors)
                         + interval_rows(est_h, reps_h, n_tumors))
    ext = lambda c, t, m, s: (c, t, m, s)
    diffs = pd.DataFrame(
        differences(reps_o, est_o, [
            ("EP300::BCOR caught, local N=20: Mahalanobis - confidence",
             ext("bcor", "local N=20", DIST, "caught"), ext("bcor", "local N=20", CONF, "caught")),
            ("EP300::BCOR caught, local N=20: Mahalanobis - 1D-SSA",
             ext("bcor", "local N=20", DIST, "caught"), ext("bcor", "local N=20", "ssa1d", "caught")),
            ("EP300::BCOR AUROC: Mahalanobis - confidence",
             ext("bcor", "reference", DIST, "auroc"), ext("bcor", "reference", CONF, "auroc")),
            ("EP300::BCOR AUROC: Mahalanobis (PCA) - Mahalanobis (network)",
             ext("bcor", "reference", DIST, "auroc"), ext("bcor", "reference", "maha_mlp", "auroc")),
            ("St. Jude non-CNS caught, local N=100: two thresholds - single combined",
             ext("stjude", "local N=100", TWO, "caught"), ext("stjude", "local N=100", COMB, "caught")),
            ("St. Jude non-CNS caught, local N=100: confidence - Mahalanobis",
             ext("stjude", "local N=100", CONF, "caught"), ext("stjude", "local N=100", DIST, "caught")),
        ]) + differences(reps_v, est_v, [
            ("GSE109379 hidden caught, reference threshold: Mahalanobis - confidence",
             ("GSE109379 hidden classes", "reference", DIST, "caught"),
             ("GSE109379 hidden classes", "reference", CONF, "caught")),
            ("GSE109379 hidden caught, local N=100: two thresholds - single combined",
             ("GSE109379 hidden classes", "local N=100", TWO, "caught"),
             ("GSE109379 hidden classes", "local N=100", COMB, "caught")),
        ]))
    if hidden_full:
        h = lambda name, m, s: (f"GSE90496 hidden: {name}", "reference", m, s)
        diffs = pd.concat([diffs, pd.DataFrame(differences(reps_h, est_h, [
            (f"GSE90496 {Hidden.MEAN}, caught: Mahalanobis - confidence",
             h(Hidden.MEAN, DIST, "caught"), h(Hidden.MEAN, CONF, "caught")),
            (f"GSE90496 {Hidden.MEAN}, caught: single combined - confidence",
             h(Hidden.MEAN, COMB, "caught"), h(Hidden.MEAN, CONF, "caught")),
            (f"GSE90496 {Hidden.MEAN}, AUROC: Mahalanobis - confidence",
             h(Hidden.MEAN, DIST, "auroc"), h(Hidden.MEAN, CONF, "auroc")),
            (f"GSE90496 {Hidden.MEAN}, AUROC: Mahalanobis - OpenMax",
             h(Hidden.MEAN, DIST, "auroc"), h(Hidden.MEAN, "openmax", "auroc")),
            ("GSE90496 hidden ATRT, TYR, caught: Mahalanobis - confidence",
             h("ATRT, TYR", DIST, "caught"), h("ATRT, TYR", CONF, "caught")),
        ]))], ignore_index=True)
    if ow_b is not None:
        b = lambda t, m, s: ("boldrini", t, m, s)
        diffs = pd.concat([diffs, pd.DataFrame(differences(reps_b, est_b, [
            ("Boldrini new types caught, local N=100: two thresholds - single combined",
             b("local N=100", TWO, "caught"), b("local N=100", COMB, "caught")),
            ("Boldrini new types caught, local N=100: two thresholds - confidence",
             b("local N=100", TWO, "caught"), b("local N=100", CONF, "caught")),
            ("Boldrini false alarms, reference threshold: confidence - Mahalanobis",
             b("reference", CONF, "false_alarm"), b("reference", DIST, "false_alarm")),
        ]))], ignore_index=True)
    table.to_csv(out_dir / "intervals.csv", index=False)
    diffs.to_csv(out_dir / "differences.csv", index=False)
    md = to_markdown(table, diffs, n_boot, draws, false_alarm, hidden_full)
    (out_dir / "summary.md").write_text(md, encoding="utf-8")
    return table, diffs


def _fmt(r) -> str:
    if r.interval == "none":
        return f"{r.estimate:.1%} (no interval)"
    if r.statistic == "auroc":
        return f"{r.estimate:.3f} ({r.low:.3f}-{r.high:.3f})"
    star = "*" if r.interval == "exact" else ""
    return f"{r.estimate:.1%} ({r.low:.1%}-{r.high:.1%}){star}"


def to_markdown(table: pd.DataFrame, diffs: pd.DataFrame, n_boot: int, draws: int, false_alarm: float,
                hidden_full: bool = False) -> str:
    hidden_note = ("GSE90496 hidden-type intervals resample the hidden tumors and each repeat's held-out known "
                   "tumors, so they include the threshold's uncertainty." if hidden_full else
                   "GSE90496 hidden-type intervals resample hidden tumors only (thresholds not saved), so they are "
                   "too narrow.")
    L = ["# 95% confidence intervals", "",
         f"Tumor-level bootstrap, {n_boot} replicates (local thresholds: {draws} calibration draws per replicate; "
         f"estimates use 200). Target false-alarm rate {false_alarm:.0%}. Estimate (2.5th-97.5th percentile). "
         "* = exact Clopper-Pearson interval, used when the estimate is 0% or 100% (widened by the bootstrap where "
         "replicates varied). "
         "False alarms under local thresholds get no interval (set to target by construction; see the code). "
         + hidden_note,
         "", "| Cohort | Threshold | Method | Statistic | Estimate (95% CI) | Tumors |", "|---|---|---|---|---|---|"]
    for _, r in table.iterrows():
        L.append(f"| {r.cohort} | {r.threshold} | {NAMES.get(r.method, r.method)} | {r.statistic} | {_fmt(r)} | "
                 f"{r.n_tumors or ''} |")
    L += ["", "## Paired differences (same resampled tumors)", "",
          "| Comparison | Difference (95% CI) | Replicates above 0 |", "|---|---|---|"]
    for _, d in diffs.iterrows():
        auc = "AUROC" in d.comparison
        f = (lambda v: f"{v:+.3f}") if auc else (lambda v: f"{v * 100:+.1f} pts")
        L.append(f"| {d.comparison} | {f(d.estimate)} ({f(d.low)} to {f(d.high)}) | {d.share_of_replicates_above_0:.1%} |")
    return "\n".join(L) + "\n"
