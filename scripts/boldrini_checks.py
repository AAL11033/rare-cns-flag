"""Checks on the Brazilian cohort (GSE296487) that the paper and RESULTS.md quote.

    python scripts/boldrini_checks.py                      # from the saved scores
    python scripts/boldrini_checks.py --labels data/open   # also the label check (needs the GEO files)

The cohort's labels are the classes assigned by the Heidelberg classifier v12.8, as written in the
GEO sample titles. EXPECT maps each v12 class to the 2018 class it should fall into; it is my
reading of the two class lists, not a published table.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from rareflag.orflag import matched_thresholds

RUN = Path("results/opentest_boldrini")
CONTROL = {"CTRL_CBM", "CTRL_CORPCAL", "CTRL_HEMI", "CTRL_REACTIVE", "INFLAM_ENV"}  # classifier calls, not tissue type
UNSURE = {"PB_GRP1A", "PB_GRP2", "PA_INF_FGFR", "EPN_SPINE_SE_A", "MET_MEL"}  # 2018 counterpart uncertain
EXPECT = {
    "AG_MYB": "LGG, MYB", "LGG_MYB_B": "LGG, MYB", "LGG_MYB_D": "LGG, MYB", "ATRT_MYC": "ATRT, MYC",
    "ATRT_SHH": "ATRT, SHH", "ATRT_TYR": "ATRT, TYR", "CNS_NB_FOXR2": "CNS NB, FOXR2", "CPC_PED": "PLEX, PED B",
    "CPP_PED": "PLEX, PED A", "CPH_ADM": "CPH, ADM", "CPH_PAP": "CPH, PAP", "DIG_DIA": "LGG, DIG/DIA",
    "DMG_K27": "DMG, K27", "DNET": "LGG, DNT", "EPN_PFB_4": "EPN, PF B", "EPN_ST_ZFTA_RELA_A": "EPN, RELA",
    "EPN_YAP": "EPN, YAP", "GBM_MES_TYP": "GBM, MES", "GG": "LGG, GG", "MB_WNT": "MB, WNT",
    "MB_SHH_1": "MB, SHH INF", "MB_SHH_2": "MB, SHH INF", "MB_SHH_3": "MB, SHH CHL AD", "MB_SHH_4": "MB, SHH CHL AD",
    "MNG_BEN_1": "MNG", "MNG_BEN_3": "MNG", "PA_CORT": "LGG, PA/GG ST", "PA_INF": "LGG, PA PF",
    "PA_MID": "LGG, PA MID", "PXA": "PXA", "RGNT": "LGG, RGNT", "SCHW": "SCHW", "SEGA": "LGG, SEGA",
    "pedHGG_MYCN": "GBM, MYCN",
}
EXPECT.update({"EPN_PFA_" + k: "EPN, PF A" for k in ("1A", "1B", "1C", "1D", "1F", "2A", "2B")})
EITHER = {"MB_G34_" + k: ("MB, G3", "MB, G4") for k in ("I", "II", "III", "IV", "V", "VI", "VII", "VIII")}
SCORES = {"msp": "confidence", "mahalanobis": "distance", "combo_msp_maha": "combined"}


def agrees(group: str, pred: str) -> bool:
    return pred == EXPECT[group] if group in EXPECT else pred in EITHER[group]


def usual_agreement(t: pd.DataFrame) -> pd.Series:
    """Per tumor: does the classifier's top class agree with the v12.8 class in at least 2 of the 3 repeats?
    `t` needs the columns method, sample_id and agree."""
    return t[t.method == "msp"].groupby("sample_id").agree.sum() >= 2


def flags(sc: pd.DataFrame, false_alarm: float) -> pd.DataFrame:
    """One row per cohort sample, repeat and score, with its flag at the reference threshold."""
    out = []
    for (_, m), g in sc[sc.method.isin(SCORES)].groupby(["repeat", "method"], sort=False):
        thr = np.quantile(g.loc[g.cohort == "reference", "score"], 1 - false_alarm)
        e = g[g.cohort != "reference"].copy()
        e["flag"] = e.score > thr
        out.append(e)
    out = pd.concat(out)
    out["pred"] = out.predicted_class.str.replace(r"\s+", " ", regex=True)
    return out


def from_scores(false_alarm: float = 0.05, n_cal: int = 100, draws: int = 400, seed: int = 0) -> None:
    sc = pd.read_csv(RUN / "scores.csv.gz")
    f = flags(sc, false_alarm)
    known, new = f[f.status == "known"], f[f.status == "novel"]
    conf = known[known.method == "msp"]
    n = lambda d: d.sample_id.nunique()
    print(f"known-class samples {n(conf)}: {n(conf[~conf.group.isin(CONTROL)])} with a tumor class, "
          f"{n(conf[conf.group.isin(CONTROL)])} with a control-tissue class")

    print("\nFalse alarms at the reference threshold (share of sample-repeats flagged):")
    sets = {"as run": known, "without control classes": known[~known.group.isin(CONTROL)],
            "also without uncertain subclasses": known[~known.group.isin(CONTROL | UNSURE)]}
    for name, d in sets.items():
        print(f"  {name:34s} n={n(d):3d}  " + "  ".join(f"{SCORES[m]} {d[d.method == m].flag.mean():.1%}" for m in SCORES))

    print("\nSamples with a control-tissue class (all are tumor specimens):")
    c = known[known.group.isin(CONTROL)]
    for m in ("msp", "mahalanobis"):
        d = c[c.method == m]
        print(f"  {SCORES[m]}: flagged in {int(d.flag.sum())} of {len(d)} sample-repeats ({d.flag.mean():.0%})")
    h = c[(c.method == "msp") & (c.group == "CTRL_HEMI")]
    print(f"  CTRL_HEMI: {n(h)} samples, flagged by confidence in {int(h.flag.sum())} of {len(h)} repeats, "
          f"called 'LGG, GG' in {int((h.pred == 'LGG, GG').sum())}")

    print("\nDoes the classifier's top class agree with the v12.8 class? (tumor classes with a clear counterpart)")
    t = known[~known.group.isin(CONTROL | UNSURE)].copy()
    t["agree"] = [agrees(g, p) for g, p in zip(t.group, t.pred)]
    ok = usual_agreement(t)
    print(f"  call agrees in at least 2 of 3 repeats for {int(ok.sum())} of {len(ok)} tumors ({ok.mean():.0%})")
    for m in ("msp", "mahalanobis"):
        d = t[t.method == m]
        a, b = d[d.agree], d[~d.agree]
        print(f"  {SCORES[m]}: flagged {a.flag.mean():.1%} of {len(a)} sample-repeats where it agrees, "
              f"{b.flag.mean():.1%} of {len(b)} where it does not")

    print("\nNew-type tumors, repeats flagged at the reference threshold (of 3), and the usual call:")
    per = new.groupby(["group", "sample_id", "method"]).flag.sum().unstack("method")[list(SCORES)]
    call = new[new.method == "msp"].groupby("sample_id").pred.agg(lambda s: "; ".join(sorted(set(s))))
    per = per.rename(columns=SCORES).join(call.rename("call"), on="sample_id")
    print(per.to_string())

    print(f"\nNew-type tumors, share of {draws} local calibrations (N = {n_cal}) x 3 repeats in which each is flagged:")
    rng = np.random.default_rng(seed)
    wide = f.pivot_table(index=["repeat", "sample_id", "status", "group"], columns="method", values="score").reset_index()
    rows = {}
    for _, g in wide.groupby("repeat", sort=False):
        k = g.loc[g.status == "known", ["msp", "mahalanobis", "combo_msp_maha"]].to_numpy()
        u = g[g.status == "novel"]
        x = u[["msp", "mahalanobis", "combo_msp_maha"]].to_numpy()
        hit = np.zeros((len(u), 4))
        for _ in range(draws):
            cal = k[rng.choice(len(k), n_cal, replace=False)]
            one = np.quantile(cal, 1 - false_alarm, axis=0)
            two = matched_thresholds(cal[:, :2], false_alarm)
            hit += np.c_[x > one, (x[:, :2] > two).any(axis=1)]
        for (sid, grp), v in zip(zip(u.sample_id, u.group), hit / draws):
            rows.setdefault((grp, sid), []).append(v)
    loc = pd.DataFrame({k: np.mean(v, axis=0) for k, v in rows.items()},
                       index=["confidence", "distance", "combined", "two thresholds"]).T
    print((loc * 100).round(0).astype(int).to_string())
    print("  mean over the 12 tumors:", (loc.mean() * 100).round(0).astype(int).to_dict())

    print("\nFalse alarms at the reference threshold, every external cohort (5% target):")
    for folder in ("opentest_rf_cal", "opentest_boldrini"):
        s = pd.read_csv(Path("results") / folder / "summary.csv")
        s = s[s.method.isin(["msp", "mahalanobis"]) & (s.n_known > 0)]
        for cohort, g in s.groupby("cohort", sort=False):
            g = g.set_index("method")
            print(f"  {cohort:9s} known {int(g.n_known.iloc[0]):3d}: confidence {g.loc['msp', 'false_alarm']:.1%}, "
                  f"distance {g.loc['mahalanobis', 'false_alarm']:.1%}")


def label_check(folder: Path, n_probes: int = 20000, keep: int = 5000, seeds=range(8), first_matrix: Path | None = None) -> None:
    """Does a sample's nearest neighbour in the cohort share its tumor family (the first part of its
    class code)? Uses the `keep` most variable of `n_probes` random probes of the GEO beta matrix,
    once per seed, because the result moves by a few points with the probes drawn."""
    import gzip

    from rareflag import opentest as ot

    lab = ot.labels_boldrini(folder / "GSE296487_series_matrix.txt.gz")
    betas = folder / "GSE296487_B_val_matrix.csv.gz"
    cols = ot._match_columns(betas, lab)
    with gzip.open(betas, "rt") as fh:
        next(fh)
        ids = [line.split(",", 1)[0].strip('"') for line in fh]
    draws = {s: np.sort(np.random.default_rng(s).choice(len(ids), n_probes, replace=False)) for s in seeds}
    union = np.unique(np.concatenate(list(draws.values())))
    Xall, _ = ot.read_betas(betas, cols, [ids[i] for i in union])
    Xall = np.where(np.isnan(Xall), np.nanmean(Xall, axis=0, keepdims=True), Xall)
    sets = {"GEO titles as corrected on 18 Dec 2026": list(lab.published_label)}
    if first_matrix is not None:  # GEO's series matrix from before the correction, if you kept a copy
        r = ot._series_rows(first_matrix)  # the loader refuses this file, so read its titles directly
        assert list(r["!Sample_geo_accession"][0]) == list(lab.sample_id)
        sets["GEO titles as first published"] = ["_".join(x.split("_")[2:]) for x in r["!Sample_title"][0]]
    out = {k: [] for k in sets}
    print("\nLabel check (nearest neighbour by correlation), one line per random draw of probes:")
    for s, idx in draws.items():
        X = Xall[:, np.searchsorted(union, idx)]
        X = X[:, np.argsort(X.var(0))[-keep:]]
        Z = X - X.mean(1, keepdims=True)
        Z /= np.linalg.norm(Z, axis=1, keepdims=True)
        C = Z @ Z.T
        np.fill_diagonal(C, -1)
        nn = C.argmax(1)
        rng = np.random.default_rng(1000 + s)
        for name, titles in sets.items():
            cls = np.asarray(titles)
            fam = np.asarray([x.split("_")[0] for x in cls])
            sh = np.mean([(fam[q] == fam[q][nn]).mean() for q in (rng.permutation(len(fam)) for _ in range(200))])
            out[name].append((np.mean(fam == fam[nn]), sh, np.mean(cls == cls[nn])))
            print(f"  seed {s}, {name}: same family {out[name][-1][0]:.1%} (shuffled {sh:.1%}), same class {out[name][-1][2]:.1%}")
    for name, v in out.items():
        v = np.array(v)
        print(f"  {name}: same family {v[:, 0].min():.1%} to {v[:, 0].max():.1%} (mean {v[:, 0].mean():.1%}); "
              f"shuffled {v[:, 1].min():.1%} to {v[:, 1].max():.1%}; same class {v[:, 2].min():.1%} to {v[:, 2].max():.1%}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--labels", type=Path, help="folder with the GEO series matrix and beta matrix; runs the label check")
    ap.add_argument("--first-matrix", type=Path, help="GEO's series matrix from before 18 Dec 2026, to repeat the check on it")
    a = ap.parse_args()
    from_scores()
    if a.labels:
        label_check(a.labels, first_matrix=a.first_matrix)
