"""Faults that used to pass silently: a cut-off download, labels that differ only in spacing, and a
cohort cache made with another probe pool."""
import argparse
import http.server
import runpy
import threading
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from rareflag import cli, download, opentest, preprocess
from rareflag.metadata import clean_label

BODY = bytes(range(256)) * 8


@pytest.fixture()
def server():
    """Serves BODY. The first full request is cut off halfway; ranged requests are honoured."""
    state = {"cut": True}

    class H(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            start = int(self.headers.get("Range", "bytes=0-").split("=")[1].split("-")[0])
            if start >= len(BODY):
                self.send_response(416)
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            self.send_response(206 if start else 200)
            self.send_header("Content-Length", str(len(BODY) - start))
            self.end_headers()
            cut, state["cut"] = state["cut"], False
            self.wfile.write(BODY[start : len(BODY) // 2] if cut else BODY[start:])
            self.close_connection = True

        def log_message(self, *a):
            pass

    s = http.server.HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=s.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{s.server_port}/f", state
    s.shutdown()
    s.server_close()


def test_cut_off_download_is_refused_then_resumed(server, tmp_path):
    url, _ = server
    dest = tmp_path / "f.bin"
    with pytest.raises(OSError, match="run the command again"):
        download.fetch(url, dest)
    assert not dest.exists() and (tmp_path / "f.bin.part").stat().st_size == len(BODY) // 2
    download.fetch(url, dest)
    assert dest.read_bytes() == BODY


def test_part_file_with_nothing_left_to_fetch(server, tmp_path):
    url, state = server
    state["cut"] = False
    (tmp_path / "f.bin.part").write_bytes(b"x" * len(BODY))
    assert download.fetch(url, tmp_path / "f.bin").read_bytes() == BODY


def test_labels_match_across_series_despite_spacing(tmp_path):
    assert clean_label(pd.Series(["PIN T,  PB B", " MB, WNT "])).tolist() == ["PIN T, PB B", "MB, WNT"]
    np.savez(tmp_path / "p.npz", X=np.zeros((1, 2), np.float32), sample_ids=np.array(["SAMPLE 1"]), probes=np.array(["cg1", "cg2"]))
    pd.DataFrame({"sample_id": ["SAMPLE 1"], "label": ["PIN T,  PB B"], "family": ["PIN T"]}).to_csv(tmp_path / "s.csv", index=False)
    assert preprocess.load_dataset(tmp_path / "p.npz", tmp_path / "s.csv")[1]["label"].tolist() == ["PIN T, PB B"]


def test_cohort_cache_from_another_pool_is_rebuilt(tmp_path, monkeypatch):
    proc = tmp_path / "processed"
    proc.mkdir()
    pd.DataFrame({"sample_id": ["SAMPLE 1", "SAMPLE 2"], "label": ["A", "B"], "family": ["A", "B"]}).to_csv(proc / "samples.csv", index=False)
    truth = {"cg1": 0.1, "cg2": 0.5, "cg3": 0.9}
    calls = []

    def load(folder, probes, names):
        calls.append(list(probes))
        return {"bcor": (np.array([[truth[p] for p in probes]], np.float32), pd.DataFrame({"sample_id": ["G"], "status": ["known"], "group": ["A"]}))}

    monkeypatch.setattr(opentest, "load_cohorts", load)

    def run(order):
        X = np.array([[truth[p] for p in order], [1 - truth[p] ** 2 for p in order]], np.float32)
        np.savez(proc / "pool.npz", X=X, sample_ids=np.array(["SAMPLE 1", "SAMPLE 2"]), probes=np.array(order))
        _, _, pr, co = cli._open_data(argparse.Namespace(data_dir=str(tmp_path), pool=None, cohort=["bcor"]))
        assert np.allclose(co["bcor"][0][0], [truth[p] for p in pr])

    run(["cg1", "cg2", "cg3"])
    run(["cg1", "cg2", "cg3"])
    assert len(calls) == 1  # second call used the cache
    run(["cg3", "cg1", "cg2"])  # same probes, another order: the old cache would be silently misaligned
    assert len(calls) == 2


def test_null_control_script_runs(monkeypatch, capsys):
    from rareflag.synthetic import make_synthetic

    X, meta = make_synthetic(n_features=200, seed=0)
    big = meta["label"].value_counts().index[0]
    meta["label"] = meta["label"].replace(big, "MB, G4")
    for c in ["GBM, RTK II", "MNG", "LGG, PA PF", "EPN, PF A", "MB, SHH INF"]:
        extra = meta[meta["label"] == "MB, G4"].assign(label=c)
        X, meta = np.vstack([X, X[extra.index]]), pd.concat([meta, extra], ignore_index=True)
    monkeypatch.setattr(preprocess, "load_dataset", lambda *a: (X, meta, None))
    runpy.run_path(str(Path(__file__).parents[1] / "scripts" / "null_control.py"))
    assert "MB, G4" in capsys.readouterr().out


def test_open_test_has_default_cohorts(monkeypatch):
    seen = {}
    monkeypatch.setattr(preprocess, "load_dataset", lambda *a: (np.zeros((1, 1)), None, np.array(["cg1"])))

    def load(folder, probes, names):
        seen["names"] = names
        raise SystemExit

    monkeypatch.setattr(opentest, "load_cohorts", load)
    with pytest.raises(SystemExit):
        cli.main(["open-test"])
    assert seen["names"] == ["pinned", "bcor", "stjude"]


def test_clean_label_leaves_non_text_columns_alone():
    assert clean_label(pd.Series([1, 2])).tolist() == [1, 2]
    assert clean_label(pd.Series([np.nan, np.nan])).isna().all()
    assert clean_label(pd.Series(["PIN T,  PB B", None])).iloc[0] == "PIN T, PB B"


def test_matched_equals_split_when_the_union_already_uses_the_budget():
    from rareflag.orflag import matched_thresholds, split_thresholds

    apart = np.zeros((20, 2))
    apart[:3, 0] = [1, 2, 3]
    apart[3:6, 1] = [1, 2, 3]  # at 2.5% each the parts flag two different tumors, 10% of 20
    same = np.repeat(np.arange(400.0)[:, None], 2, axis=1)  # both flag the same tumors: room to raise
    assert np.array_equal(matched_thresholds(apart, 0.05), split_thresholds(apart, 0.05))
    assert (matched_thresholds(same, 0.05) < split_thresholds(same, 0.05)).all()
