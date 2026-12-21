"""Download the open GSE90496 files from NCBI GEO (no account needed).

Files (sizes as listed on the GEO FTP site):
  GSE90496_series_matrix.txt.gz            ~100 KB   sample labels
  GSE90496_methylationclassdescription.xlsx ~17 KB   readable class names
  GSE90496_beta.txt.gz                      ~9.2 GB  beta values, 485k probes x 2801 samples
  GPL13534 probe annotation (450K array)    ~streamed, reduced to a small CSV of probes to drop

Downloads resume if interrupted (a .part file is kept until complete).
"""

from __future__ import annotations

import csv
import gzip
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE90nnn/GSE90496"
FILES = {
    "series_matrix": f"{GEO}/matrix/GSE90496_series_matrix.txt.gz",
    "class_descriptions": f"{GEO}/suppl/GSE90496_methylationclassdescription.xlsx",
    "beta": f"{GEO}/suppl/GSE90496_beta.txt.gz",
}
ANNOTATION_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13534&targ=self&form=text&view=data"
)
USER_AGENT = "rareflag/0.5 (research benchmark)"


def _fmt_bytes(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} PB"


def fetch(url: str, dest: Path, chunk: int = 1 << 20) -> Path:
    """Download url to dest, resuming from dest.part if present. A download that ends early raises
    and keeps the .part file, so running the command again picks up where it stopped."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        print(f"  already have {dest.name}")
        return dest
    part = dest.with_name(dest.name + ".part")
    have = part.stat().st_size if part.exists() else 0
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    if have:
        req.add_header("Range", f"bytes={have}-")
    try:
        resp = urllib.request.urlopen(req, timeout=60)
    except urllib.error.HTTPError as e:
        if not (have and e.code == 416):
            raise
        # nothing left after `have` bytes: the .part is complete or stale, so fetch it afresh to be sure
        part.unlink()
        return fetch(url, dest, chunk)
    with resp:
        if have and resp.status != 206:  # server ignored Range: start over
            have = 0
        total = resp.headers.get("Content-Length")
        total = int(total) + have if total else None
        mode = "ab" if have else "wb"
        done, t0, last = have, time.time(), 0.0
        with open(part, mode) as out:
            while True:
                buf = resp.read(chunk)
                if not buf:
                    break
                out.write(buf)
                done += len(buf)
                now = time.time()
                if now - last > 2:
                    rate = (done - have) / max(now - t0, 1e-6)
                    pct = f"{100 * done / total:5.1f}% " if total else ""
                    sys.stdout.write(f"\r  {dest.name}: {pct}{_fmt_bytes(done)} at {_fmt_bytes(rate)}/s   ")
                    sys.stdout.flush()
                    last = now
    sys.stdout.write("\n")
    if total is not None and done != total:  # read() returns b"" when the connection drops, without an error
        raise OSError(f"{dest.name}: connection closed after {done:,} of {total:,} bytes; run the command again to resume")
    part.replace(dest)
    return dest


def fetch_probe_exclusions(dest: Path) -> Path:
    """Stream the GPL13534 annotation table and keep only what we need.

    Writes a gzipped CSV with columns: probe, chr, snp_within_10bp.
    Probes on X/Y and probes with a SNP within 10 bp of the CpG are dropped
    downstream, as in Capper et al. 2018. (Cross-reactive probe lists are not
    on GEO; add your own via --exclude-file if you want them.)
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        print(f"  already have {dest.name}")
        return dest
    req = urllib.request.Request(ANNOTATION_URL, headers={"User-Agent": USER_AGENT})
    tmp = dest.with_name(dest.name + ".part")
    n = 0
    with urllib.request.urlopen(req, timeout=120) as resp, gzip.open(tmp, "wt", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["probe", "chr", "snp_within_10bp"])
        header = None
        for raw in resp:
            line = raw.decode("utf-8", errors="replace").rstrip("\r\n")
            if header is None:
                if line.startswith("ID\t"):
                    header = line.split("\t")
                    i_id, i_chr = header.index("ID"), header.index("CHR")
                    i_snp = header.index("Probe_SNPs_10") if "Probe_SNPs_10" in header else None
                continue
            if line.startswith("!") or not line:
                if line.startswith("!platform_table_end"):
                    break
                continue
            f = line.split("\t")
            if len(f) <= i_chr:
                continue
            snp = bool(i_snp is not None and len(f) > i_snp and f[i_snp].strip())
            writer.writerow([f[i_id], f[i_chr], int(snp)])
            n += 1
            if n % 50000 == 0:
                sys.stdout.write(f"\r  probe annotation: {n:,} probes   ")
                sys.stdout.flush()
    sys.stdout.write("\n")
    if header is None or n == 0:
        tmp.unlink(missing_ok=True)
        raise RuntimeError("Probe annotation download returned no table; try again later.")
    tmp.replace(dest)
    print(f"  wrote {dest.name} ({n:,} probes)")
    return dest


VALIDATION = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109379"
VALIDATION_FILES = {
    "val_series_matrix": f"{VALIDATION}/matrix/GSE109379_series_matrix.txt.gz",   # ~46 KB
    "val_beta": f"{VALIDATION}/suppl/GSE109379_processed_data.txt.gz",          # ~373 MB
}


def download_validation(data_dir: Path) -> dict[str, Path]:
    """GSE109379: 1,104 more tumors from Capper et al. 2018 (mostly FFPE), same file layout."""
    raw = data_dir / "raw"
    return {k: fetch(url, raw / url.rsplit("/", 1)[1]) for k, url in VALIDATION_FILES.items()}


def download_all(data_dir: Path, skip_beta: bool = False) -> dict[str, Path]:
    raw = data_dir / "raw"
    paths: dict[str, Path] = {}
    for key, url in FILES.items():
        if key == "beta" and skip_beta:
            print("  skipping the 9.2 GB beta matrix (--skip-beta)")
            continue
        if key == "beta":
            print("  downloading the beta matrix: about 9.2 GB, this can take a while (resumable)")
        paths[key] = fetch(url, raw / url.rsplit("/", 1)[1])
    paths["probe_annotation"] = fetch_probe_exclusions(raw / "GPL13534_probes.csv.gz")
    return paths


_S = "https://ftp.ncbi.nlm.nih.gov/geo/series"
OPEN_FILES = {  # public cohorts for the open-world test (rareflag.opentest); sizes as on GEO
    "pinned": [f"{_S}/GSE338nnn/GSE338335/matrix/GSE338335-{g}_series_matrix.txt.gz" for g in ("GPL13534", "GPL21145", "GPL33022")]
              + [f"{_S}/GSE338nnn/GSE338335/suppl/GSE338335_GEO_{p}_Noob_BetaValues.txt.gz" for p in ("450K", "EPIC", "EPICv2")],  # ~190 MB
    "bcor": [f"{_S}/GSE211nnn/GSE211156/matrix/GSE211156_series_matrix.txt.gz",
             f"{_S}/GSE211nnn/GSE211156/suppl/GSE211156_betas.tsv.gz"],                                # ~430 MB
    "stjude": [f"{_S}/GSE276nnn/GSE276299/matrix/GSE276299_series_matrix.txt.gz",
               f"{_S}/GSE276nnn/GSE276299/suppl/GSE276299_beta_950SJ_validation_set.txt.gz"],           # ~2.9 GB
    "boldrini": [f"{_S}/GSE296nnn/GSE296487/matrix/GSE296487_series_matrix.txt.gz",
                 f"{_S}/GSE296nnn/GSE296487/suppl/GSE296487_B_val_matrix.csv.gz"],                      # ~1.8 GB
}


def download_open(data_dir: Path, cohorts=("pinned", "bcor", "stjude")) -> list[Path]:
    """Public cohorts with tumor types the reference never saw (see rareflag.opentest)."""
    out = data_dir / "open"
    return [fetch(url, out / url.rsplit("/", 1)[1]) for c in cohorts for url in OPEN_FILES[c]]
