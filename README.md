# rare-cns-flag

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25323765.svg)](https://doi.org/10.5281/zenodo.25323765)

**Preprint:** Alshalan A. *Flagging unseen brain tumor types in DNA methylation classifiers: an open benchmark.* Research Square (2026). https://doi.org/10.21203/rs.3.rs-12156068/v1 (not peer reviewed)

**Question:** when a brain-tumor classifier meets a rare tumor type it was never trained on,
does it say "I don't recognise this", or does it confidently give the wrong answer?

This repo benchmarks that on the open Heidelberg CNS tumor DNA-methylation reference cohort
(GEO [GSE90496](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90496), Capper et al.,
*Nature* 2018: 2,801 samples in 91 methylation classes, of which 2,682 are tumors and 119 control tissues). Each rare infant/pediatric tumor type
is hidden from training in turn; we then measure how well different "unknown" scores
separate the hidden tumors from known ones.

It is the first step of a larger idea: an MRI tool that flags rare infant brain tumors
(ETMR, CNS neuroblastoma FOXR2-activated, BCOR-altered tumors, ATRT) as "needs molecular
testing" instead of calling them medulloblastoma. Methylation is the one open dataset where
those rare types are labelled, so it is where the flagging method gets developed and tested
before it moves to MRI embeddings.

> **Research code only.** This is not a diagnostic tool and has not been validated for clinical use. Do not use it to make decisions about patients.

## Data used (all open, no account needed)

| File | Size | What |
|---|---|---|
| `GSE90496_series_matrix.txt.gz` | ~100 KB | sample labels |
| `GSE90496_methylationclassdescription.xlsx` | ~17 KB | readable class names |
| `GSE90496_beta.txt.gz` | **~9.2 GB** | methylation beta values, 428,799 probes (already filtered by the authors) x 2,801 samples |
| GPL13534 probe annotation | streamed (~20 s), saved as a ~2 MB CSV | used to drop X/Y and SNP-adjacent probes |

Rare classes held out by the default `infant` preset (sample counts from GSE90496):

| Class | n | Tumor |
|---|---|---|
| `ETMR` | 43 | embryonal tumor with multilayered rosettes |
| `CNS NB, FOXR2` | 39 | CNS neuroblastoma, FOXR2-activated |
| `HGNET, BCOR` | 23 | high-grade neuroepithelial tumor with BCOR alteration |
| `ATRT, MYC` / `SHH` / `TYR` | 29 / 46 / 37 | atypical teratoid/rhabdoid tumor subclasses |
| `ATRT` (whole family) | 112 | all ATRT subclasses hidden at once |
| `HGNET, MN1` | 21 | astroblastoma, MN1-altered |
| `EFT, CIC` | 13 | CIC-rearranged sarcoma |
| `PLEX, PED A` / `PED B` | 15 / 46 | pediatric choroid plexus tumors |

## Setup (Windows PowerShell)

```powershell
py -3.13 -m venv C:\venvs\rareflag
C:\venvs\rareflag\Scripts\Activate.ps1
pip install -e ".[dev]"
```

Keep the virtual environment on a short path like the one above: some packages contain deep
folders that hit Windows' 260-character path limit. Python 3.10 or newer works.

## Run

```powershell
# 1. Check everything works on synthetic data (seconds, no download)
python -m rareflag smoke
pytest -q

# 2. Download from GEO (about 9.2 GB; resumable if interrupted)
python -m rareflag download

# 3. Parse labels and stream the beta matrix into a pool of the 40,000 most variable probes
#    (writes data/processed/pool.npz, about 450 MB; took 3.6 min on a laptop)
python -m rareflag prepare

# 4. See the classes
python -m rareflag classes

# 5. Run the benchmark on the infant preset
python -m rareflag benchmark
```

Useful variants:

```powershell
python -m rareflag benchmark --holdout "ETMR" --holdout "CNS NB, FOXR2" --repeats 5
python -m rareflag benchmark --holdout-family ATRT
python -m rareflag benchmark --model rf_cal      # random forest + calibration, closest to the Heidelberg classifier (~20 min)
python -m rareflag benchmark --model rf_cal --combine   # also report confidence-OR-distance flags
python -m rareflag benchmark --all-classes       # hide every one of the 91 classes in turn (slow)
python -m rareflag prepare --max-rows 50000      # quick trial on the first 50k probes
```

## What the benchmark does

For each held-out class (or family), repeated with different random splits:

1. All *other* classes are split 80/20 into train and test, stratified by class.
2. The 10,000 most variable probes are re-selected from the pool **using training samples only**.
3. A class-balanced multinomial logistic regression (or random forest) is trained on the known classes.
4. Four unknown-class scores are computed for the known test tumors and for every hidden tumor:

| Score | Idea |
|---|---|
| `msp` | 1 - the classifier's top probability |
| `energy` | negative log-sum-exp of the logits |
| `mahalanobis` | distance to the nearest class centre in a 64-dim PCA space (shared, shrunk covariance) |
| `knn` | cosine distance to the 10th nearest training tumor in that PCA space |

Outputs go to `results/run_<time>/`:

| File | Contents |
|---|---|
| `summary.md` | the readable table |
| `summary.csv` | mean and sd over repeats per held-out unit and score |
| `per_repeat.csv` | every repeat |
| `predictions.csv` | what each hidden tumor was called, with confidence and all scores |
| `config.json` | the settings used |

Metrics:

- **AUROC:** 0.5 is chance, 1.0 is perfect separation of hidden vs known tumors.
- **Caught @5% FA:** the share of hidden tumors flagged when 5% of known tumors are also flagged.
- **FA @95% detect:** the false alarms needed to catch 95% of the hidden tumors.
- **Usually called:** which known class the model mistakes the hidden type for, and how confidently. This is the clinically interesting failure.

## Caveats

- **Small external test.** External validation on GSE109379 covers only 31 rare-class tumors and about 10% of the array's probes (see RESULTS.md).
- **Probe pool.** The pool of 40,000 probes is chosen by variance over all samples, including the ones later hidden; the final 10,000 are re-chosen on training data only. For a leakage-free pool, use `prepare --variance-exclude-class "<class>" --out <file>`. Tested for FOXR2 and ATRT-TYR: results changed by under 0.003 AUROC (see RESULTS.md).
- **Batch effects.** Frozen and FFPE samples are mixed. `samples.csv` records `material`, so check whether unknown scores track it.
- **Near unknowns.** Hiding one ATRT subclass while its siblings stay in training is a *near* unknown, and predictions of a sibling subclass are partly "right". `predictions.csv` has `predicted_family_matches` for this.
- **Probe filtering.** Cross-reactive probes are not removed, because no list is on GEO. Pass one with `prepare --exclude-file`.
- **Existing work.** The Heidelberg classifier already reports low-confidence calls, and unknown-type detection for methylation classifiers has been studied before (see [Related work](#related-work)). This project is an open, complementary benchmark, not a new idea.

## Layout

```
src/rareflag/
  download.py    GEO downloads (resumable) + probe annotation
  metadata.py    series-matrix parser -> samples.csv
  preprocess.py  streaming top-variance probe pool -> pool.npz
  models.py      logistic regression / random forest
  ood.py         unknown scores and metrics
  benchmark.py   leave-one-class-out loop, summaries
  opentest.py    open-world test on public cohorts with new tumor types
  orflag.py      two-threshold flag: per-site thresholds for confidence and distance
  baselines.py   published methods for comparison: 1D-SSA (St. Jude), OpenMax (SNUH)
  newtypes.py    recognising new types from a few examples; clustering flagged tumors
  intervals.py   bootstrap 95% confidence intervals for the main numbers, from saved scores
  synthetic.py   synthetic GEO-format data for tests
  cli.py         command line
  mri/           MRI proof of concept: figshare.py (download, read), embed.py (crops, pretrained models), bench.py (hide-one-type + controls), volumes.py (3D NIfTI cases), synapse.py (BraTS download)
tests/           parser, pool, scores, end-to-end benchmark
```

## Results so far

See [RESULTS.md](RESULTS.md). In short:
- **Far unknowns:** a Heidelberg-style calibrated forest (`--model rf_cal`) already flags rare tumor types it has never seen, such as ETMR and FOXR2 neuroblastoma.
- **Near unknowns:** for hidden *subtypes* of a known family (ATRT, pediatric plexus), calibrated confidence catches 3–80%, while Mahalanobis distance in a PCA embedding catches 87–100%.
- **Checks:** the results pass a negative control and a leakage check; `scripts/null_control.py` reproduces the negative control.
- **Combined flag:** `--combine` adds a confidence-or-distance flag. It fixes the one far unknown that distance partly missed (CIC sarcoma, 85% → 100%) but loses a few points elsewhere. The net gain is about one point, within noise.

- **Open-world test on public cohorts (no tumor hidden on purpose):** a new CNS type sitting next to a known one (EP300::BCOR tumors, which the classifier calls "HGNET, BCOR") is flagged 20/20 by Mahalanobis distance and 17/20 by confidence; after local recalibration, 79% vs 49%. Tumor types far from everything are caught by plain confidence: a newly described pineal tumor (PINNED, 26–27 of 27) and 250 non-CNS tumors in St. Jude's cohort (100%). A fourth cohort (GSE296487, Boldrini, Brazil) was added on 21 Dec 2026, after GEO corrected its sample titles: its labels are another classifier's calls, 24% of its known-class samples are flagged by confidence at the reference threshold (12% where the two classifiers agree), and 12 new-type tumors are too few to rank the rules. See RESULTS.md.
- **Two-threshold flag:** flag a tumor if confidence is low *or* distance is high, each with its own per-site threshold. With 100 local known tumors it catches 78% of hidden rare classes (GSE109379), 100% of St. Jude's non-CNS tumors and 96% of PINNED, at 6.4–6.6% false alarms (target 5%). No single score manages all three.
- **Published methods compared (`--baselines`):** St. Jude's 1D-SSA catches far unknowns (non-CNS tumors, AUROC 0.958, as in their paper) but misses near-neighbour CNS types (EP300::BCOR: AUROC 0.611; 3% caught at a local threshold, vs 80% for Mahalanobis). OpenMax is the weakest or, on EP300::BCOR, second weakest; the settings in SNUH's public code (alpha 3, and a line-by-line port of their function) lower its AUROC further. These are reimplementations on a small network, not the authors' full systems; SNUH's released model was not run.
- **New types from a few examples (`new-types`):** 2 examples are enough to name 97–100% of the remaining PINNED tumors; EP300::BCOR needs about 5 (81–96%). Retraining the classifier with so few examples makes the new class the top label for up to 130 of 270 other unknown tumors (at very low probability, so a confidence cut-off still reports them as unknown), and in this setup never reaches a confident probability; a simple nearest-match suggestion mislabels no known tumor. Clustering the flagged tumors without labels groups PINNED into one pure cluster across three array types, but cannot by itself tell a new type from an unusual known one.
- **External validation (GSE109379):** the near-unknown pattern replicates. Pooled over 31 external rare tumors, distance catches 95% versus 76% for confidence. Thresholds drift, though: 5% false alarms on the reference become 10–16% on the external cohort. `python scripts/validation_checks.py` checks that this is not caused by external tumors that closely resemble a reference tumor.

### External validation commands

```powershell
python -m rareflag download --validation                 # ~373 MB
python -m rareflag prepare-validation                    # stops and explains if probes are missing
python -m rareflag prepare --include-file data/processed/val_probes.txt --out data/processed/pool_shared.npz
python -m rareflag prepare-validation --pool data/processed/pool_shared.npz
python -m rareflag validate --pool data/processed/pool_shared.npz --model rf_cal --combine
```

### Open-world test commands

```powershell
python -m rareflag download --open pinned bcor stjude      # ~3.5 GB in total; add boldrini for the fourth cohort
python -m rareflag open-test --cohort pinned --cohort bcor --cohort stjude --model rf_cal --combine
python -m rareflag two-threshold --run results/opentest_rf_cal       # also works on a validate folder
python -m rareflag open-test --cohort pinned --cohort bcor --cohort stjude --model rf_cal --combine --baselines   # + 1D-SSA, OpenMax
python -m rareflag new-types --out results/newtypes      # few-examples study + clustering of flagged tumors (~70 min)
python -m rareflag open-test --cohort boldrini --model rf_cal --combine --baselines --out results/opentest_boldrini   # fourth cohort
python -m rareflag two-threshold --run results/opentest_boldrini
python scripts/boldrini_checks.py --labels data/open    # label check and the per-tumor figures for that cohort
python -m rareflag intervals --results results          # 95% confidence intervals from the saved runs above (~20 min)
```

GEO's processed GSE109379 file has only 42,383 probes, so the reference pool must be rebuilt from the shared probes. The first `prepare-validation` call checks this and prints the commands above.

## Next steps

1. Done: per-site recalibration (`recalibrate`). With 50–100 local known tumors, false alarms fall back to 6–7% (target 5%); the honest external catch rate is then about 80% at 5% or 93% at 10% false alarms. See RESULTS.md.
2. Done: open-world test on public cohorts with new tumor types (`open-test`). Done: separate per-site thresholds for confidence and distance (`two-threshold`). Done: a fourth cohort, Boldrini (GSE296487), added once GEO corrected its sample titles (18 Dec 2026); thresholds again fail to transfer (24% false alarms for confidence, about 6% after local recalibration). Next: confirm on new data whether the split or matched budget is the better default.
3. Try stronger unknown detectors, such as class-conditional kNN, ensembles, or training with an explicit "other" class built from unrelated tumors.
4. MRI: the 2D proof of concept worked for visually distinct tumor types; the 3D test on similar-looking intra-axial tumors did not beat the new-hospital control (see RESULTS_MRI.md). The next real test needs infant posterior-fossa MRI from one institution.

## MRI proof of concept

Same hide-one-type test on open brain MRI: the Figshare brain tumor dataset, 3,064 contrast T1 slices
with glioma, meningioma and pituitary tumors, embedded with a frozen pretrained model.
With BiomedCLIP tumor crops plus Mahalanobis distance, a hidden glioma scores AUROC 0.955 (site-matched)
and a hidden pituitary tumor 0.88. Meningioma is weaker at about 0.80. Random-half controls are at chance.
The general-purpose DINOv2 is much weaker. Details, caveats and commands are in RESULTS_MRI.md.

```powershell
python -m pip install -e ".[dev,mri]"
python -m rareflag mri-download
python -m rareflag mri-embed --model biomedclip --view crop
python -m rareflag mri-benchmark --model biomedclip --view crop
```

## 3D MRI (open TCIA collections, BraTS-style NIfTI)

Download each collection yourself from TCIA (IBM Aspera Connect), unzip, then index it with its tumor type.
Every case needs T1 post-contrast, FLAIR and a tumor mask. Supported names: `-t1c/-t2f/-seg` (BraTS 2023+),
`_t1ce/_flair/_seg`, `_t1ce_img/_flair_img`.

```powershell
python -m rareflag vol-index --root D:\tcia\BraTS-PEDs --label pediatric_hgg --collection BraTS-PEDs --metadata data\brats_peds_metadata.tsv
python -m rareflag vol-index --root D:\tcia\BraTS-Africa --label adult_glioma --collection BraTS-Africa
python -m rareflag vol-embed --model biomedclip
python -m rareflag vol-benchmark --model biomedclip
python -m rareflag vol-benchmark --model biomedclip --context masked   # after vol-embed --context masked
python -m rareflag vol-features                                         # 25 shape/intensity features
python -m rareflag vol-benchmark --emb data\mri3d\emb\features.npz --pca 16 --C 1.0
```

Each case becomes 5 tumor slices x (T1c, FLAIR), embedded and averaged (about 3 s per case on CPU).
The benchmark hides each type in turn and adds two controls: hiding one *site* within a type
(a new hospital with no new tumor type), and hiding a random half of a type.

## Related work

Unknown-type detection for methylation classifiers has been studied before. This project builds on, and should be read alongside, the following work:

- Alom MZ, Tran QT, Breuer A, Orr BA. Enhancing clinical classifier robustness with deep representation learning based OOD detection on DNA methylation data. *arXiv* 2610.36344 (2026; preprint, not peer reviewed). https://doi.org/10.48550/arXiv.2610.36344
  Compares five unknown-type scores, including Mahalanobis distance, on deep-network embeddings of methylation data. 1D-SSA performed best. Unknowns come from another tissue (sarcoma vs brain).
- Lee K, Jeon J, Park JW, Yu S, Won J-K, Kim K, Park C-K, Park S-H. SNUH methylation classifier for CNS tumors. *Clinical Epigenetics* 17, 47 (2025). https://doi.org/10.1186/s13148-025-01824-0
  A CNS tumor classifier that uses OpenMax to send unmatched tumors to an explicit "unknown" class, tested on real unclassifiable cases.
- Tran QT, Breuer A, Lin T, et al. Comparison of DNA methylation based classification models for precision diagnostics of central nervous system tumors. *npj Precision Oncology* 8, 218 (2024). https://doi.org/10.1038/s41698-024-00718-3
  Compares neural-network, kNN and random-forest classifiers trained on GSE90496 and validated on GSE109379 and a St. Jude cohort (GSE276299), the same pairing used here. No unknown-type layer.

What this project adds:
- new types hidden *within* the CNS reference, including near neighbours of known classes;
- a head-to-head comparison with Heidelberg-style calibrated random-forest confidence;
- external validation and per-site threshold recalibration;
- an open-world test on public cohorts with tumor types described after 2018;
- fully open code (MIT).

Both 1D-SSA and OpenMax are reimplemented here and compared on the same tumors (`--baselines`; see [RESULTS.md](RESULTS.md#comparison-with-published-methods-1d-ssa-st-jude-and-openmax-snuh-17-dec-2026)). 1D-SSA matches the St. Jude paper on non-CNS tumors but misses near-neighbour CNS types such as EP300::BCOR; these are reimplementations on a small network, not the authors' full systems.

## Citation for the data

Capper D, Jones DTW, Sill M, et al. DNA methylation-based classification of central nervous
system tumours. *Nature* 555, 469-474 (2018). GEO: GSE90496 and GSE109379.

Open-world test cohorts, from NCBI GEO: GSE338335 (PINNED pineal tumors), GSE211156 (BCOR-altered
CNS tumors), GSE276299 (St. Jude classifier validation set) and GSE296487 (Boldrini pediatric cohort;
use the series matrix as corrected on GEO on 18 Dec 2026, see RESULTS.md). Please cite the original
publications listed on each GEO page.

Thanks to Felipe Silva, Mayara Ferreira Euzébio and Mariana Maschietto (Research Center, Boldrini
Children's Center, Campinas, São Paulo, Brazil), who generated GSE296487, confirmed a labelling problem
I reported and had it corrected on GEO.

MRI: the Figshare brain tumor dataset (Cheng et al., figshare 1512427), and the TCIA collections
[BraTS-PEDs](https://www.cancerimagingarchive.net/collection/brats-peds/),
[BraTS-Africa](https://www.cancerimagingarchive.net/collection/brats-africa/) and
[Brain-Mets-Lung-MRI-Path-Segs](https://www.cancerimagingarchive.net/collection/brain-mets-lung-mri-path-segs/) (CC BY 4.0).
No data are included in this repository; the commands above download them from the original sources.

## How to cite

For the methods and results, please cite the preprint (not yet peer reviewed):

Alshalan, Abdulaziz. Flagging unseen brain tumor types in DNA methylation classifiers: an open benchmark. *Research Square* (2026). https://doi.org/10.21203/rs.3.rs-12156068/v1

For the code and per-tumor results, cite the archive:

Alshalan, Abdulaziz. *rare-cns-flag: flagging unseen rare brain tumor types from DNA methylation and MRI* (2026). Zenodo. https://doi.org/10.5281/zenodo.25323765

The Zenodo DOI above always points to the latest version. Each version also has its own DOI: 0.5.0 is 10.5281/zenodo.25383600, 0.4.0 is 10.5281/zenodo.25345172, 0.3.0 is 10.5281/zenodo.25339188, 0.2.0 is 10.5281/zenodo.25329864, 0.1.0 is 10.5281/zenodo.25323766. Version 1 of the preprint used version 0.4.0; version 2 uses version 0.5.0; version 3, in preparation, uses version 0.6.0. GitHub's "Cite this repository" button gives the preprint citation in other formats.

## License

Code: MIT (see [LICENSE](LICENSE)). The datasets keep their own licenses and citation requirements.
