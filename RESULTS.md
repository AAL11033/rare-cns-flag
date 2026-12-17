# First results: infant preset, 16 Dec 2026

Runs on GSE90496 only, 10,000 probes chosen on training data, 3 random 80/20 splits:
- `results/infant_logreg/`: logistic regression
- `results/infant_rf_cal/`: random forest plus calibration, Heidelberg-style

## Headline

**Against a Heidelberg-style baseline, the distance flag adds value only for hidden subtypes of a family the model already knows.**

- **Far unknowns are already handled by calibrated confidence.** ETMR, FOXR2 neuroblastoma, the BCOR and MN1 tumors, CIC sarcoma and the whole ATRT family are a new type to the model. The calibrated forest's confidence flags 100% of each at a 5% false-alarm rate. The weak logistic-regression baseline below made this look like an open problem; it isn't.
- **Near unknowns are where confidence fails.** For a hidden ATRT subtype or pediatric plexus subtype, the model sees a sibling subtype it knows. Calibrated confidence catches 3–80% of these, while the Mahalanobis distance flag catches 87–100%:

| Hidden class | n | Calibrated-forest confidence | Calibrated-forest energy | Mahalanobis distance |
|---|---|---|---|---|
| ATRT, TYR | 37 | 3% | 4% | **97%** |
| ATRT, MYC | 29 | 39% | 54% | **100%** |
| ATRT, SHH | 46 | 61% | 73% | **100%** |
| PLEX, PED A | 15 | 53% | 62% | **87%** |
| PLEX, PED B | 46 | 80% | **88%** | 87% |
| EFT, CIC (far) | 13 | **100%** | **100%** | 90% |

**What this means clinically:** calling a hidden ATRT subtype "another ATRT" is still the right family, so this gain matters only where subtype changes care or prognosis. The headline cases that motivated the project (ETMR called ATRT, FOXR2 called glioma) are already flagged by a calibrated forest on methylation. So the novelty is narrower than the first run suggested:
- **Near-unknown subtypes.**
- **Carrying the method to MRI,** where no methylation classifier exists.

## Combined flag (confidence OR distance)

Run: `python -m rareflag benchmark --model rf_cal --combine`. Raw outputs: `results/infant_rf_cal_combined/`.

The combined flag raises an alert if either the calibrated confidence or the Mahalanobis distance is unusually high. Each score is rescaled on 15% of the training tumors, held back so test data never sets the scale, and the larger of the two is used. To keep the comparison fair, every column below comes from this same run, with models trained on the remaining 85%.

**Share of hidden tumors flagged at a 5% false-alarm rate:**

| Hidden class | n | Confidence | Energy | Distance | Combined (conf. + dist.) | Combined (energy + dist.) |
|---|---|---|---|---|---|---|
| ETMR | 43 | 100% | 100% | 100% | 100% | 100% |
| CNS NB, FOXR2 | 39 | 100% | 100% | 100% | 100% | 100% |
| HGNET, BCOR | 23 | 100% | 100% | 100% | 100% | 100% |
| ATRT, MYC | 29 | 17% | 44% | 100% | 100% | 100% |
| ATRT, SHH | 46 | 54% | 61% | 100% | 100% | 100% |
| ATRT, TYR | 37 | 2% | 2% | **96%** | 90% | 90% |
| HGNET, MN1 | 21 | 100% | 100% | 100% | 100% | 100% |
| EFT, CIC | 13 | **100%** | **100%** | 85% | **100%** | **100%** |
| PLEX, PED A | 15 | 38% | 51% | 87% | 87% | 87% |
| PLEX, PED B | 46 | 78% | **88%** | 86% | 83% | 85% |
| ATRT (whole family) | 112 | 100% | 100% | 100% | 100% | 100% |
| **Mean over hidden classes** | | 70% | 76% | 96% | 96% | **97%** |
| **Worst hidden class** | | 2% | 2% | 85% | **83%** | **85%** |

**Verdict: combining adds little over distance alone.**
- **What it fixes:** CIC sarcoma, the one far unknown that distance partly missed, goes from 85% to 100%.
- **What it costs:** a few points on ATRT-TYR (96% → 90%) and plexus PED B.
- **On balance:** the overall gain is about one point and within noise at these class sizes (n = 13–46).
- **Why:** distance values for unknown tumors run far past the calibration range, so they dominate the combined score. The combined flag ranks tumors almost exactly as distance alone does; AUROC matches Mahalanobis in most rows.
- **Extra cost:** taking the larger of two scores also adds both scores' false alarms. For the plexus classes, the false alarms needed to catch 95% rise from about 11–14% (distance) to 17–22% (combined).

**Practical reading:** a single distance flag in a good embedding covers both near and far unknowns about as well as the combination. The combination is a reasonable safety net, but it is not a clear improvement on this cohort.

Holding back 15% for calibration lowers known-class balanced accuracy slightly (0.95–0.98, vs 0.97–0.98 without), and shifts the single-score numbers a little against the earlier run.

## External validation on GSE109379

Run: `python -m rareflag validate --pool data/processed/pool_shared.npz --model rf_cal --combine`.
Raw outputs: `results/validation_rf_cal_shared/`. The matching internal run on the same probes is in `results/infant_rf_cal_shared/`.

**Setup:**
- **Training:** trained on GSE90496 with the hidden class removed.
- **Thresholds:** each score's threshold is fixed there, at 5% false alarms on reference test tumors.
- **Testing:** both are applied unchanged to GSE109379, 1,104 tumors, 99% FFPE. Nothing is tuned on the external cohort.

**Probe restriction:**
- **Why:** GEO's processed GSE109379 file contains only 42,383 probes, about 10% of the array, so both cohorts use a pool built from those shared probes: 39,588 after X/Y and SNP filtering.
- **Effect:** the internal results on this restricted pool are somewhat weaker than on the full pool. For example, distance catches 74% of hidden ATRT-TYR instead of 97%.
- **A failed first attempt:** a run that used the full-array pool had 88% of its probes missing on the external side and was discarded. `validate` now refuses to run in that situation.

**Pooled over the 9 rare classes found in the external cohort** (31 tumors; CIC sarcoma has none):

| Score | Caught (tumor x repeat) | False alarms on external known tumors (target 5%) | Mean external AUROC |
|---|---|---|---|
| Confidence (`msp`) | 71/93 (76%) | 16.2% | 0.876 |
| Energy | 74/93 (80%) | 14.9% | 0.899 |
| **Distance (`mahalanobis`)** | **88/93 (95%)** | **10.2%** | 0.958 |
| kNN | 70/93 (75%) | 11.0% | 0.914 |
| Combined (conf. + dist.) | 90/93 (97%) | 13.3% | 0.960 |
| Combined (energy + dist.) | 89/93 (96%) | 12.0% | 0.962 |

93 = 31 tumors x 3 repeats, so the effective sample is 31 tumors, not 93.

**Per class, share caught at the reference threshold:**

| Hidden class | n external | Confidence | Distance | Combined (conf. + dist.) |
|---|---|---|---|---|
| ETMR | 6 | 100% | 100% | 100% |
| CNS NB, FOXR2 | 4 | 100% | 100% | 100% |
| HGNET, BCOR | 3 | 100% | 100% | 100% |
| ATRT, MYC | 2 | 83% | 100% | 100% |
| ATRT, SHH | 5 | 33% | 100% | 100% |
| ATRT, TYR | 2 | 0% | 100% | 100% |
| HGNET, MN1 | 5 | 100% | 87% | 100% |
| PLEX, PED A | 1 | 0% | 100% | 100% |
| PLEX, PED B | 3 | 78% | 67% | 67% |
| ATRT (whole family) | 9 | 100% | 100% | 100% |

**What replicates:**
- **Far unknowns:** ETMR, FOXR2 and BCOR are caught by every score.
- **Near unknowns:** for hidden ATRT and plexus subtypes, confidence again misses most (0–83%) while distance catches them. The pattern from the reference cohort holds on independent tumors.

**What does not transfer cleanly:**
- **False alarms:** a threshold set for 5% false alarms on the reference produces 10–16% on the external cohort. Distance drifts least (10%); confidence drifts most (16%).
- **Known-class accuracy:** it also drops, from about 0.96 to about 0.87–0.89 balanced accuracy.
- **Likely cause:** a cohort shift. The external tumors are almost all FFPE, and only 10% of probes are available.
- **Practical point:** a deployed flag would need its threshold re-checked on each new site's own known tumors.

**Caveats:**
- **Tiny external rare classes:** 1–6 tumors each. Per-class percentages are anecdotes; the pooled row is the only real estimate, and it rests on 31 tumors.
- **Label source:** I have not confirmed how the external labels were assigned. If they came from the Heidelberg classifier itself, "known-class accuracy" measures agreement with that classifier.

## Logistic regression run

The first run, using logistic regression, is kept for comparison. Its uncalibrated confidence is a weak baseline, so don't quote these `msp` numbers as "what current tools do".

**Share of hidden tumors flagged at a 5% false-alarm rate:**

| Hidden class | n | msp (confidence) | energy | mahalanobis | knn | Usually called (median conf.) |
|---|---|---|---|---|---|---|
| ETMR | 43 | 77% | 98% | **100%** | **100%** | ATRT, SHH (0.48) |
| CNS NB, FOXR2 | 39 | 69% | 36% | **100%** | **100%** | GBM, MID (0.50) |
| HGNET, BCOR | 23 | **100%** | 71% | **100%** | **100%** | EPN, RELA (0.23) |
| ATRT, MYC | 29 | 16% | 51% | **100%** | 33% | ATRT, SHH (0.75) |
| ATRT, SHH | 46 | 46% | 44% | **100%** | 21% | ATRT, TYR (0.61) |
| ATRT, TYR | 37 | 3% | 36% | **97%** | 23% | ATRT, SHH (0.86) |
| HGNET, MN1 | 21 | **100%** | **100%** | **100%** | **100%** | GBM, MYCN (0.21) |
| EFT, CIC | 13 | 69% | 69% | **90%** | 74% | HMB (0.37) |
| PLEX, PED A | 15 | 31% | 27% | **87%** | 51% | PLEX, AD (0.70) |
| PLEX, PED B | 46 | 43% | 62% | 87% | **100%** | PLEX, PED A (0.65) |
| ATRT (whole family) | 112 | 97% | **100%** | **100%** | 97% | PLEX, PED B (0.17) |

AUROC for Mahalanobis is 0.974–0.998 for every hidden class. Accuracy on the known classes
stays at a balanced accuracy of 0.97–0.99 throughout. Full table: `results/infant_logreg/summary.md`.

**Reading it:**
- **Far unknowns** (a tumor family absent from training) are flagged by almost any score: whole-family ATRT, MN1 and BCOR tumors.
- **Near unknowns** (a subtype whose siblings are in training) are the hard case, and the clinically realistic one. This is where confidence fails and distance works.
- **ETMR** is usually called ATRT-SHH and **FOXR2 neuroblastoma** a midline glioma. Both are misdiagnoses with real treatment consequences, which is the motivating failure.

## Checks that the result is real

| Check | What we did | Result |
|---|---|---|
| Negative control | Hid a random half of six common classes (the other half stays in training), so the "unknowns" are not new | AUROC scattered around chance: 0.19–0.86, mostly 0.3–0.6. The rare-class 0.97–1.0 is far outside this range. The spread shows score levels differ by class, so one global threshold is crude. Script: `scripts/null_control.py` |
| Probe-selection leakage | Rebuilt the 40k probe pool *without* the hidden class's samples (`prepare --variance-exclude-class`) for FOXR2 and ATRT-TYR | Same within 0.003 AUROC (FOXR2 Mahalanobis 0.991 vs 0.991; ATRT-TYR 0.980 vs 0.980) |
| Frozen vs FFPE batch | Material mix per class | Most rare classes are mixed (43–76% FFPE vs 67% overall). The pediatric plexus tumors are 100% FFPE, the majority material. Within hidden classes, frozen samples score about 10–20% higher on Mahalanobis, a mild batch effect worth controlling for later |

## Limits

- **External validation is thin:** GSE109379 has only 31 rare-class tumors, and only 10% of probes are available in its processed file. See the section above.
- **Approximate Heidelberg baseline:** `rf_cal` uses 500 trees and out-of-bag calibration. The real classifier uses 10,000 trees, cross-validated calibration, and newer versions with more classes. It also reports family-level scores, which would partly absorb sibling-subtype confusion.
- **Tissue methylation, not MRI:** this tests the flagging *method*. The clinical goal still needs MRI data.
- **Small classes:** with n = 13–46 per hidden class, a 5-point difference is within noise.

## Timing on a laptop

| Step | Time |
|---|---|
| Download (9.2 GB at ~19 MB/s) | 9.5 min |
| `prepare` (stream 428,799 probes into the pool) | 3.6 min |
| Benchmark, logistic regression (33 fits) | 4.5 min |
| Benchmark, calibrated forest (33 fits) | about 20 min |

## Per-site threshold recalibration (17 Dec 2026)

**Problem.** The thresholds were set on the reference cohort for 5% false alarms. On GSE109379 they gave
10–16% false alarms. A rerun that saves every score (`results/validation_rf_cal_shared_v2`)
reproduced the earlier validation exactly: Mahalanobis 88/93 caught, 10.2% false alarms.

**What was tested** (`python -m rareflag recalibrate --run results/validation_rf_cal_shared_v2`).
The new site runs N of its own tumors of *known* types and re-sets the threshold from them.
False alarms and catches are then measured on the site's other tumors. Each N is tried with 50
random calibration sets, so the table also shows how unlucky one lab could be ("p90"). This takes seconds
on saved scores, with no refitting.

| Mahalanobis score | Threshold from | False alarms (mean / 1 lab in 10 above) | Rare tumors caught |
|---|---|---|---|
| Reference only (no local data) | reference cohort | 10.2% / 10.3% | 95% |
| 10 local known tumors | local 95th percentile | 11.8% / 13.6% | 83% |
| 20 | local | 9.1% / 10.5% | 82% |
| **50** | local | **6.5% / 7.4%** | **80%** |
| 100 | local | 5.9% / 6.6% | 78% |
| 200 | local | 5.4% / 5.8% | 79% |
| 100, target 10% instead of 5% | local 90th percentile | 10.9% / 11.8% | 93% |

The combined score (energy OR Mahalanobis) behaves the same: 5.8% and 79% at N = 100.

**Findings**

1. **About 50–100 local tumors of known types fix the drift.** False alarms come back to 6–7% at
   N = 50 and about 6% at N = 100. Few labs land far from that (p90 7.4% and 6.6%). Below N = 20 the
   local estimate is too noisy to be useful.
2. **The honest catch rate at a true 5% is about 80%, not 95%.** The 95% from the unchanged
   threshold was partly paid for with double the false alarms. On this external cohort the
   real trade-off is about 80% caught at 5% false alarms, or about 93% caught at 10%. A lab can pick
   its point: for rare tumors that change treatment, 10% false alarms (each one means a second look
   or a confirmatory test) may well be acceptable.
3. **Material (FFPE vs frozen) is not the cause.** Thresholds set only on the reference
   cohort's FFPE tumors (about 370 held-out FFPE tumors per split) still gave 10–14% false alarms on this 99% FFPE cohort. The shift is a
   broader cohort/batch difference, so local calibration is needed.
4. **Shift-based shortcuts don't work.** Moving the reference threshold by the local median
   (`shift`, `shift_scale` in the code) fails for bounded scores: `msp` cannot exceed 1, so the
   shifted threshold flags nothing. For Mahalanobis it leaves false alarms near 9%, because the
   spread changes, not just the centre. They stay in the code for comparison only.

**Recommendation for a deploying lab:** run 50–100 recent routine cases of known type, set the
Mahalanobis threshold at the local 90th or 95th percentile, and recheck it whenever the
lab's processing changes.
