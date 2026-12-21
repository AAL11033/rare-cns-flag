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
| ATRT, TYR | 37 | 2% | 2% | **95%** | 90% | 90% |
| HGNET, MN1 | 21 | 100% | 100% | 100% | 100% | 100% |
| EFT, CIC | 13 | **100%** | **100%** | 85% | **100%** | **100%** |
| PLEX, PED A | 15 | 38% | 51% | 87% | 87% | 87% |
| PLEX, PED B | 46 | 78% | **88%** | 86% | 83% | 85% |
| ATRT (whole family) | 112 | 100% | 100% | 100% | 100% | 100% |
| **Mean over hidden classes** | | 70% | 76% | 96% | 96% | **97%** |
| **Worst hidden class** | | 2% | 2% | 85% | **83%** | **85%** |

**Verdict: combining adds little over distance alone.**
- **What it fixes:** CIC sarcoma, the one far unknown that distance partly missed, goes from 85% to 100%.
- **What it costs:** a few points on ATRT-TYR (95% → 90%) and plexus PED B.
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
- **One tumor left out (found 21 Dec 2026):** GSE90496 writes the class "PIN T,  PB B" with two spaces and GSE109379 with one, so the single external tumor of that class matched no trained class and was silently skipped. Labels are now normalised when they are read. The saved runs were not repeated: one more known tumor among about 1,100 moves a false-alarm rate by at most 0.1 point, and no hidden-class tumor is affected.
- **Tumors close to a reference tumor (checked 21 Dec 2026, `scripts/validation_checks.py`):** the open-world test drops external tumors with r >= 0.98 to a reference tumor; this validation does not. 207 of the 1,104 pass that cut-off, but so do 757 of the 2,801 reference samples against each other, so within one group's data it mostly marks similar tumors, not copies. A tumor close to a reference tumor also has a low distance score, so dropping the 207 from the external side alone must raise the rate (10.2% to 12.3% for distance, 16.2% to 16.8% for confidence). Like for like, dropping such tumors from the held-out reference tumors that set the threshold as well, it is 10.3% and 16.6%. The drift reported below is therefore not caused by them.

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
| Negative control | Hid a random half of six common classes (the other half stays in training), so the "unknowns" are not new | AUROC scattered around chance: 0.19–0.86, half of the values between 0.3 and 0.6. This ran with the logistic-regression classifier. Mahalanobis distance ranged from 0.22 to 0.82 here, against 0.97–1.0 on the rare classes with the same classifier. The spread shows score levels differ by class, so one global threshold is crude. Script: `scripts/null_control.py` |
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

## Open-world test on public cohorts (17 Dec 2026)

**Question.** Train on all 91 reference classes (GSE90496), hide nothing, and score public cohorts that contain tumor types the reference never saw. Does the flag fire on the new types and stay quiet on the known ones?

**Setup.** `python -m rareflag open-test --cohort pinned --cohort bcor --cohort stjude --model rf_cal --combine` (3 repeats; 36,082 pool probes measured in every cohort). Each external tumor is labelled *known* (its type is a reference class), *new* (not in the reference: described after 2018, or not a CNS tumor) or *skipped* (label too vague), from the label its authors put on GEO. Every decision is in `results/opentest_rf_cal/labels.csv`. Thresholds are set on held-out reference tumors at 5% false alarms and used unchanged. Ten St. Jude tumors that are near-duplicates of reference tumors (correlation ≥ 0.98: 6 pineoblastomas, 3 CNS NB-FOXR2, 1 control) were dropped, along with 20 vague diagnoses.

| Cohort | New-type tumors | Known-type tumors |
|---|---|---|
| PINNED, a pineal tumor described in 2026 (GSE338335; 450K, EPIC and EPIC v2) | 27 | 0 |
| BCOR-altered CNS tumors (GSE211156) | 20 with EP300/CREBBP::BCOR fusion | 52 (BCOR-ITD, MN1, MYB) |
| St. Jude clinical cohort (GSE276299, EPIC, FFPE) | 250 non-CNS tumors (sarcomas, neuroblastoma, adrenocortical and others) | 670 CNS tumors |

**Results at the reference threshold** (means over repeats; "other labs" = threshold set at the 95th percentile of the *other* cohorts' known tumors, which are measured on newer arrays like the cohort itself; this is the only check possible for PINNED, which has no known tumors of its own):

| New type | What the classifier would call it | Confidence | Mahalanobis | Combined |
|---|---|---|---|---|
| PINNED (27) | pineal parenchymal tumor, pineoblastoma A or pediatric plexus tumor B (10–14, 3–13 and 2–8 of 27, depending on the repeat) | 99% (other labs: 99%) | 100% (97%) | 100% (97%) |
| EP300::BCOR fusion (20) | HGNET, BCOR (14–17 of 20, depending on the repeat) | 85% (83%) | **100% (97%)** | **100% (97%)** |
| Non-CNS tumors (250) | mostly EFT, CIC or chordoma | **100% (99%)** | 85% (22%) | **99.6%** (22%) |

| Cohort | False alarms on known tumors: confidence / Mahalanobis / combined | AUROC: confidence / Mahalanobis / combined |
|---|---|---|
| BCOR-altered (52 known) | 24% / 22% / 20% | 0.874 / 0.965 / 0.965 |
| St. Jude (670 known) | 5.4% / 11.5% / 9.8% | 0.999 / 0.945 / 0.972 |

**Per-site recalibration** (threshold re-set from N of the cohort's own known tumors, 200 random draws; false alarms measured on the rest):

| Cohort, N | Score | False alarms (mean; 1 lab in 10 above) | New types caught |
|---|---|---|---|
| BCOR-altered, N = 20 | Confidence | 9.3%; 18.8% | 49% |
| | Mahalanobis | 9.0%; 18.8% | **79%** |
| | Combined | 9.3%; 18.8% | 80% |
| St. Jude, N = 100 | Confidence | 5.9%; 9.5% | **100%** |
| | Mahalanobis | 5.8%; 9.1% | 75% |
| | Combined | 5.9%; 9.5% | 80% |

### What this shows

1. **A new type that sits next to a known one needs the distance score.** EP300::BCOR tumors resemble the known BCOR-ITD class, and the classifier calls most of them "HGNET, BCOR". Mahalanobis distance flags all 20; confidence flags 17. After recalibration the gap widens: 79% vs 49%.
2. **A new type far from everything is caught by plain confidence.** All 250 non-CNS tumors and 26–27 of 27 PINNED tumors get low confidence. Here Mahalanobis adds nothing and raises false alarms on St. Jude's known CNS tumors (11.5% vs 5.4%). These are concentrated in pineoblastoma (41% of 17), ZFTA ependymoma (32%) and SHH medulloblastoma (27%). Some of the "pineoblastoma" false alarms may be subgroups that were only defined after 2018; the labels do not say.
3. **For comparison with the published classifier:** the PINNED authors report that Heidelberg v12.8 gave 16 of 27 PINNED tumors a medulloblastoma subclass (14 MB_MYO, 2 MB_G34_II) and 11 "no match". Our reimplementation, trained on the 2018 reference, flags 26–27 of 27. The classifiers and thresholds differ, so this is an illustration, not a head-to-head comparison.
4. **The combined flag catches everything at the reference threshold, but needs local recalibration.** Its false alarms are 10% at St. Jude and 20% in the small BCOR cohort. Re-setting the threshold from 100 local tumors brings St. Jude to 5.9%, but lowers its non-CNS catch to 80%, where confidence alone keeps 100%. Recalibrating each part of the combined flag separately is the obvious next fix.
5. **Relation to prior work.** The St. Jude preprint (arXiv 2610.36344) frames unknowns as other tissues (sarcoma vs brain). On St. Jude's own cohort that case is easy even for plain confidence. The case where a distance score earns its place is a new CNS type sitting close to a known one.

### Fourth cohort: Boldrini, Brazil (GSE296487), added 21 Dec 2026

**History.** This cohort was first excluded. With the sample titles GEO first published, a tumor's nearest neighbour in the cohort had the same tumor family about 10% of the time (9-11% over eight random draws of probes), no better than shuffled labels (12%), although every sample looked like a real CNS tumor. I reported this to the depositors. They confirmed that the titles were paired with the wrong cases, and GEO corrected them on 18 Dec 2026. The data matrix did not change. With the corrected titles the same check gives about 75% (74-78% over the eight draws; 57-61% for the exact class), and the classifier's own call matches the expected 2018 class in at least 2 of 3 repeats for 136 of 151 tumors that have a clear one (90%). (An earlier note here said 137; that count took the most frequent call and broke a three-way tie in one tumor's favour.) The loader refuses a series matrix from before the correction. `python scripts/boldrini_checks.py --labels data/open` repeats this check and the other figures in this section (nearest neighbour by correlation on the 5,000 most variable of 20,000 random probes, eight draws; family = the first part of the class code). The first-published titles are no longer served by GEO, so that half of the check needs a copy of the old series matrix (`--first-matrix`).

**Setup.** `python -m rareflag open-test --cohort boldrini --model rf_cal --combine --baselines --out results/opentest_boldrini` (3 repeats; 37,126 pool probes; EPIC arrays). The titles carry the class assigned by the Heidelberg classifier v12.8, so these labels are classifier calls and not independent diagnoses; the GEO record states that, excluding cases classified as control tissue, 135 of 163 reached the 0.9 cut-off for a methylation family (the titles give 172 samples outside the control classes; the two counts are not reconciled). 167 samples have a class in the 2018 reference (157 a tumor class and 10 a control-tissue class; every sample is a tumor specimen, so a control class here is a call, not the tissue type), 12 have a class that is not in it, and 3 were skipped because their class has no clear 2018 counterpart (2 HGG_E, 1 GNT_A). No sample is a near-duplicate of a reference tumor. Every decision is in `results/opentest_boldrini/labels.csv`.

**Results** (means over repeats; 5% false-alarm target):

| Score | False alarms, reference threshold | New types caught, reference threshold | AUROC | False alarms, local N = 100 | New types caught, local N = 100 |
|---|---|---|---|---|---|
| Confidence | 24% | 92% | 0.931 | 5.9% | 64% |
| Mahalanobis | 11% | 67% | 0.857 | 5.8% | 59% |
| Combined (confidence + Mahalanobis) | 21% | 94% | 0.941 | 5.8% | 60% |
| 1D-SSA | 14% | 61% | 0.860 | 6.0% | 37% |
| OpenMax (defaults) | 4% | 11% | 0.776 | 5.9% | 13% |
| OpenMax (SNUH settings, alpha 3) | 4% | 11% | 0.702 | 5.8% | 10% |
| OpenMax (port of SNUH code) | 4% | 11% | 0.725 | 6.1% | 16% |

The 12 new-type tumors, share of repeats flagged at the reference threshold:

| New type | n | What the classifier calls it | Confidence | Mahalanobis | Combined |
|---|---|---|---|---|---|
| Germ cell tumor | 5 | PLEX, PED A (2 of 5) | 100% | 60% | 100% |
| Diffuse midline glioma, EGFR-altered | 1 | DMG, K27 | 100% | 100% | 100% |
| Pineoblastoma, FOXR2 | 1 | PIN T, PB B | 33% | 100% | 100% |
| Embryonal tumor, PLAG-family | 1 | GBM, MYCN | 100% | 100% | 100% |
| DGONC | 1 | CNS NB, FOXR2 | 100% | 100% | 100% |
| Neuroepithelial tumor, PLAGL1 fusion | 1 | SUBEPN, SPINE | 100% | 100% | 100% |
| Malignant peripheral nerve sheath tumor | 1 | LGG, DIG/DIA | 100% | 0% | 100% |
| Langerhans cell histiocytosis | 1 | CONTR, INFLAM | 67% | 0% | 33% |

**Does the class mapping drive the false alarms?** Only a little. Leaving out the 10 control-tissue samples, and then also 6 tumors whose newer subclass has an uncertain 2018 counterpart (pineoblastoma groups 1A and 2, PA_INF_FGFR, EPN_SPINE_SE_A, MET_MEL):

| Known-type set | Confidence | Mahalanobis | Combined | Combined, local N = 100 | New types caught, combined, local N = 100 |
|---|---|---|---|---|---|
| As run (167) | 24% | 11% | 21% | 5.8% | 60% |
| Without control tissue (157) | 21% | 12% | 20% | 6.2% | 60% |
| Also without uncertain subclasses (151) | 20% | 11% | 18% | 5.7% | 60% |

**What this shows.**
1. **Thresholds do not transfer, again.** A 5% target becomes 24% false alarms for confidence, as in the BCOR cohort (24% for confidence and 22% for distance on its 52 known tumors; St. Jude 5.4% and 11.5%). Re-setting the threshold from 100 local tumors brings every score back to about 6%.
   **But much of the 24% is not a false alarm in the usual sense** (added 21 Dec 2026). For the 151 tumors with a clear 2018 counterpart, where this classifier's top class agrees with the v12.8 class, confidence flags 12% of sample-repeats and distance 9%; where it disagrees, confidence flags 89% and distance 23%. So where the two classifiers agree, both scores still flag about twice the target. Of the 118 sample-repeats that confidence flagged, 47 come from tumors on which they agree, 42 from tumors on which they disagree, 21 from control-class samples and 8 from uncertain subclasses. Two cautions: the agreeing subset is selected on this classifier's own output, which is tied to its confidence, so it is not directly comparable with other cohorts; and a disagreement does not show which classifier is right.
2. **The local threshold costs catches here.** The combined flag falls from 94% to 60% of the new types. This is weaker than on the other cohorts.
3. **The two scores cover each other's misses.** Confidence mostly misses the FOXR2 pineoblastoma, which sits next to a known pineal class; distance catches it. Distance misses the nerve sheath tumor; confidence catches it.
4. **OpenMax is the weakest again**, with every setting.
5. **Confidence flags the control-class samples; distance does not.** Confidence flagged the 10 samples with a control-tissue class in 70% of repeats and distance in none. The 3 with the hemispheric-cortex control class were flagged in every repeat and called ganglioglioma in 7 of 9; the one with the cerebellum control class was called SHH medulloblastoma in 2 of 3 repeats without being flagged. These are tumor specimens, and a control-class call may reflect low tumor content; this was not measured. (Corrected 21 Dec 2026: this point first said that low-grade tumors and control tissue cause most false alarms and that all 3 cortex samples were called ganglioglioma. Low-grade glial and glioneuronal tumors plus control-class samples are 48% of the known samples and give 61% of confidence's false alarms, and ganglioglioma is the cortex samples' usual call, not their call in every repeat.)
6. **The two-threshold flag is ahead again, but 12 tumors cannot establish it** (`python -m rareflag two-threshold --run results/opentest_boldrini`). With 100 local tumors it catches 79% at 6.8% false alarms, against 64% at 6.0% for confidence, 60% at 5.7% for the single combined threshold and 59% at 5.8% for distance. The 95% interval for two thresholds minus single combined is -1 to +43 points. The Langerhans cell histiocytosis is not caught by any of these four rules at local thresholds.

**Intervals** (`python -m rareflag intervals`, cohort `boldrini` in `results/intervals/`). False alarms at the reference threshold: confidence 24% (17-30%), Mahalanobis 11% (7-16%), a difference of 12 points (5-20). New types caught at the reference threshold: confidence 92% (75-100%), Mahalanobis 67% (42-92%). Caught with 100 local tumors: two thresholds 79% (52-98%), confidence 64% (30-90%), Mahalanobis 59% (33-83%), single combined 60% (34-88%), 1D-SSA 37% (13-62%), OpenMax 13% (1-33%).

**Limits.** Twelve new-type tumors, one per type except the germ cell tumors, are examples and not statistics. The "known" labels are another classifier's calls, at least about 17% of them below its cut-off, so a flag on a known sample is not always an error. The cohort was scored in a separate run on its own probe set, from fresh-frozen tissue, on a GEO matrix normalised by the depositors (functional normalisation). The mapping from v12 codes to 2018 classes is mine. The Langerhans cell histiocytosis was called inflammatory control tissue, which is arguably a reasonable call for an inflammatory lesion.

**Acknowledgement.** Felipe Silva, Mayara Ferreira Euzébio and Mariana Maschietto (Research Center, Boldrini Children's Center, Campinas, São Paulo, Brazil) generated this dataset, confirmed the labelling problem and had it corrected on GEO.

### Checks

- BCOR and St. Jude columns match their labels: known tumors get the expected class (BCOR-ITD → HGNET, BCOR 15/15; MN1 15/15; MYB 22/22; St. Jude PFA ependymoma 77/77, WNT medulloblastoma 30/30, ETMR 15/15).
- PINNED is a coherent new group, not an artifact of how the data were processed. A PINNED tumor's nearest other PINNED tumor has median correlation 0.76, against 0.54 for its nearest reference tumor. This holds on each array type, including the 450K array the reference used.

### Limits

- Small numbers: 20 EP300::BCOR and 27 PINNED tumors, from a few centres.
- The classifier is our reimplementation trained on the 2018 reference, not the Heidelberg service.
- St. Jude labels are histological diagnoses, mapped to reference classes by hand. The BCOR cohort has only 52 known tumors, so it supports recalibration with N = 20 only.

## Two-threshold flag: separate per-site thresholds for confidence and distance (17 Dec 2026)

**Problem.** When a lab re-sets the combined flag's single threshold from its own tumors, confidence and distance move together. At St. Jude that cost the non-CNS catch (99.6% → 80%), while confidence alone kept 100%.

**Fix.** Flag a tumor if its confidence is low *or* its distance is high, with each part given its own local threshold from the lab's N known tumors (`python -m rareflag two-threshold --run <folder>`, from saved scores, nothing refitted). The 5% budget is shared in one of two ways:
- *split*: 2.5% each;
- *matched*: both parts get the same level. It starts at 2.5% and is raised, to at most 5%, while the union flags no more than 5% of the calibration tumors. With few local tumors the union is often above 5% at the start, so the rule is then the same as *split*: in 42-85% of draws at N = 20, 66-99% at N = 50 and 36-48% at N = 100, depending on the cohort (checked 21 Dec 2026).

**Order of work, to keep the new cohorts a fair test.** The rule was chosen on GSE109379 first. There, *matched* beat *split* (78% vs 74% of hidden classes caught at N = 100) and tied the combined flag (78%). False alarms were slightly higher than the combined flag's: 6.4% vs 5.8%. *Matched* was then applied once to the open-world cohorts.

| Cohort, N local | Combined flag, one local threshold | Two thresholds (matched) | Confidence only | Distance only |
|---|---|---|---|---|
| GSE109379 hidden rare classes, N = 100 | 78% caught, 5.8% false alarms | 78%, 6.4% | 56%, 5.9% | 78%, 5.9% |
| St. Jude non-CNS tumors, N = 100 | 80%, 5.8% | **100%, 6.6%** | 100%, 5.9% | 75%, 5.8% |
| St. Jude non-CNS tumors, N = 50 | 80%, 6.2% | **100%, 7.6%** | 100%, 6.6% | 75%, 6.3% |
| EP300::BCOR tumors, N = 20 | 80%, 9.3% | **88%**, 11.6% | 49%, 9.9% | 80%, 9.6% |
| PINNED, N = 100 (calibrated on the other cohorts' known tumors) | 96%, 5.9% | 96%, 6.5% | 98%, 5.8% | 96%, 5.9% |

### What this shows

- **The two-threshold flag is the only rule that is at or near the top on every cohort.** It catches 78% of hidden rare classes, 100% of non-CNS tumors, 96% of PINNED and 88% of EP300::BCOR tumors. Every single-score rule fails somewhere: confidence on near-neighbour types (49–56%), distance and the combined flag on non-CNS tissue (75–80%).
- **The cost is false alarms slightly above target.** They run 0.6–1.4 points higher than the combined flag at N = 50–100, and about 2 points higher at N = 20, where any local rule is noisy (1 lab in 10 exceeds 17–20%). The *split* rule, which was not chosen, gave lower false alarms in the open-world cohorts (6.1% at St. Jude, 5.7% for PINNED, 9.4% for BCOR) with similar catch rates (100%, 95%, 85%). It may be the better default, but that has to be confirmed on new data rather than picked from these numbers.
- **The same rule of thumb as before:** a new lab needs 50–100 of its own known tumors to set thresholds well.

## Comparison with published methods: 1D-SSA (St. Jude) and OpenMax (SNUH) (17 Dec 2026)

**What was compared.** Two published unknown-type methods for methylation classifiers were reimplemented (`src/rareflag/baselines.py`, `--baselines`) and scored on the same training splits, probes and tumors as this project's flags:
- **1D-SSA** (union of 1-dimensional subspaces), the best method in Alom, Tran, Breuer & Orr, arXiv 2610.36344 (2026). The first singular vector of each class's deep features defines a direction; a tumor that aligns with no class direction is flagged.
- **OpenMax**, used by the SNUH classifier (Lee et al., *Clinical Epigenetics* 17, 47, 2025). Per class, a Weibull model of distances to the class's mean activation moves probability to an "unknown" class. Four versions were run; see "OpenMax with SNUH's published settings" below.
- Both papers use deep-network features, so a small network (10,000 probes → 512 → 500, ReLU, Adam, early stopping) is trained on each split. As controls on the same network: **Mahalanobis on its features** and **its own confidence**.

**Important caveat.** These are faithful reimplementations of the *scores*, not of the authors' full systems. Both papers train much larger, tuned networks (SNUH: an 80,000-unit layer). The "OpenMax" column in the table below uses the original OpenMax defaults (logits, Euclidean distance, tail 20, top 10 classes), with the probability form of SNUH's equations. A sanity check: on the non-CNS tumors at St. Jude, the kind of far-from-training unknowns the St. Jude paper tested (sarcoma vs brain), 1D-SSA here reaches an AUROC of 0.958, against 0.957–0.975 reported there.

Commands: `benchmark`, `validate` and `open-test` with `--baselines` (results in `results/infant_baselines`, `results/validation_baselines`, `results/opentest_baselines`). This project's own numbers are unchanged from earlier runs.

| Test | Confidence (calibrated RF) | Mahalanobis (this project) | Combined (this project) | 1D-SSA | OpenMax | Mahalanobis on network | Network confidence |
|---|---|---|---|---|---|---|---|
| Hidden rare types, GSE90496, mean AUROC (11 types) | 0.948 | **0.988** | 0.986 | 0.973 | 0.857 | 0.981 | 0.889 |
| Same, GSE109379 external, caught at local threshold N = 100 (5.9% false alarms) | 57% | **79%** | **79%** | 47% | 11% | 56% | 24% |
| St. Jude non-CNS (250), caught at local N = 100 (≈6% false alarms) | **100%** | 75% | 80% | 77% | 0.5% | 85% | 93% |
| EP300::BCOR (20), caught at local N = 20 (≈9% false alarms) | 49% | **80%** | **80%** | 3% | 9% | 45% | 18% |
| EP300::BCOR, AUROC vs the same lab's known tumors | 0.874 | **0.965** | **0.965** | 0.611 | 0.599 | 0.892 | 0.778 |
| PINNED (27), caught at reference threshold | 99% | **100%** | **100%** | 81% | 1% | **100%** | 62% |

### OpenMax with SNUH's published settings (correction, 18 Dec 2026)

**Correction.** An earlier version of this file, and version 1 of the preprint, said that SNUH does not report its OpenMax settings. That was wrong. The text of their paper does not state them, but its data-availability section points to their public code (https://github.com/jaeminjj/SH_MC, MIT license). The tutorial there sets the number of revised classes (alpha) to 3, uses Euclidean distance, and calls a tumor unknown when no known class reaches a probability of 0.5. It also defines a tail size of 20 but does not pass it on.

Four versions were therefore run on the same small network and the same splits:

1. **Defaults (alpha 10):** the version above and in preprint version 1.
2. **SNUH settings (alpha 3):** the same score with their alpha.
3. **Port of SNUH's code:** a line-by-line port of the `openmax` function in their `MC.py` (their activation form and their unknown score), revising the 3 highest-scoring classes, as in the original OpenMax method. `tests/test_baselines.py` checks the port against a direct copy of their loop.
4. **SNUH's code as written:** the same port with their class selection unchanged. Their line `input_score.argsort().ravel()[:-1][:alpha]` selects the 3 lowest-scoring classes; the original method revises the highest-scoring ones. Whether this is intended is not known to me.

| Test | 1. Defaults (alpha 10) | 2. SNUH settings (alpha 3) | 3. Port of SNUH code | 4. SNUH code as written | Network confidence |
|---|---|---|---|---|---|
| Hidden rare types, GSE90496, mean AUROC (11 types) | 0.857 | 0.808 | 0.792 | 0.889 | 0.889 |
| Same, caught at 5% false alarms | 14% | 9% | 4% | 45% | 45% |
| Hidden classes in GSE109379, caught at reference threshold (93 tumor-repeats) | 12 (13%) | 11 (12%) | 5 (5%) | 36 (39%) | 36 (39%) |
| Same, false alarms on known validation tumors | 6.8% | 5.7% | 4.2% | 12.2% | 12.2% |
| St. Jude non-CNS (250), AUROC | 0.772 | 0.664 | 0.675 | 0.988 | 0.988 |
| St. Jude non-CNS, caught at local N = 100 | 0.5% | 0.1% | 0.0% | 93% | 93% |
| EP300::BCOR (20), AUROC vs the same lab's known tumors | 0.599 | 0.548 | 0.578 | 0.778 | 0.778 |
| EP300::BCOR, caught at local N = 20 | 9% | 6% | 22% | 18% | 17% |
| PINNED (27), caught at reference threshold | 1% | 0% | 1% | 62% | 62% |

**SNUH's fixed rule** (unknown when no known class reaches 0.5), share of tumors called unknown:

| Tumors | 3. Port of SNUH code | 4. SNUH code as written |
|---|---|---|
| Held-out reference tumors (known types) | 64% | 2% |
| Known-type tumors, St. Jude | 57% | 2% |
| Known-type tumors, BCOR cohort | 93% | 11% |
| Non-CNS tumors, St. Jude (new) | 100% | 85% |
| EP300::BCOR (new) | 100% | 22% |
| PINNED (new) | 100% | 41% |

What this shows:

- **SNUH's settings do not change the conclusion.** Versions 2 and 3 score slightly below the defaults in most tests, and all three stay below every other method.
- **With the fixed 0.5 rule, the port calls most known tumors unknown** on this small network (64% of held-out reference tumors), so it does not separate known from new.
- **The code as written gives the same ranking as the network's plain confidence** (identical AUROC in every test; Spearman correlation 1.0 on the open-world scores). Revising the lowest-scoring classes barely changes the highest probability.
- **None of this tests SNUH's classifier.** These runs use their published settings on this project's small network (10,000 probes, 512 and 500 units). Their network (2,000 selected probes, an 80,000-unit layer) and their released weights were not run. The weights are distributed in a file format that can execute code when loaded, so they were not downloaded.

Results: `results/infant_baselines_v2`, `results/validation_baselines_v2`, `results/opentest_baselines_v2` (fixed-rule table: `fixed_rule.csv` there). The scores of all earlier methods are identical between the original folders and these (maximum difference 0.0). Local-threshold figures for earlier methods differ by up to 1.7 points between the two runs, because the random local draws shift when methods are added; the original folders remain the source for the numbers quoted elsewhere in this file.

### What this shows

- **1D-SSA works for unknowns far from the training data, and fails on near neighbours.** On non-CNS tumors it matches the St. Jude paper (AUROC 0.958) and catches 77% at a local threshold. On EP300::BCOR, a new CNS type next to the known "HGNET, BCOR" class, it is close to chance (AUROC 0.611, 3% caught). A likely reason: its test only uses a tumor's direction, not how far along that direction it sits, and a near-neighbour type probably points almost the same way as its known relative. (Not tested directly.)
- **On this project's tests, PCA-based Mahalanobis beats 1D-SSA everywhere except the non-CNS tumors,** where calibrated confidence is best of all (100%). The St. Jude paper found Mahalanobis weak on deep features (AUROC 0.61–0.91); here Mahalanobis on the network's features is also weaker than on PCA (BCOR AUROC 0.892 vs 0.965). The features matter as much as the score.
- **OpenMax with the original defaults is the weakest method in every test except EP300::BCOR, where only 1D-SSA catches fewer.** With SNUH's published settings its AUROC is lower still (next section), although at a local threshold the port catches 22% of EP300::BCOR tumors, against 9% with the defaults. SNUH's own, much larger trained network was not run, so this result should not be read as a verdict on their classifier.
- **No single method wins everywhere,** which supports the two-threshold flag (confidence for far unknowns, distance for near ones).

### Limits

- One small network, not tuned; the published systems are larger and tuned.
- 1D-SSA and OpenMax depend on the features they are given; a stronger network could change their ranking.
- Same cohort sizes as before: 20 EP300::BCOR and 27 PINNED tumors.

## New tumor types: recognising them from a few examples, and finding them (17 Dec 2026)

Two follow-up studies on the open-world cohorts (`python -m rareflag new-types`; code in `src/rareflag/newtypes.py`, results in `results/newtypes`). Both settings were fixed before the runs and are reported as they came out.

### Few examples: how many are needed to recognise a newly described type?

For PINNED (27 tumors) and EP300::BCOR (20), 1, 2, 3, 5 or 10 examples were added to the 91 reference classes (5 random draws each), and the rest of that type was the test set. Two ways of adding them:
- **retrain:** the calibrated random forest is retrained with the new class, as classifier versions are updated;
- **nearest:** no retraining; a tumor takes the label of its most correlated training tumor.

Also counted: known tumors given the new label (other labs, and the same lab as the examples), and tumors of *other* still-unknown types given the new label ("absorbed": the 250 non-CNS tumors plus the other new type).

| New type | Examples | Retrain: recognised | Nearest: recognised | Retrain: known tumors mislabelled | Retrain: other unknowns absorbed | Nearest: other unknowns absorbed |
|---|---|---|---|---|---|---|
| PINNED | 1 | 93% | 81% | 0 / 722 | 87 / 270 | 1 / 270 |
| PINNED | 2 | 100% | 97% | 0 | 117 | 4 |
| PINNED | 5 | 100% | 97% | 0.2 | 130 | 6 |
| PINNED | 10 | 100% | 100% | 0 | 104 | 6 |
| EP300::BCOR | 1 | 52% | 59% | 0.8 / 722 | 1 / 277 | 0 |
| EP300::BCOR | 2 | 81% | 60% | 1.0 | 1 | 0 |
| EP300::BCOR | 5 | 96% | 81% | 5.0 (4.2 same lab) | 7 | 0 |
| EP300::BCOR | 10 | 96% | 88% | 6.8 (6.2 same lab) | 0 | 0 |

Means over 5 draws. The nearest-match rule mislabelled no known tumor in any draw. Full table, with the worst and best draw: `results/newtypes/summary.md`.

**What this shows**
- **A distinctive new type is learnable from one or two examples.** With 2 PINNED examples, both rules name 97–100% of the remaining PINNED tumors; EP300::BCOR, which sits next to a known class, needs about 5 examples to reach 81–96%.
- **Retraining with a handful of examples makes the new class the top label for unrelated unknowns.** The new PINNED class was the top label for 87–130 of the 270 other unknown tumors, mostly neuroblastoma and rhabdomyosarcoma: anything far from the brain classes lands in the newest distant class. These absorbed tumors keep a very low probability (median 0.025, vs 0.10 for true PINNED tumors at 5 examples), so a system that reports "no match" below a confidence cut-off would still report them as unknown. The problem matters only where the top label is used on its own. The nearest-match rule absorbed 0–6.
- **A hint, not a finding: the retrained class may pick up its relative from the same lab.** With 5–10 EP300::BCOR examples, 4–6 of the 15 "HGNET, BCOR" tumors from the *same* lab were called EP300::BCOR, against none of the 5 "HGNET, BCOR" tumors from St. Jude. With so few tumors this difference is not significant (one-sided Fisher exact test, p = 0.13–0.28), so lab processing and chance cannot be told apart. Nearest match made no such calls.
- **In this setup, retraining never made the classifier confident.** The calibrated probability for a correctly named new-type tumor stayed far below the 0.9 match cut-off (median 0.04 with 1 example, 0.21–0.26 with 10), so under Heidelberg-style reporting these tumors would still read "no match". This may partly reflect the calibration used here (500 trees, one logistic calibrator on out-of-bag scores); the Heidelberg classifier uses 10,000 trees and its own calibration, and may behave differently.
- **Practical reading:** when a new type has only a few published cases, a nearest-match *suggestion* shown alongside the unknown flag ("most similar to the published PINNED cases", with the correlation shown; for PINNED the typical value is 0.76) is safer than retraining the classifier with a new class.

### Discovery: do flagged tumors group into their true types?

The 372 tumors flagged in the open-world test (combined flag, 5% reference threshold, majority of 3 repeats) were clustered without labels (HDBSCAN, min. cluster 5, on a PCA fitted to reference tumors only). 297 were new-type tumors, 75 false alarms of known types. A cluster was called a *candidate new type* if its members' median correlation with their nearest fellow member exceeded their median correlation with their nearest reference tumor.

| Group | Flagged | In its main cluster | Main cluster's purity | Candidate? |
|---|---|---|---|---|
| PINNED (3 array types) | 27 | 89% | 100% | yes |
| EP300::BCOR | 20 | 95% | 90% | yes |
| Synovial sarcoma | 10 | 100% | 91% | yes |
| Rhabdomyosarcoma | 67 | split into 2 pure clusters (8 + 14), 64% unclustered | 100% | yes |
| Neuroblastoma, adrenocortical, osteosarcoma, infantile fibrosarcoma | 137 | 69–95%, all in one mixed cluster of 132 | 48% | yes |
| False alarms: medulloblastoma (2 subgroups), ATRT | 33 | own clusters | 100% | no |
| False alarms: control brain, pineoblastoma, HGNET-MN1 | 22 | own clusters | 100% | **yes** |

**What this shows**
- **New CNS types group cleanly, across arrays.** The 24 clustered PINNED tumors form one pure cluster although they were measured on three array types (450K, EPIC, EPICv2), so the grouping follows biology rather than the platform. Their nearest reference tumor correlates at only 0.53.
- **Non-CNS tissues mostly merge.** A PCA learned from brain tumors does not separate different non-brain tissues; only synovial sarcoma and rhabdomyosarcoma form their own clusters.
- **The candidate rule cannot tell "new" from "unusual known".** It marked all 6 new-type clusters, but also 3 of 6 clusters of known types. Grouping works; deciding whether a group is truly new still needs an expert. A rule calibrated against each cohort's own known tumors may do better; it was not tried here, to avoid fitting the rule to these results.

### Limits
- Two new types only, with 20–27 tumors each; one lab for EP300::BCOR.
- Same-lab effects cannot be separated from biology or chance with these cohorts.
- Most numbers are means over a few draws or repeats. Bootstrap 95% intervals for the main numbers are in the section below.
- The clustering depends on its settings (minimum cluster size, PCA); only the pre-set values were run.

## 95% confidence intervals for the main numbers (17 Dec 2026)

**Method.** Tumor-level bootstrap from the saved scores, nothing refitted (`python -m rareflag intervals`, `src/rareflag/intervals.py`; full table in `results/intervals/summary.md`). Tumors are resampled with replacement within each group (held-out reference, external known, external new type, hidden class). A tumor keeps all its scores, every method and repeat, so detectors are compared on the same tumors and repeats are not counted as extra tumors. Each replicate re-sets the reference threshold and redraws local calibration sets exactly as the original analysis did. 1,000 replicates (50 local draws each); the 2.5th–97.5th percentiles give the interval. When a share is 0% or 100%, the exact Clopper–Pearson interval on the tumor count is used (widened by the bootstrap where replicates varied). On the original data the estimates reproduce the reported numbers to within the 1-point draw noise.

One exclusion, deliberate, and one gap that has since been closed:
- **False alarms under local thresholds get no interval.** Those thresholds hit the target by construction, and duplicated tumors in a resample sit exactly at the threshold, which biases the bootstrap downward. The spread between labs (the "1 lab in 10" rate) is the useful figure there and is already reported above.
- **Hidden-type intervals (GSE90496) were too narrow until 19 Dec 2026.** The first run saved only the hidden tumors' scores, so the threshold's own uncertainty was left out. This is fixed; see "Hidden-type intervals with the threshold's uncertainty" below.

| Result | Estimate (95% CI) |
|---|---|
| St. Jude non-CNS caught by confidence, reference threshold | 100% (98.5–100%), false alarms 5.4% (3.8–7.5%), AUROC 0.999 (0.997–1.000) |
| PINNED caught by confidence, reference threshold | 98.8% (96.3–100%) |
| EP300::BCOR AUROC, Mahalanobis vs confidence | 0.965 (0.923–0.993) vs 0.874 (0.783–0.945) |
| EP300::BCOR caught at local N = 20: Mahalanobis, confidence, 1D-SSA | 79% (56–98%), 49% (26–74%), 3% (0.1–14%) |
| EP300::BCOR caught at local N = 20: two thresholds | 88% (72–100%) |
| 1D-SSA AUROC: St. Jude non-CNS; EP300::BCOR | 0.958 (0.945–0.969); 0.611 (0.486–0.729) |
| GSE109379 hidden classes, reference threshold: Mahalanobis; confidence | caught 95% (85–100%) at 10.2% (8.3–12.4%) false alarms; 76% (60–89%) at 16.2% (13.7–18.4%) |
| GSE109379 hidden classes, local N = 100: two thresholds; Mahalanobis; confidence | 78% (65–89%); 78% (66–89%); 57% (40–71%) |
| St. Jude non-CNS caught, local N = 100: two thresholds; single combined | 99.9% (99.5–100%); 80% (71–89%) |

**Paired differences** (same resampled tumors):

| Comparison | Difference (95% CI) |
|---|---|
| EP300::BCOR caught, local N = 20: Mahalanobis − confidence | +31 points (+5 to +53) |
| EP300::BCOR caught, local N = 20: Mahalanobis − 1D-SSA | +76 points (+50 to +95) |
| EP300::BCOR AUROC: Mahalanobis − confidence | +0.091 (+0.028 to +0.163) |
| EP300::BCOR AUROC: Mahalanobis on PCA − on network features | +0.073 (+0.031 to +0.129) |
| St. Jude non-CNS caught, local N = 100: two thresholds − single combined | +20 points (+11 to +29) |
| GSE109379 hidden caught, reference threshold: Mahalanobis − confidence | +18 points (+3 to +33) |
| GSE109379 hidden caught, local N = 100: two thresholds − single combined | −0.2 points (−10 to +10) |

### Hidden-type intervals with the threshold's uncertainty (19 Dec 2026)

The benchmark now also saves the scores of each fold's held-out known tumors (`known_scores.csv.gz`), which are the tumors that set the threshold. A rerun with this output (`python -m rareflag benchmark --model rf_cal --combine --baselines --out results/infant_known_scores`) reproduces every earlier per-repeat value exactly (maximum difference 0.0). The intervals now resample the hidden tumors and, in each repeat, the known tumors, and re-set the threshold in every replicate. All intervals for the other cohorts are unchanged except one, which the 0%/100% rule above widens: OpenMax on St. Jude non-CNS at the reference threshold, 0% caught, from 0.0–0.7% to 0.0–1.5%.

Share caught at 5% false alarms, with the earlier interval where it changed:

| Hidden type | n | Confidence | Mahalanobis | Combined |
|---|---|---|---|---|
| ATRT, MYC | 29 | 17% (5–34%), was 6–30% | 100% (88–100%) | 100% (88–100%) |
| ATRT, SHH | 46 | 54% (36–66%), was 41–67% | 100% (92–100%) | 100% (92–100%) |
| ATRT, TYR | 37 | 2% (0–5%) | 96% (86–100%), was 91–99% | 90% (80–96%), was 83–96% |
| EFT, CIC | 13 | 100% (75–100%) | 85% (64–100%), was 62–100% | 100% (75–100%) |
| PLEX, PED A | 15 | 38% (18–62%), was 18–58% | 87% (67–100%) | 87% (67–100%) |
| PLEX, PED B | 46 | 78% (65–90%), was 66–89% | 86% (75–95%), was 76–94% | 83% (73–94%), was 72–94% |

ETMR, CNS NB-FOXR2, HGNET-BCOR, HGNET-MN1 and the ATRT family are 100% for all three scores, with unchanged exact intervals.

Mean over the 11 hidden types (new; 312 distinct tumors):

| Score | AUROC (95% CI) | Caught at 5% false alarms (95% CI) |
|---|---|---|
| Confidence | 0.948 (0.942–0.954) | 72% (69–75%) |
| Mahalanobis | 0.988 (0.985–0.991) | 96% (93–98%) |
| Combined | 0.986 (0.981–0.990) | 96% (94–98%) |
| 1D-SSA | 0.973 (0.969–0.977) | 86% (82–89%) |
| OpenMax | 0.857 (0.849–0.865) | 14% (11–17%) |
| Mahalanobis (network) | 0.981 (0.978–0.984) | 89% (86–92%) |
| Network confidence | 0.889 (0.879–0.899) | 45% (41–49%) |

Paired differences on that mean: Mahalanobis − confidence, +24 points caught (+20 to +27) and +0.040 AUROC (+0.035 to +0.045); Mahalanobis − OpenMax, +0.130 AUROC (+0.122 to +0.139). On ATRT, TYR alone, Mahalanobis − confidence is +94 points (+84 to +99).

Two limits remain. The intervals are for these trained models (3 splits); nothing is refitted. And the mean's interval is slightly too narrow, because the ATRT family is resampled separately from its three classes although they are the same tumors, and because types at 100% add no spread.

**What the intervals change.**
- **Every main comparison survives.** Distance beats confidence on the near-neighbour type, 1D-SSA misses it, and the two-threshold flag keeps the non-CNS catch that a single combined threshold loses. None of these intervals includes zero.
- **The small cohorts give wide intervals.** With 20 EP300::BCOR tumors, "79% vs 49%" is really "somewhere between 56% and 98% vs 26% and 74%". The direction is clear, the size is not.
- **1D-SSA on EP300::BCOR is consistent with chance** (AUROC interval includes 0.5), which supports calling it "close to chance".
- **The two-threshold flag ties the single combined flag on GSE109379**, as reported: its advantage is on far unknowns (St. Jude), not on hidden classes.
