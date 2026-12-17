# MRI proof of concept: hide one tumor type, 16 Dec 2026

Question: when a brain MRI shows a tumor type the model was never trained on, can it say
"I don't recognise this" instead of forcing it into a known type? This is the same test as
the methylation benchmark, moved to imaging.

## Data and set-up

- **Data:** Cheng et al. brain tumor dataset (Figshare 1512427, open, no account needed).
  It has 3,064 contrast-enhanced T1 slices from 233 patient IDs: 708 meningioma, 1,426 glioma
  and 930 pituitary slices. They come from two hospitals in China (2005–2010) and each has a
  hand-drawn tumor outline. After merging repeat scans (IDs ending in "B"), there are 222 patients.
- **Embeddings:** each slice goes through a frozen pretrained image model, with no fine-tuning.
  - DINOv2 ViT-B/14 is a general-purpose model trained on natural images.
  - BiomedCLIP ViT-B/16 was trained on 15 million figure–caption pairs from PubMed.
  - Each model is run on two views: the **crop** (a square around the tumor outline plus a 25% margin)
    and the **full** slice.
- **Splits:** 5 folds, grouped by patient and stratified by type, so no patient appears in both
  training and test. A patient's score is the mean of their slice scores.
- **Scores:**
  - Confidence (msp, energy) comes from a logistic regression on the embeddings.
  - Distance (Mahalanobis, kNN) is measured in a 32-dimension PCA space.
  - All four are the same code as the methylation work.
- **Site check:** most gliomas (56 of 78) have "MR…" patient IDs and clearly brighter raw
  intensities (median 99th percentile 3,671 vs 1,346). This suggests a second hospital or
  scanner. Meningioma and pituitary have almost only numeric IDs. So "glioma vs the rest" is
  partly confounded with site, and every hidden-type test is also run on the **site-matched**
  subset (numeric-ID patients only).

## Headline (BiomedCLIP, tumor crop, Mahalanobis distance; seed 0 / seed 1)

| Hidden type | Patient AUROC, all patients | Patient AUROC, site-matched | Caught at 5% false alarms (site-matched) |
|---|---|---|---|
| Glioma | 0.963 / 0.959 | **0.955 / 0.952** | 75% |
| Pituitary | 0.883 / 0.890 | **0.881 / 0.874** | 47% |
| Meningioma | 0.635 / 0.638 | 0.798 / 0.810 (energy 0.82) | 56% (energy) |

**Controls** pass. A random half of one type's patients is hidden and scored against held-out
patients of the same type. That is not a new type, so the AUROC should be about 0.5, and it
was 0.44–0.58 across types, scores and seeds.

**Site alone** is moderately detectable. When the "unknown" group is MR-ID gliomas and the
known group is numeric-ID gliomas, the Mahalanobis AUROC is 0.75–0.76.

Known-type accuracy (patient-level balanced) is 0.95–1.00.

## Model and view comparison (patient AUROC, best score per row, site-matched)

| Hidden type | DINOv2 crop | DINOv2 full | BiomedCLIP crop | BiomedCLIP full |
|---|---|---|---|---|
| Glioma | 0.650 | 0.716 | **0.955** | 0.812 |
| Meningioma | 0.836 | 0.824 | 0.819 | **0.899** |
| Pituitary | 0.532 | 0.632 | **0.881** | 0.740 |
| Site control (lower is better) | 0.771 | 0.927 | 0.761 | 0.812 |

- **The medical model matters more than any other choice.** The general-purpose DINOv2 is
  close to useless for hidden pituitary and glioma. BiomedCLIP gets 0.88–0.96 on the same
  images and splits.
- **The full slice adds site signal.** With DINOv2 full slices, site was easier to detect
  (0.93) than most hidden tumor types. Cropping to the tumor reduces that shortcut.
- **Distance beats confidence again**, as in the methylation work. With BiomedCLIP crops,
  Mahalanobis beats msp/energy for glioma (0.96 vs 0.59–0.65) and pituitary (0.88 vs 0.57–0.58).
  Meningioma is the exception: energy is slightly better there (0.82 vs 0.80).
- **Meningioma is the one type the full slice helps.** BiomedCLIP full-slice Mahalanobis scores 0.90
  (site-matched), against 0.80 on the crop. Meningiomas sit against the skull and dura, so the context
  around the tumor is probably informative. A combined score over crop and full slice is a cheap next test.

## What this does and does not show

It shows that the method carries over to MRI. Frozen embeddings from a medical model
plus a distance score flag a hidden tumor type at the patient level. The negative controls
stay at chance, and the site-matched result for gliomas (0.955) shows the score is not
simply detecting the other hospital.

It does not show:

- **Infant tumors.** These are three common adult tumor types that look very different on MRI
  (an intra-axial mass, an extra-axial dural mass, and a sellar mass). Telling ETMR from ATRT
  from medulloblastoma is a much harder, finer-grained problem.
- **3D MRI or multiple sequences.** It uses single 2D slices of one sequence (T1 with contrast),
  with 6 mm slice thickness. Clinical use would need volumes and T2/FLAIR/diffusion.
- **That the tumor region can be found automatically.** The crop uses the dataset's
  hand-drawn outline. A real pipeline needs a segmentation model.
- **Freedom from pretraining leakage.** BiomedCLIP learned from PubMed figures, and this
  dataset is used in many papers. It may have seen some of these images with captions
  naming the tumor type. That could inflate results, and this run cannot rule it out.
- **Precise operating points.** "Caught at 5% false alarms" rests on only about 5–30 known test
  patients per fold, so the threshold is coarse. Treat the AUROCs as the main result.

## Timing (laptop CPU, no GPU used)

| Step | Time |
|---|---|
| Download (880 MB) | about 1 minute |
| Indexing | under 1 minute |
| DINOv2 ViT-B embeddings | 7.5 min (crop), 8.3 min (full) |
| BiomedCLIP embeddings | 6 min per view |
| One benchmark run (10 experiments × 5 folds × 4 scores) | about 1 minute |

## Commands

```powershell
python -m pip install -e ".[dev,mri]"
python -m rareflag mri-download
python -m rareflag mri-embed --model biomedclip --view crop
python -m rareflag mri-benchmark --model biomedclip --view crop
```

Outputs go to results/mri_<model>_<view>/: summary.md, summary.csv, per_fold.csv and config.json.

## Next steps

1. **Rule out pretraining leakage.** Repeat the test with an encoder that cannot have seen this
   dataset, or on another open dataset.
2. **Move to 3D.** Use BraTS (glioma, meningioma, metastases, pediatric). That needs a Synapse
   account and a data-access form, which you must do yourself. Pair it with a 3D brain-MRI
   encoder such as BrainIAC.
3. **Get pediatric posterior-fossa MRI** for the real target (medulloblastoma, ATRT, ETMR).
   This needs a clinical partner or a controlled-access consortium such as CBTN.

---

# 3D first pass: BraTS-PEDs only, 17 Dec 2026

- **Data:** [BraTS-PEDs](https://www.cancerimagingarchive.net/collection/brats-peds/) from TCIA (CC BY 4.0). It has 257 labelled children's
  high-grade glioma cases, 3D, 240×240×155 at 1 mm. The 91 validation cases have no tumor mask and are left out.
- **Embedding:** for each case, 5 axial slices spread through the body of the tumor (slices with at
  least a quarter of the largest tumor area). Each slice is cropped around the tumor in T1 post-contrast and FLAIR and
  run through BiomedCLIP. The results are averaged per sequence, giving 1,024 numbers per case. This took 8.3 min on CPU.
- **Hospital labels:** taken from the TCIA metadata. The hospital is used where given; for blank rows, the source
  is used instead (Boston, and the international DIPG registry).

With one tumor type there is nothing to hide yet. This run measures the **bar a hidden type
will have to clear**: how unusual a *new hospital* looks when the tumor type is the same.
It uses distance scores only (5 folds, seeds 0 / 1).

| Hidden group (same tumor type) | Patients | AUROC Mahalanobis | AUROC kNN |
|---|---|---|---|
| Boston (DFCI-BCH-BWH) | 61 | 0.79 / 0.79 | 0.46 / 0.44 |
| Children's Hospital of Philadelphia | 75 | 0.70 / 0.70 | 0.51 / 0.52 |
| Children's National | 36 | 0.31 / 0.31 | 0.46 / 0.46 |
| DIPG registry (110 institutions) | 80 | 0.27 / 0.27 | 0.26 / 0.26 |
| Random half (control) | 128 | 0.53 / 0.45 | 0.43 / 0.45 |

**Reading it:**
- **The random-half control is at chance**, as it should be.
- **A new hospital can look unusual on its own.** Boston reaches 0.79 and CHOP 0.70. So when other tumor
  types are added from other collections, a hidden type has to score well above about 0.8 before it
  counts as evidence of a new tumor type rather than a new hospital.
- **Scores below 0.5 mean the hidden group looks more typical than the rest.** The DIPG registry is almost all brainstem
  (pontine) tumors, which look alike, so they sit in the middle of the cloud. In this data,
  "hospital" is partly also "where in the brain the tumor is". That is a reminder that site and
  tumor subtype are mixed together here.

**Next:** add a second and third tumor type (BraTS-Africa adult glioma, 1.6 GB; Brain-Mets-Lung
metastases, 622 MB) and run the hide-one-type test against this bar.

---

# 3D hide-one-type test: 4 tumor groups, 17 Dec 2026

## Data

All from TCIA, CC BY 4.0.

| Group | Collection | Patients | Hospitals |
|---|---|---|---|
| Children's high-grade glioma | BraTS-PEDs | 257 | 4 hospitals or sources |
| Adult glioma | BraTS-Africa | 95 | Nigerian centres |
| Other neoplasms (mixed, unspecified) | BraTS-Africa | 51 | the same Nigerian centres |
| Brain metastases from lung cancer | Brain-Mets-Lung-MRI-Path-Segs | 92 (100 scans) | Yale |

## Pipeline

- **Resampling:** every scan goes to 1 mm voxels first. The metastasis scans use 0.45 mm pixels; the others use 1 mm.
- **Embedding:** 5 slices through the tumor body; T1 post-contrast and FLAIR; BiomedCLIP. The two views are averaged.
- **Two views:**
  - **crop:** the square around the tumor.
  - **tumor-only:** everything more than 5 pixels from the tumor is blanked. This removes the skull, which
    is still present only in BraTS-PEDs, and the surrounding anatomy.
- **Validation:** 5 patient-grouped folds, seeds 0 and 1. Each embedding pass took about 17 min on CPU.

## Results (patient-level AUROC, best score per row, mean of two seeds)

| Experiment | Crop | Tumor-only |
|---|---|---|
| Hide children's HGG | **0.94** (Mahalanobis) | 0.70 (Mahalanobis) |
| Hide metastasis | 0.77 (energy) | 0.74 (Mahalanobis) |
| Hide adult glioma | 0.72 (msp) | 0.72 (energy) |
| Hide other neoplasms | 0.65 (msp) | 0.65 (energy) |
| Hide adult glioma, same hospitals only | 0.41 | 0.48 |
| Hide other neoplasms, same hospitals only | 0.58 | 0.57 |
| *Bar: new hospital, same type (Boston / CHOP)* | *0.79 / 0.78* | *0.73 / 0.67* |
| *Random-half controls* | *0.43–0.67, mostly about 0.5* | *0.42–0.66, mostly about 0.5* |

Known-type accuracy was low: patient-level balanced accuracy was 0.63–0.93, and only 0.63–0.65 when
telling adult glioma, metastasis and other neoplasms apart.

## What it means

**This is mostly a negative result, and the checks are what show it.**

1. **The headline 0.94 for children's HGG was an artefact.** BraTS-PEDs is the only collection that
   still has the skull. Once the area around the tumor is blanked, the score falls to 0.70, below the
   new-hospital bar. The model was mostly detecting "this scan wasn't skull-stripped".
2. **No hidden type clearly beats the hospital bar.** Metastasis (0.74–0.77) and adult glioma
   (0.72) land at the same level as a new hospital with the same tumor type.
3. **The cleanest test fails.** With only the Nigerian centres' data, hiding glioma or "other
   neoplasms" scores at chance (0.41–0.58). Here the hospital can't help, so this is the purest test
   of whether the embedding knows tumor type, and it doesn't.
4. **The embedding barely separates these types even with training.** Known-type accuracy is
   0.63–0.65 across adult glioma, metastasis and other neoplasms.

**Why the 2D result looked so much better.** The 2D test used glioma, meningioma and pituitary
tumors. Those sit in completely different places (inside the brain, on its surface, at the skull
base), so even a crude slice embedding separates them. These four groups are all enhancing masses
inside the brain, which is much closer to the real problem: ETMR, ATRT and medulloblastoma all sit in the
same posterior fossa. A frozen 2D figure-caption model is not enough for that. The 2D result may
also have been inflated by pretraining leakage, as noted above.

**What would actually test the idea next:**
- **Tumor shape and texture features** (radiomics) from the 3D mask and all sequences. For example, the
  number of separate lesions is a known strong sign of metastasis. This is quick, needs no new download,
  and shows whether the problem is the embedding or the data.
- **A 3D brain-MRI model** (e.g. BrainIAC). It was trained on brain MRI volumes rather than figures.
  The weights are non-commercial research only, from a third-party mirror that needs verifying.
- **Skull-stripping BraTS-PEDs** (e.g. HD-BET), so every collection is processed the same way.

---

# Shape and intensity features instead of an image model, 17 Dec 2026

25 hand-crafted measurements per case, taken from the 3D whole-tumor mask at 1 mm (code in
`src/rareflag/mri/features.py`):

- **Shape (7):** volume, number of lesions, sphericity, elongation and so on.
- **Intensity (9 per sequence):** T1 post-contrast and FLAIR, each relative to a ring of tissue 3–8 mm outside
  the tumor, so scanner brightness cancels out. They cover tumor/ring brightness, the share of bright and dark voxels,
  spread, texture, and rim vs core.

Absolute position is left out, because the collections use different coordinate spaces.
Computing all 503 cases took 2.5 min on 6 CPU cores. The same benchmark, folds and seeds were used.

| Experiment (patient AUROC, best score, mean of 2 seeds) | Features | BiomedCLIP tumor-only |
|---|---|---|
| Hide children's HGG | 0.63 | 0.70 |
| Hide metastasis | 0.72 (kNN) | 0.74 |
| Hide adult glioma | 0.69 (energy) | 0.72 |
| Hide other neoplasms | 0.69 (Mahalanobis) | 0.65 |
| Hide adult glioma, same hospitals only | 0.36 | 0.48 |
| Hide other neoplasms, same hospitals only | **0.73** (Mahalanobis) | 0.57 |
| *Bar: new hospital, same type (Boston / CHOP)* | *0.75 / 0.67* | *0.73 / 0.67* |
| *Random-half controls* | *0.35–0.66, mostly about 0.5* | *0.42–0.66* |

Known-type balanced accuracy was 0.65–0.82, about the same as BiomedCLIP tumor-only (0.63–0.82).

## What it means

- **Simple measurements do about as well as the image model, but not better.** Neither clears the new-hospital
  bar for any hidden type across all hospitals. So the limit is not mainly the AI model. These
  tumor types overlap on T1c and FLAIR at this level of detail. That fits clinical
  practice, where these tumors often cannot be told apart reliably on imaging, which is why
  molecular tests exist.
- **One real but one-sided signal.** Within the Nigerian centres, hiding "other neoplasms" scores
  0.73: unusual tumors stand out against gliomas from the same hospitals. The reverse (0.36) does not work,
  because "other neoplasms" is a mixed group with a wide spread, so a glioma falls inside it. A known group
  needs to be fairly uniform for "this doesn't fit" to mean anything.
- **Which single measurements carry signal** (one feature, this type vs the rest; full table in
  results/mri3d_feature_auroc.csv):
  - **Metastasis:** wider FLAIR spread inside the tumor (0.83) and more dark, necrosis-like voxels on T1c (0.80).
  - **Children's HGG:** less enhancement (bright share on T1c 0.16, i.e. lower in this type) and more
    rim-than-core enhancement (0.73).
  - **Adult glioma:** larger volume (0.77) and more enhancement (0.75).
  - **Number of lesions carries no signal (0.46–0.54),** probably because these whole-tumor masks merge
    nearby lesions and swelling.
- **Masks may differ by collection.** The BraTS and Brain-Mets-Lung outlines may follow different protocols
  (for example, how much swelling is included). Because each tumor group comes from its own collection,
  that difference is mixed in with tumor type.

## Bottom line for the project

On MRI alone, a "this tumor type is new" flag works when types look clearly different (2D test:
glioma vs meningioma vs pituitary). It does not work reliably among similar enhancing masses inside the brain from
different hospitals, with either a medical image model or classic shape and intensity measurements. The
methylation flag remains the strong result. For infant tumors, the realistic role for MRI is as
one input alongside age, location (posterior fossa) and clinical data. Testing that needs posterior-fossa
infant MRI from one institution, so that location can be used and hospital effects are controlled.
