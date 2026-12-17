# Rare-tumor flag benchmark

Model `rf_cal`, 10,000 probes, 3 repeat(s), PCA 64 for embedding scores.

**AUROC**: 0.5 = no better than chance at telling the hidden tumor type from known types; 1.0 = perfect.
**Caught @5% FA**: share of hidden-type tumors flagged when 5% of known tumors are also (wrongly) flagged.
**Usually called**: the known class the model most often assigned to the hidden tumors, with its median confidence.

| Held out | n | Known-class bal. acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | AUROC combo_msp_maha | AUROC combo_energy_maha | Best caught @5% FA | Usually called (median conf.) |
|---|---|---|---|---|---|---|---|---|---|---|
| ETMR<br><sub>embryonal tumor with multilayered rosettes</sub> | 43 | 0.957 | 1.000 ± 0.000 | 1.000 ± 0.000 | 0.998 ± 0.001 | 0.998 ± 0.001 | 0.998 ± 0.001 | 0.998 ± 0.001 | 100% (msp) | GBM, RTK III (0.02) |
| CNS NB, FOXR2<br><sub>CNS neuroblastoma with FOXR2 activation</sub> | 39 | 0.964 | 0.996 ± 0.002 | 0.993 ± 0.005 | 0.992 ± 0.004 | 0.977 ± 0.001 | 0.992 ± 0.004 | 0.992 ± 0.004 | 100% (msp) | GBM, MID (0.03) |
| HGNET, BCOR<br><sub>CNS high grade neuroepithelial tumor with BCOR alteration</sub> | 23 | 0.955 | 1.000 ± 0.000 | 0.999 ± 0.001 | 0.994 ± 0.001 | 0.988 ± 0.003 | 0.994 ± 0.001 | 0.994 ± 0.001 | 100% (msp) | HGNET, MN1 (0.02) |
| ATRT, MYC<br><sub>atypical teratoid/rhabdoid tumor, subclass MYC</sub> | 29 | 0.972 | 0.900 ± 0.009 | 0.920 ± 0.009 | 0.981 ± 0.011 | 0.873 ± 0.008 | 0.977 ± 0.012 | 0.977 ± 0.012 | 95% (mahalanobis) | ATRT, SHH (0.07) |
| ATRT, SHH<br><sub>atypical teratoid/rhabdoid tumor, subclass SHH</sub> | 46 | 0.957 | 0.922 ± 0.002 | 0.932 ± 0.003 | 0.996 ± 0.001 | 0.859 ± 0.007 | 0.995 ± 0.001 | 0.995 ± 0.001 | 100% (mahalanobis) | ATRT, MYC (0.06) |
| ATRT, TYR<br><sub>atypical teratoid/rhabdoid tumor, subclass TYR</sub> | 37 | 0.964 | 0.770 ± 0.014 | 0.779 ± 0.022 | 0.957 ± 0.010 | 0.854 ± 0.013 | 0.924 ± 0.024 | 0.923 ± 0.026 | 74% (mahalanobis) | ATRT, SHH (0.15) |
| HGNET, MN1<br><sub>CNS high grade neuroepithelial tumor with MN1 alteration</sub> | 21 | 0.960 | 1.000 ± 0.000 | 0.999 ± 0.000 | 0.983 ± 0.003 | 0.989 ± 0.001 | 0.986 ± 0.003 | 0.986 ± 0.003 | 100% (msp) | GBM, MYCN (0.02) |
| EFT, CIC<br><sub>CNS Ewing sarcoma family tumor with CIC alteration</sub> | 13 | 0.964 | 0.999 ± 0.000 | 1.000 ± 0.000 | 0.962 ± 0.001 | 0.953 ± 0.002 | 0.976 ± 0.002 | 0.976 ± 0.001 | 100% (msp) | SFT HMPC (0.02) |
| PLEX, PED A<br><sub>plexus tumor, subclass pediatric A</sub> | 15 | 0.964 | 0.941 ± 0.006 | 0.956 ± 0.005 | 0.944 ± 0.010 | 0.916 ± 0.012 | 0.946 ± 0.012 | 0.955 ± 0.012 | 76% (mahalanobis) | PLEX, PED B (0.05) |
| PLEX, PED B<br><sub>plexus tumor, subclass pediatric B</sub> | 46 | 0.948 | 0.987 ± 0.004 | 0.993 ± 0.004 | 0.976 ± 0.009 | 0.993 ± 0.001 | 0.980 ± 0.005 | 0.985 ± 0.005 | 100% (knn) | PLEX, PED A (0.02) |
| ATRT (all family) | 112 | 0.969 | 1.000 ± 0.000 | 0.999 ± 0.001 | 0.992 ± 0.002 | 0.980 ± 0.002 | 0.993 ± 0.001 | 0.993 ± 0.001 | 100% (msp) | MELAN (0.02) |

Caveats: one cohort (GSE90496) with no external validation; the probe pool was pre-selected by variance over all samples (see preprocess.py); subclasses of a family still in training (e.g. other ATRT subtypes) make a hidden subclass a *near* unknown, which is expected to be harder.
