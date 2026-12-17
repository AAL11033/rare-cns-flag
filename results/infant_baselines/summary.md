# Rare-tumor flag benchmark

Model `rf_cal`, 10,000 probes, 3 repeat(s), PCA 64 for embedding scores.

**AUROC**: 0.5 = no better than chance at telling the hidden tumor type from known types; 1.0 = perfect.
**Caught @5% FA**: share of hidden-type tumors flagged when 5% of known tumors are also (wrongly) flagged.
**Usually called**: the known class the model most often assigned to the hidden tumors, with its median confidence.

| Held out | n | Known-class bal. acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | AUROC ssa1d | AUROC openmax | AUROC maha_mlp | AUROC msp_mlp | AUROC combo_msp_maha | AUROC combo_energy_maha | Best caught @5% FA | Usually called (median conf.) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ETMR<br><sub>embryonal tumor with multilayered rosettes</sub> | 43 | 0.967 | 1.000 ± 0.000 | 1.000 ± 0.000 | 0.998 ± 0.001 | 1.000 ± 0.000 | 0.993 ± 0.005 | 0.843 ± 0.057 | 0.999 ± 0.001 | 0.809 ± 0.072 | 0.998 ± 0.001 | 0.998 ± 0.001 | 100% (msp) | PLASMA (0.02) |
| CNS NB, FOXR2<br><sub>CNS neuroblastoma with FOXR2 activation</sub> | 39 | 0.976 | 0.999 ± 0.001 | 0.997 ± 0.001 | 0.993 ± 0.005 | 0.980 ± 0.002 | 0.991 ± 0.008 | 0.861 ± 0.034 | 0.997 ± 0.002 | 0.952 ± 0.028 | 0.993 ± 0.005 | 0.993 ± 0.005 | 100% (msp) | GBM, MID (0.03) |
| HGNET, BCOR<br><sub>CNS high grade neuroepithelial tumor with BCOR alteration</sub> | 23 | 0.967 | 1.000 ± 0.000 | 1.000 ± 0.000 | 0.997 ± 0.001 | 0.993 ± 0.002 | 0.983 ± 0.006 | 0.825 ± 0.033 | 0.997 ± 0.001 | 0.948 ± 0.009 | 0.997 ± 0.001 | 0.997 ± 0.001 | 100% (msp) | HGNET, MN1 (0.02) |
| ATRT, MYC<br><sub>atypical teratoid/rhabdoid tumor, subclass MYC</sub> | 29 | 0.976 | 0.885 ± 0.008 | 0.914 ± 0.006 | 0.986 ± 0.003 | 0.898 ± 0.007 | 0.962 ± 0.005 | 0.832 ± 0.024 | 0.952 ± 0.005 | 0.864 ± 0.007 | 0.986 ± 0.003 | 0.986 ± 0.003 | 100% (mahalanobis) | ATRT, SHH (0.09) |
| ATRT, SHH<br><sub>atypical teratoid/rhabdoid tumor, subclass SHH</sub> | 46 | 0.967 | 0.929 ± 0.010 | 0.944 ± 0.008 | 0.997 ± 0.002 | 0.895 ± 0.008 | 0.952 ± 0.009 | 0.906 ± 0.017 | 0.988 ± 0.008 | 0.874 ± 0.049 | 0.997 ± 0.002 | 0.997 ± 0.002 | 100% (mahalanobis) | ATRT, MYC (0.06) |
| ATRT, TYR<br><sub>atypical teratoid/rhabdoid tumor, subclass TYR</sub> | 37 | 0.974 | 0.736 ± 0.026 | 0.737 ± 0.021 | 0.979 ± 0.006 | 0.894 ± 0.008 | 0.961 ± 0.019 | 0.866 ± 0.050 | 0.955 ± 0.020 | 0.719 ± 0.118 | 0.972 ± 0.014 | 0.972 ± 0.015 | 95% (mahalanobis) | ATRT, SHH (0.20) |
| HGNET, MN1<br><sub>CNS high grade neuroepithelial tumor with MN1 alteration</sub> | 21 | 0.967 | 1.000 ± 0.000 | 0.999 ± 0.001 | 0.994 ± 0.003 | 0.993 ± 0.001 | 0.989 ± 0.003 | 0.817 ± 0.025 | 0.986 ± 0.004 | 0.959 ± 0.019 | 0.994 ± 0.003 | 0.994 ± 0.003 | 100% (msp) | GBM, MYCN (0.02) |
| EFT, CIC<br><sub>CNS Ewing sarcoma family tumor with CIC alteration</sub> | 13 | 0.963 | 0.998 ± 0.000 | 0.999 ± 0.001 | 0.972 ± 0.003 | 0.957 ± 0.003 | 0.988 ± 0.006 | 0.847 ± 0.034 | 0.977 ± 0.008 | 0.962 ± 0.010 | 0.980 ± 0.003 | 0.980 ± 0.003 | 100% (msp) | SFT HMPC (0.02) |
| PLEX, PED A<br><sub>plexus tumor, subclass pediatric A</sub> | 15 | 0.970 | 0.918 ± 0.006 | 0.937 ± 0.005 | 0.977 ± 0.002 | 0.920 ± 0.004 | 0.957 ± 0.007 | 0.946 ± 0.014 | 0.964 ± 0.011 | 0.855 ± 0.019 | 0.964 ± 0.006 | 0.968 ± 0.006 | 87% (mahalanobis) | PLEX, PED B (0.07) |
| PLEX, PED B<br><sub>plexus tumor, subclass pediatric B</sub> | 46 | 0.953 | 0.962 ± 0.003 | 0.978 ± 0.003 | 0.977 ± 0.007 | 0.987 ± 0.003 | 0.952 ± 0.010 | 0.895 ± 0.033 | 0.981 ± 0.011 | 0.897 ± 0.031 | 0.966 ± 0.006 | 0.975 ± 0.006 | 100% (knn) | PLEX, PED A (0.04) |
| ATRT (all family) | 112 | 0.969 | 0.999 ± 0.000 | 1.000 ± 0.000 | 0.995 ± 0.002 | 0.986 ± 0.001 | 0.973 ± 0.014 | 0.792 ± 0.020 | 0.994 ± 0.002 | 0.945 ± 0.033 | 0.995 ± 0.002 | 0.995 ± 0.002 | 100% (msp) | PLEX, PED B (0.02) |

Caveats: one cohort (GSE90496) with no external validation; the probe pool was pre-selected by variance over all samples (see preprocess.py); subclasses of a family still in training (e.g. other ATRT subtypes) make a hidden subclass a *near* unknown, which is expected to be harder.
