# Rare-tumor flag benchmark

Model `logreg`, 10,000 probes, 3 repeat(s), PCA 64 for embedding scores.

**AUROC**: 0.5 = no better than chance at telling the hidden tumor type from known types; 1.0 = perfect.
**Caught @5% FA**: share of hidden-type tumors flagged when 5% of known tumors are also (wrongly) flagged.
**Usually called**: the known class the model most often assigned to the hidden tumors, with its median confidence.

| Held out | n | Known-class bal. acc | AUROC msp | AUROC energy | AUROC mahalanobis | AUROC knn | Best caught @5% FA | Usually called (median conf.) |
|---|---|---|---|---|---|---|---|---|
| ETMR<br><sub>embryonal tumor with multilayered rosettes</sub> | 43 | 0.975 | 0.973 ± 0.007 | 0.989 ± 0.005 | 0.998 ± 0.001 | 1.000 ± 0.000 | 100% (mahalanobis) | ATRT, SHH (0.48) |
| CNS NB, FOXR2<br><sub>CNS neuroblastoma with FOXR2 activation</sub> | 39 | 0.978 | 0.962 ± 0.023 | 0.918 ± 0.023 | 0.991 ± 0.004 | 0.987 ± 0.001 | 100% (mahalanobis) | GBM, MID (0.50) |
| HGNET, BCOR<br><sub>CNS high grade neuroepithelial tumor with BCOR alteration</sub> | 23 | 0.977 | 0.999 ± 0.001 | 0.959 ± 0.006 | 0.997 ± 0.001 | 0.996 ± 0.001 | 100% (msp) | EPN, RELA (0.23) |
| ATRT, MYC<br><sub>atypical teratoid/rhabdoid tumor, subclass MYC</sub> | 29 | 0.983 | 0.881 ± 0.003 | 0.942 ± 0.010 | 0.986 ± 0.002 | 0.915 ± 0.006 | 100% (mahalanobis) | ATRT, SHH (0.75) |
| ATRT, SHH<br><sub>atypical teratoid/rhabdoid tumor, subclass SHH</sub> | 46 | 0.977 | 0.931 ± 0.007 | 0.928 ± 0.013 | 0.997 ± 0.002 | 0.911 ± 0.005 | 100% (mahalanobis) | ATRT, TYR (0.61) |
| ATRT, TYR<br><sub>atypical teratoid/rhabdoid tumor, subclass TYR</sub> | 37 | 0.980 | 0.797 ± 0.013 | 0.897 ± 0.010 | 0.980 ± 0.001 | 0.911 ± 0.002 | 97% (mahalanobis) | ATRT, SHH (0.86) |
| HGNET, MN1<br><sub>CNS high grade neuroepithelial tumor with MN1 alteration</sub> | 21 | 0.982 | 0.998 ± 0.001 | 0.997 ± 0.001 | 0.993 ± 0.003 | 0.996 ± 0.000 | 100% (msp) | GBM, MYCN (0.21) |
| EFT, CIC<br><sub>CNS Ewing sarcoma family tumor with CIC alteration</sub> | 13 | 0.980 | 0.969 ± 0.003 | 0.968 ± 0.004 | 0.974 ± 0.002 | 0.966 ± 0.001 | 90% (mahalanobis) | HMB (0.37) |
| PLEX, PED A<br><sub>plexus tumor, subclass pediatric A</sub> | 15 | 0.983 | 0.866 ± 0.011 | 0.864 ± 0.008 | 0.977 ± 0.002 | 0.929 ± 0.004 | 87% (mahalanobis) | PLEX, AD (0.70) |
| PLEX, PED B<br><sub>plexus tumor, subclass pediatric B</sub> | 46 | 0.980 | 0.853 ± 0.019 | 0.895 ± 0.013 | 0.979 ± 0.006 | 0.990 ± 0.001 | 100% (knn) | PLEX, PED A (0.65) |
| ATRT (all family) | 112 | 0.976 | 0.996 ± 0.001 | 0.998 ± 0.001 | 0.996 ± 0.002 | 0.992 ± 0.001 | 100% (energy) | PLEX, PED B (0.17) |

Caveats: one cohort (GSE90496) with no external validation; the probe pool was pre-selected by variance over all samples (see preprocess.py); subclasses of a family still in training (e.g. other ATRT subtypes) make a hidden subclass a *near* unknown, which is expected to be harder.
