"""MRI proof of concept: the same "is this a tumor type I've never seen?" benchmark on brain MRI.

Dataset: Cheng et al. brain tumor dataset (Figshare 1512427): 3,064 contrast-enhanced
T1 slices from 233 patients with meningioma, glioma or pituitary tumor, from two
hospitals in China, with a hand-drawn tumor mask per slice.

Pipeline: download -> index -> embed (pretrained image model, whole slice or tumor
crop) -> leave-one-tumor-type-out benchmark with patient-grouped splits.
"""
