# Turquoise epithelial follow-up

Exploratory follow-up: turquoise was selected after existing all-module results.
Freeze all 914 original turquoise genes and signed kME weights; do not select genes using validation outcomes. This transported weighted score is not the original PCA eigengene.
GSE178341: source author Epi labels, unsorted processing, N/T specimens. Compare each of the eleven shared author epithelial states within patients. Retain pseudobulks with at least 15 cells; require five paired patients for inference. Coverage gates: 80% of genes and absolute weight, unique identifiers only.
Aggregate raw counts by patient/tissue/state, normalize using full-transcriptome library size to log1p CPM. Standardize genes across eligible subtype pseudobulks; retain original signed weights, dividing by mapped absolute weights. No refitting. Report zero-variance genes explicitly.
Two-sided patient sign-flip tests (exact through 20 patients; otherwise 99,999 simulations, fixed seeds), t-based 95% confidence intervals, BH across all eleven states, unavailable tests assigned p=1 for family accounting.
Technical amendment before patient outcomes: genes with zero validation variance contribute zero after centering and retain their original weights in the denominator. They are reported in the calibration table. This avoids removing genes or refitting weights.
Source processed QC is reused; this does not resolve doublets, ambient RNA, malignancy, differentiation gradients or remaining within-state composition. Results cannot establish metabolic function or causality.
