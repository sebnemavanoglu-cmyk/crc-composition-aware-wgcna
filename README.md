# Composition-aware clinical interpretation of colorectal-cancer co-expression modules

This repository accompanies a retrospective colorectal-cancer (CRC) analysis of predefined WGCNA modules discovered in 49 paired tumour and normal samples (GSE271719). It asks whether module--clinical trait associations persist after adjustment for cellular composition estimated by single-cell-reference deconvolution.

> **Scope:** This is an analysis-code and derived-results release. It is not a clinical decision tool, a direct tumour-purity analysis, or a causal/mechanistic study.

## What is included

- Reproducible analysis scripts for the all-module clinical association, independent MMR validation, single-cell contextual analyses, whole-module GO enrichment, and descriptive Visium mapping.
- Protocols that define cohorts, models, multiplicity correction, gene-coverage checks, and interpretation limits.
- Small, derived result tables and selected visual outputs used in reporting.
- A data manifest with the public accessions and the inputs required to rerun each analysis.
- The fixed 11-module gene-weight definition and discovery-network assignment audit needed to reproduce module scoring and whole-module GO queries.

## What is not included

- Raw or processed expression matrices, single-cell count matrices, downloaded GEO archives, R libraries, caches, temporary files, log files, or personal paths.
- Original pathology/histology images downloaded from spatial-source studies. Obtain those directly from the source study and respect its reuse terms.
- Any claim of direct tumour-purity adjustment: this project uses **single-cell-reference deconvolution estimates of relative RNA contributions from eight cell classes**, not matched measured tumour purity.

## Main workflow

1. Keep the 11 GSE271719 WGCNA module definitions and weights fixed.
2. Score modules in clinical microarray cohorts and test MMR/MSI, metastasis, recurrence-free survival, and overall survival.
3. Estimate broad cellular composition with `dtangle` and a single-cell reference; refit the same clinical models with composition covariates.
4. Examine only composition-adjustment-supported module associations in patient-level single-cell pseudobulks.
5. Treat spatial analyses as exploratory anatomical context, not validation of bulk-to-anatomy prediction.

## Results snapshot

| Analysis layer | Prespecified comparison | Reported observation | Interpretation boundary |
|---|---|---|---|
| Clinical bulk | GSE39582 MMR analysis, before vs. after composition adjustment | 7 of 10 evaluable module associations had a smaller absolute coefficient after adjustment. | Attenuation is compatible with composition contribution; it does not quantify direct tumour purity. |
| Clinical bulk | Fixed Module 7 and Module 1 scores in dMMR tumours | Associations remained supported in the primary cohort after adjustment and were examined in independent cohorts. | Cross-cohort support was not uniform; no prognostic claim is made. |
| Single-cell | Patient-level tumour--normal pseudobulks | Module 7 increased in T-cell pairs; Module 1 decreased in comparable epithelial populations. | These cohorts are distinct from the clinical cohorts and provide cellular context, not attribution of clinical effects. |
| Spatial | One pathology-labelled Visium section | Fixed module scores were mapped descriptively on a common section. | A single mixed-cell section is illustrative, not patient-level spatial validation. |

## Key reporting constraints

- The patient is the inferential unit for paired and clinical analyses.
- Clinical and single-cell analyses were performed in different public cohorts. Cellular findings contextualize clinical associations; they do not identify their cellular source.
- Deconvolution adjustment can attenuate or strengthen a coefficient. It does not prove a cell-intrinsic mechanism or eliminate unmeasured composition differences.
- g:Profiler results are exploratory, direction-separated enrichment analyses; they do not establish pathway activation, necessity, or causality.

## Setup and execution

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md), `data/DATA_ACCESS.md`, `environment/`, and `scripts/` before running any code. Scripts were archived with their source analysis logic. Some require source matrices, platform annotations, frozen module definitions, and an R/Python environment that are not included here. Each protocol names the required inputs and the expected checks.


### Repository layout

```text
data/          public-data access manifest, acquisition script, and checksum template
docs/          analysis order, references, and result-table guide
environment/   package manifests and an explicit renv bootstrap script
figures/       selected, derived reporting figure(s)
protocols/     prespecified analysis and interpretation protocols
results/       compact derived tables; no raw participant-level expression data
scripts/       archived R/Python analysis and figure-generation scripts
```

## Release status

This v0.1.0 release contains the archived source scripts and small, derived reporting outputs needed to audit the reported analyses. It is **not yet a verified clean-machine, end-to-end rerun** because raw/processed input matrices are not redistributed and an exact package lockfile has not yet been generated from a clean rerun. The `data/` manifest, checksum template, acquisition script, and `environment/` bootstrap make those remaining requirements explicit rather than hiding them.

## Citation

The initial tagged release is archived on Zenodo: [10.5281/zenodo.24729692](https://doi.org/10.5281/zenodo.24729692). If you use this repository, please cite that archived release:

> Avanoğlu, Ş., Kurt, O. N., & Chachoua, I. (2026). *Composition-aware clinical interpretation of colorectal-cancer co-expression modules* (Version 0.1.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.24729692

```bibtex
@software{avanoglu_2026_crc_wgcna,
  author  = {Avanoğlu, Şebnem and Kurt, Orhan Nedim and Chachoua, Ilyas},
  title   = {Composition-aware clinical interpretation of colorectal-cancer co-expression modules},
  year    = {2026},
  version = {0.1.0},
  publisher = {Zenodo},
  doi     = {10.5281/zenodo.24729692},
  url     = {https://doi.org/10.5281/zenodo.24729692}
}
```

The repository's `CITATION.cff` file powers GitHub's **Cite this repository** panel. Cite the underlying datasets and methods separately using `docs/REFERENCES.md`.

## License

The analysis code is released under the [MIT License](LICENSE). This licence applies to this repository's code and original documentation only; it does not override the terms governing the public datasets, third-party software, or source-study images.
