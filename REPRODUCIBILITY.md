# Reproducibility guide

## Before running

1. Download public data only from the sources listed in `data/DATA_ACCESS.md`.
2. Verify that the platform annotation, sample metadata, and frozen module-definition files match the versions expected by the relevant script.
3. Use an isolated R environment (preferably `renv`) and a Python environment; do not install packages inside analysis scripts.
4. Run the scripts in the order defined in `docs/ANALYSIS_ORDER.md`.

## Environment

The original work used R and Python. Exact package versions are retained in archived session reports in the parent analysis project. Run `environment/bootstrap_renv.R` once in a clean R environment to create and commit an `renv.lock`; review the resulting lock before treating it as the definitive computational environment. Until a clean-machine rerun is documented, this code archive remains a transparent, documented source release rather than a verified one-command reproduction.

Core R packages include `WGCNA`, `limma`, `dtangle`, `Matrix`, `matrixStats`, `survival`, `ggplot2`, `jsonlite`, and `openssl`. Core Python packages include `numpy`, `pandas`, `scipy`, `h5py`, and `matplotlib`.

## Script-level entry points

- `scripts/run_all_module_clinical.R`: tests all predefined modules before and after cellular-composition adjustment.
- `scripts/run_MMR_independent_validation.R`: tests prespecified MMR associations in independent cohorts.
- `scripts/build_clinical_sc_reference.py`: prepares the single-cell reference required by clinical deconvolution.
- `scripts/analyze_black_T_followup.py`: patient-level T-cell contextual analysis for Module 7.
- `scripts/audit_turquoise_patient_genes.py`: patient-level epithelial contextual analysis for Module 1.
- `scripts/export_signed_module_genes.py`: exports signed module gene lists used for direction-separated enrichment.
- `scripts/archive_gprofiler_exports.py`: archives downloaded g:Profiler exports; it does not rerun g:Profiler.
- `scripts/enrich_modules.py`: runs whole-module, fixed-query g:Profiler GO enrichment using the 5,000-gene discovery-network background.
- `scripts/map_modules.R`: creates descriptive all-module maps on one pathology-labelled Visium section; it is not composition-adjusted or patient-level validation.

Run each script only after reading its paired protocol. No script should overwrite source inputs. Preserve original inputs and run in a project copy.
