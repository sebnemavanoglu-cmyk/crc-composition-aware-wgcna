# Script guide

| Script | Purpose | Main prerequisite | Output status |
|---|---|---|---|
| `run_all_module_clinical.R` | Fits all-module clinical associations before/after deconvolution adjustment. | Frozen module definition, clinical matrices/metadata, and prepared single-cell reference. | Archived source; requires local inputs. |
| `run_MMR_independent_validation.R` | Tests prespecified MMR associations in external cohorts. | External cohort matrices, platform mapping, and fixed modules. | Archived source; requires local inputs. |
| `build_clinical_sc_reference.py` | Prepares the single-cell reference used by clinical deconvolution. | GSE178341 expression and metadata. | Archived source; requires local inputs. |
| `analyze_black_T_followup.py` | Evaluates Module 7 in T-cell patient pseudobulks. | QC checkpoints and frozen module weights. | Archived source; requires local inputs. |
| `audit_turquoise_patient_genes.py` | Evaluates Module 1 epithelial patient-level gene consistency. | QC checkpoints and frozen module weights. | Archived source; requires local inputs. |
| `export_signed_module_genes.py` | Exports direction-separated gene lists for enrichment. | Frozen module and contextual expression results. | Archived source; requires local inputs. |
| `archive_gprofiler_exports.py` | Audits downloaded g:Profiler exports. | Original downloaded g:Profiler CSV exports. | Archive/audit utility; does not run enrichment. |
| `enrich_modules.py` | Runs whole-module g:Profiler GO enrichment with the 5,000-gene network background. | Archived module weights and discovery assignments. | Requires public API connectivity. |
| `map_modules.R` | Maps all 11 fixed modules on a pathology-labelled Visium section. | Source count matrix, coordinates, pathology labels, and frozen weights. | Descriptive single-section output. |
| `verify_input_checksums.py` | Checks downloaded input files against the user-completed checksum manifest. | Completed `data/input_checksums.tsv`. | Safe preflight utility. |

Scripts retain historical analysis assumptions. Read the matching protocol before execution; do not treat a successful run as proof of biological causality.
