# Public data access manifest

Do not upload local copies of these public data files unless their redistribution terms explicitly permit it. Download them from the originating repository, record the download date and checksum, and retain each accession citation.

| Purpose | Source | Expected use |
|---|---|---|
| WGCNA discovery | GEO GSE271719 | Frozen 11-module definition from the paired CRC discovery study. |
| Clinical association / MMR | GEO GSE39582 | Primary clinical microarray cohort. |
| Independent MMR validation | GEO GSE13294 and GSE4554 | Prespecified external validation cohorts. |
| Single-cell contextual analysis | GEO GSE132465 and GSE178341 | Cell-type pseudobulk and clinical deconvolution reference, respectively. |
| Exploratory spatial context | Valdeolivas *et al.* spatial CRC resource; Zenodo DOI `10.5281/zenodo.7760264` | Use source-provided pathology labels and respect source reuse conditions. |

The repository should contain only small manifests, checksums, and scripts that download publicly permitted files. Keep downloads under `data/raw/`, which is excluded by `.gitignore`.

## Included derived definitions

- `frozen_module_weights.csv` contains the 11 archived module memberships and signed weights used for scoring. Its SHA-256 hash is `e9afda89b13e15fcf79dce1c050c03234a1cf22be2a1eed75a90b2ef422e3783`.
- `discovery_network_assignments.csv` records archived versus candidate module labels used for the 5,000-gene network-background enrichment audit.

These are derived gene-level analysis definitions, not participant-level expression data.
