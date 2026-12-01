# Public-release ethics and governance checklist

Complete this checklist before changing repository visibility from private to public.

## Data governance

- [x] The repository does not contain raw CEL files, expression matrices, single-cell count matrices, spatial barcode-level matrices, pathology images, or participant-level clinical rows.
- [x] Included results are aggregate clinical model summaries, gene-level module definitions, and GO term/gene intersections.
- [ ] Recheck each source record's current access, consent, attribution, and reuse terms before any new data release. Public availability does not remove the obligation to cite or follow source-specific conditions.
- [ ] Do not add sample identifiers, patient-level tables, free-text metadata, or pathology images unless their sharing terms have been independently verified.

## Scientific communication

- [x] The README distinguishes composition estimates from directly measured tumour purity.
- [x] The README identifies spatial mapping as descriptive, single-section context rather than patient-level validation.
- [x] The README does not claim a causal regulator, required pathway, or cell-intrinsic mechanism.
- [ ] Ensure any manuscript, preprint, or presentation uses the same interpretation boundaries.

## Authorship and intellectual property

- [ ] Confirm that all people with substantive intellectual or code contributions agree to the public code release, authorship/acknowledgement wording, and MIT licence.
- [ ] Update `CITATION.cff` if co-authors should be listed as software authors.
- [ ] Confirm that no collaborator-provided unpublished code, data, or figures have been included without permission.

## Technical reproducibility

- [x] Fixed module weights and discovery-network assignments are versioned with a SHA-256 check.
- [x] Public-data acquisition and checksum-verification utilities are supplied.
- [ ] Perform and document a clean-machine rerun from fresh public downloads.
- [ ] Commit the generated, reviewed `renv.lock`, a version-pinned Python lockfile, and final input checksums.

## Personal metadata

- [ ] The current Git commit uses a personal email address. If public exposure is unwanted, amend the commit using a GitHub no-reply email before force-pushing the cleaned history.
