---
title: "Excluded_Subjects"
output: html_document
---

# OASIS-1 Quality Control

## Excluded Subjects

### OAS1_0121_MR1

- **Decision:** Excluded from primary analysis.
- **Reason:** Abnormal image boundary / apparent truncation.
- **Folder Path** "data/original_data/OASIS-1/disc4/OAS1_0121_MR1/PROCESSED/MPRAGE/T88_111"
- **Evidence:**
  - The brain image shows an abnormal straight boundary.
  - The abnormality is visible in both `t88_gfc` and `t88_masked_gfc`.
  - The individual mask contains 4579 valid blocks, whereas the other 415 subjects contain 4612.
  - The 33 additional locations in the other subjects are concentrated near the lower boundary of the axial slice.
- **Interpretation:** The image appears to have an abnormal truncation or acquisition/processing issue. The exact cause has not been determined.
- **Action:** Excluded from the primary analysis.
- **Date:** 2026-11-15

## QC Summary

| Dataset | Initial n | Excluded n | Final n |
|---|---:|---:|---:|
| OASIS-1 | 416 | 1 | 415 |

**Note:** Original MRI files are retained unchanged. Exclusion is applied during preprocessing.