# Container Notes

This project currently references HPC-local Singularity containers rather than repo-contained build recipes.

## Known container references in active scripts

- `pytorch_24.09.sif`
  - referenced by Evo2 / ESM-related launch scripts
  - confirmed path:
    - `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers/pytorch_24.09.sif`

- `braker3_latest.sif`
  - referenced by zebrafish BRAKER validation scripts
  - confirmed path:
    - `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers/braker3_latest.sif`

## Confirmed lab-side runtime assets

The Frost lab directory also contains currently relevant non-repo assets:

- current integrated global scRNA objects:
  - `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/integration_global_2026-03-10/union_global.h5ad`
  - `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/integration_global_2026-03-10/ensembl_global.h5ad`
- current zebrafish withheld-rescue benchmark outputs:
  - `/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/withheld_rescue_benchmark/`

These should be documented as external runtime products, not committed directly to GitHub.

## Current status

These images are not yet reproducibly specified in this repository.

For a public GitHub release, one of the following should be added:

1. Dockerfiles / Singularity definition files
2. exact upstream image provenance and version pins
3. a short rebuild recipe documenting:
   - base image
   - CUDA assumptions
   - major packages installed

## Recommendation

Treat container provenance as a release blocker for any claim of full infrastructure reproducibility.
