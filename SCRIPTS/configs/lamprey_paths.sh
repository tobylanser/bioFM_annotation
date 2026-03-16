#!/bin/bash

# Shared path defaults for Dartmouth HPC. Override any of these via environment
# variables before launching a script if you need a different layout.

export PROJECT_HOME="${PROJECT_HOME:-/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation}"
export PROJECT_SCRATCH="${PROJECT_SCRATCH:-/dartfs-hpc/scratch/f007z2t/lamprey_annotation}"
export PROJECT_LAB="${PROJECT_LAB:-/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation}"
export RAW_BAM_ROOT="${RAW_BAM_ROOT:-/dartfs-hpc/scratch/f007z2t/SC001_rawBAMfiles}"
export CONTAINER_DIR="${CONTAINER_DIR:-/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers}"
export MINICONDA_PROFILE="${MINICONDA_PROFILE:-/optnfs/common/miniconda3/etc/profile.d/conda.sh}"
export CELLRANGER_BIN="${CELLRANGER_BIN:-/optnfs/common/CellRanger/cellranger-10.0.0/bin/cellranger}"

if [[ -z "${PYTORCH_SIF:-}" ]]; then
  if [[ -f "${PROJECT_SCRATCH}/pytorch_24.09.sif" ]]; then
    export PYTORCH_SIF="${PROJECT_SCRATCH}/pytorch_24.09.sif"
  else
    export PYTORCH_SIF="${CONTAINER_DIR}/pytorch_24.09.sif"
  fi
fi

if [[ -z "${BRAKER_SIF:-}" ]]; then
  if [[ -f "${PROJECT_SCRATCH}/braker3_latest.sif" ]]; then
    export BRAKER_SIF="${PROJECT_SCRATCH}/braker3_latest.sif"
  else
    export BRAKER_SIF="${CONTAINER_DIR}/braker3_latest.sif"
  fi
fi
