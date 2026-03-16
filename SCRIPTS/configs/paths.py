import os
from pathlib import Path


def _env_path(name: str, default: str) -> Path:
    return Path(os.environ.get(name, default))


def _first_existing(*paths: Path) -> Path:
    for path in paths:
        if path.exists():
            return path
    return paths[0]


PROJECT_HOME = _env_path("PROJECT_HOME", "/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
PROJECT_SCRATCH = _env_path("PROJECT_SCRATCH", "/dartfs-hpc/scratch/f007z2t/lamprey_annotation")
PROJECT_LAB = _env_path("PROJECT_LAB", "/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation")
RAW_BAM_ROOT = _env_path("RAW_BAM_ROOT", "/dartfs-hpc/scratch/f007z2t/SC001_rawBAMfiles")
CONTAINER_DIR = _env_path("CONTAINER_DIR", "/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/containers")

PYTORCH_SIF = _first_existing(
    _env_path("PYTORCH_SIF", str(PROJECT_SCRATCH / "pytorch_24.09.sif")),
    CONTAINER_DIR / "pytorch_24.09.sif",
)

BRAKER_SIF = _first_existing(
    _env_path("BRAKER_SIF", str(PROJECT_SCRATCH / "braker3_latest.sif")),
    CONTAINER_DIR / "braker3_latest.sif",
)
