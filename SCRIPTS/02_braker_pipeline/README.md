## BRAKER Pipeline

Canonical production BRAKER backbone for the public minimal tree.

Primary entry points:

- `01_star_align_evidence.sh`
- `02_run_braker_production.sh`
- `03_embed_braker.sh`
- `03_run_esm2_braker.py`
- `04_faiss_braker.sh`
- `04_annotate_braker_orthology.py`

Purpose:

- build the transcript/protein-supported BRAKER backbone
- embed BRAKER proteins with ESM-2
- assign semantic identities through FAISS-based orthology matching

Shared path defaults:

- `../configs/lamprey_paths.sh`
- `../configs/paths.py`
