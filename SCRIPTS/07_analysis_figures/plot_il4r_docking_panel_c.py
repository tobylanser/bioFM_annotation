#!/usr/bin/env python3
"""
Build IL4R docking Panel C (now relabeled Panel B in the manuscript).

Manuscript panel: Fig. 5B — fig_il4r_docking_panel_c.png (side-by-side structural comparison).

Build IL4R docking Panel C as a side-by-side comparison:
  Left  - predicted lamprey ligand-IL4R complex (XP_075910610.1__mature vs IL4R_human, seed 42)
  Right - canonical human IL4-IL4R complex (1IAR, RCSB)

Both panels are rendered with the same orientation (oriented on the receptor)
so that the canonical IL4-contact face on IL4R is directly comparable. PyMOL
renders each scene to a temporary PNG; matplotlib then combines them into the
final panel C with shared labeling.
"""

from __future__ import annotations

import os
import shlex
import subprocess
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg


BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
OUT = BASE / "RESULTS/figures/fig_il4r_docking_panel_c.png"

PRED_PDB = Path(
    "/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/chemokine_discovery/results/"
    "il4r_cd83_3seed_rerun_8101536/XP_075910610.1__mature_vs_IL4R_human/seed_42/"
    "XP_075910610.1__mature_IL4R_human_unrelaxed_rank_001_"
    "alphafold2_multimer_v3_model_1_seed_042.pdb"
)
REF_PDB = Path(
    "/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/chemokine_discovery/data/templates/"
    "phase4/pdb_cache/1IAR.pdb"
)

CANONICAL = [39, 41, 42, 43, 67, 68, 69, 70, 71, 72, 127]
EXEMPLAR = [39, 40, 41, 42, 43, 44, 45, 66, 67, 69, 70, 71, 72, 73, 127]


def shutil_which(exe: str) -> str | None:
    if "/" in exe:
        path = Path(exe)
        if path.exists() and os.access(path, os.X_OK):
            return str(path)
        return None
    from shutil import which
    return which(exe)


def find_pymol_bin() -> str:
    env_bin = os.environ.get("PYMOL_BIN", "").strip()
    candidates = [
        env_bin,
        "/dartfs-hpc/rc/home/t/f007z2t/.conda/envs/pymol_env/bin/pymol",
        "/dartfs-hpc/rc/home/t/f007z2t/miniconda3/envs/pymol_env/bin/pymol",
        "pymol",
    ]
    for cand in candidates:
        if not cand:
            continue
        resolved = shutil_which(cand)
        if resolved:
            return resolved
    raise SystemExit("PyMOL executable not found. Set PYMOL_BIN or activate pymol_env.")


def build_pml_pred(out_png: Path) -> str:
    """Lamprey ligand (chain A) bound to predicted IL4R (chain B); 1IAR receptor align."""
    canon = "+".join(str(r) for r in CANONICAL)
    exemplar = "+".join(str(r) for r in EXEMPLAR)
    return f"""
reinitialize
load {PRED_PDB}, pred
load {REF_PDB}, ref

hide everything
remove hydro

align pred and chain B and name CA, ref and chain B and name CA

show cartoon, pred
color 0xD8A35D, pred and chain A
color 0x4D6A8A, pred and chain B

select pred_exemplar, pred and chain B and resi {exemplar}
show sticks, pred_exemplar and sidechain
color 0x6F4E9C, pred_exemplar

select pred_canonical, pred and chain B and resi {canon}
show sticks, pred_canonical and sidechain
color 0xB65B5B, pred_canonical

select pred_d1, pred and chain B and resi 1-110
set cartoon_transparency, 0.15, pred_d1

bg_color white
set orthoscopic, on
set antialias, 2
set ray_opaque_background, off
set cartoon_fancy_helices, on
set stick_radius, 0.16

orient pred and chain B
zoom pred, 8
ray 2200,1600
png {out_png}, dpi=300
quit
"""


def build_pml_ref(out_png: Path) -> str:
    """1IAR human IL4 (chain A) bound to IL4R (chain B), same orientation logic."""
    canon = "+".join(str(r) for r in CANONICAL)
    return f"""
reinitialize
load {REF_PDB}, ref

hide everything
remove hydro

show cartoon, ref
color 0xD8A35D, ref and chain A
color 0x4D6A8A, ref and chain B

select ref_canonical, ref and chain B and resi {canon}
show sticks, ref_canonical and sidechain
color 0xB65B5B, ref_canonical

select ref_d1, ref and chain B and resi 1-110
set cartoon_transparency, 0.15, ref_d1

bg_color white
set orthoscopic, on
set antialias, 2
set ray_opaque_background, off
set cartoon_fancy_helices, on
set stick_radius, 0.16

orient ref and chain B
zoom ref, 8
ray 2200,1600
png {out_png}, dpi=300
quit
"""


def render_scene(pml_text: str, pymol_bin: str) -> None:
    with tempfile.NamedTemporaryFile("w", suffix=".pml", delete=False) as tmp:
        tmp.write(pml_text)
        pml_path = Path(tmp.name)
    cmd = [pymol_bin, "-cq", str(pml_path)]
    print(f"[run] {' '.join(shlex.quote(c) for c in cmd)}")
    proc = subprocess.run(cmd, check=False, capture_output=True, text=True)
    pml_path.unlink(missing_ok=True)
    if proc.returncode != 0:
        print(proc.stdout)
        print(proc.stderr)
        raise SystemExit(f"PyMOL render failed with exit code {proc.returncode}")


def main() -> None:
    for p in (PRED_PDB, REF_PDB):
        if not p.exists():
            raise SystemExit(f"Missing input PDB: {p}")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pymol_bin = find_pymol_bin()

    with tempfile.TemporaryDirectory() as tmpd:
        left_png = Path(tmpd) / "panel_c_left.png"
        right_png = Path(tmpd) / "panel_c_right.png"

        render_scene(build_pml_pred(left_png), pymol_bin)
        render_scene(build_pml_ref(right_png), pymol_bin)

        for tag, p in (("left", left_png), ("right", right_png)):
            if not p.exists() or p.stat().st_size == 0:
                raise SystemExit(f"PyMOL produced no output for {tag} ({p})")

        fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.2))
        for ax, png, title in zip(
            axes,
            (left_png, right_png),
            (
                "Lamprey XP_075910610.1 + IL4R$_{\\mathrm{human}}$ (seed 42)",
                "Human IL4-IL4R complex (1IAR)",
            ),
        ):
            ax.imshow(mpimg.imread(str(png)))
            ax.set_title(title, fontsize=12)
            ax.axis("off")
        fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.04, wspace=0.04)
        fig.savefig(OUT, dpi=300, bbox_inches="tight")
        plt.close(fig)

    if not OUT.exists() or OUT.stat().st_size == 0:
        raise SystemExit("Combined panel C output missing/empty")
    print(f"[ok] wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
