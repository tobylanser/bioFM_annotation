#!/usr/bin/env python3
"""
Cross-species UMAP of mean-pooled ESM-2 protein embeddings.

Manuscript panel: Supp Fig. S8 — scrna_benchmarking/esm_cross_species_umap.png

Two panels: (A) colored by species; (B) colored by curated gene-module family.

Inputs (existing artifacts; add species by appending to SPECIES):
  - lamprey RefSeq baseline ESM embeddings (NP_/XP_ keys)
  - accepted lamprey Evo2 additions from the frozen RefSeq+Evo2 traceback
  - zebrafish UniProt UP000000437 ESM embeddings (UniProt entry keys)

Module labels: a small CURATED HGNC-symbol dictionary; resolved per species via
  - lamprey: XP_/NP_ protein -> human UniProt (DIAMOND) -> GN= symbol (human FASTA)
  - zebrafish: parse GN= from the zebrafish UniProt FASTA headers directly
  - Evo2: frozen traceback display_name/human_symbol for accepted additions only

Unlabeled proteins are plotted in light grey so the curated families read clearly
without overclaiming the labels we don't have.

Honesty notes (per Submission Checklist 12b):
  - mean-pooling convention is shared across species (all came from the same ESM-2 650M model)
  - UMAP geometry is descriptive only; the embedding similarity it summarizes is the substance
  - we label only where a curated mapping supports it; everything else stays "Unlabeled"
"""
from __future__ import annotations
import re
from pathlib import Path
import numpy as np
import pandas as pd
import torch
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import umap
from sklearn.decomposition import PCA
from sklearn.preprocessing import normalize

BASE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
LAB = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation")
SCRATCH = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation")

SPECIES = [
    # (label, .pt path, source kind)
    # Sea lamprey only on the lamprey side (per the manuscript scope lock; L. reissneri is the
    # separate side-arm and is intentionally NOT included here).
    ("Sea lamprey (RefSeq)",       LAB / "esm2_results/refseq_baseline_embeddings.pt", "lamprey_refseq"),
    ("Sea lamprey (Evo2 additions)", SCRATCH / "esm2_results/evo2_embeddings_refseq_20260323.pt", "evo2"),
    ("Zebrafish (UniProt)",        LAB / "esm2_results/new_species/zebrafish_UP000000437_embeddings.pt", "zebrafish_uniprot"),
    ("Human (UniProt)",            LAB / "esm2_results/new_species/human_UP000005640_embeddings.pt", "human_uniprot"),
    ("Elephant shark (UniProt)",   LAB / "esm2_results/new_species/elephant_shark_UP000314986_embeddings.pt", "shark_uniprot"),
    ("Octopus (UniProt)",          LAB / "esm2_results/new_species/octopus_sinensis_UP000515154_embeddings.pt", "octopus_uniprot"),
]
SAMPLES_PER_SPECIES = 8000   # cap to keep UMAP responsive; set None for all
SEED = 0
PCA_COMPONENTS = 64
UMAP_PARAMS = {
    "n_neighbors": 45,
    "min_dist": 0.18,
    "metric": "cosine",
    "spread": 1.1,
    "random_state": SEED,
}

DIAMOND = BASE / "RESULTS/data/diamond/lamprey_vs_human_seqid_refseq_frozen_20260520.tsv"
EVO2_TRACEBACK = SCRATCH / "final_annotation_refseq/refseq_plus_evo2_traceback_frozen_20260520_named.csv"
HUMAN_FASTA = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/"
                   "validation_stress_test/human_reference/human_proteome.fasta")
ZFISH_FASTA = LAB / "esm2_results/new_species/zebrafish_UP000000437.fasta"
SHARK_FASTA = LAB / "esm2_results/new_species/elephant_shark_UP000314986.fasta"
OCT_FASTA   = LAB / "esm2_results/new_species/octopus_sinensis_UP000515154.fasta"

OUT_DIR = BASE / "RESULTS/figures/scrna_benchmarking"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_FIG = OUT_DIR / "esm_cross_species_umap.png"
OUT_CSV = BASE / "RESULTS/tables/esm_cross_species_umap_coords.csv"

# ---- curated gene-module dictionary (HGNC symbols -> module) ----
# Intentionally small and conservative; expand as needed. Everything else = "Unlabeled".
MODULE_GENES = {
    "Immune": {
        # cytokines / interleukins / TNF-fam ligands
        "IL1A","IL1B","IL2","IL4","IL6","IL7","IL10","IL12A","IL12B","IL13","IL15","IL17A",
        "IL18","IL21","IL23A","TNF","TNFSF10","TNFSF13B","IFNG","IFNA1","IFNA2","IFNB1","TGFB1",
        # cytokine receptors / immune surface
        "IL2RA","IL2RG","IL4R","IL6R","IL7R","IL10RA","IL10RB","IL13RA1","IL13RA2","IFNAR1","IFNAR2",
        "IFNGR1","IFNGR2","TNFRSF1A","TNFRSF1B","TNFRSF10A","CD3D","CD3E","CD3G","CD4","CD8A","CD8B",
        "CD19","CD20","CD22","CD79A","CD79B","CD83","PTPRC","FOXP3","RORC",
        # innate / TLRs / complement / IFITM
        "TLR2","TLR3","TLR4","TLR5","TLR7","TLR9","MYD88","IRAK4","NFKB1","NFKB2","IRF3","IRF7","IRF8",
        "C1QA","C1QB","C1R","C1S","C3","C5","CFB","CFI","MBL2","IFITM1","IFITM2","IFITM3",
    },
    "TF": {
        "SOX2","SOX10","RUNX1","RUNX2","RUNX3","GATA1","GATA2","GATA3","MYB","TBX21",
        "EOMES","FOXP3","FOXO1","FOXO3","STAT1","STAT3","STAT4","STAT5A","STAT6",
        "SPI1","CEBPA","KLF4","NANOG","POU5F1","BCL11A","BCL11B","IKZF1","IKZF2","PAX5","ETS1","ETV6",
    },
    "Erythroid / iron": {
        "ALAS2","FTH1","FTL","NCOA4","TFRC","TF","HBA1","HBA2","HBB","HBE1","HBG1","HBG2",
        "EPOR","GATA1","SLC25A37","SLC25A38","SLC11A2","SLC40A1","EPB42","ANK1","SPTB","SPTA1",
    },
    "Cytoskeleton": {
        "ACTA1","ACTA2","ACTB","ACTG1","TUBA1A","TUBA1B","TUBB","TUBB1","TUBB2A","TUBB3","TUBB4A",
        "VIM","DES","KRT5","KRT8","KRT18","MYH9","MYH10","MYL6","TMSB4X",
    },
    "Histone": {
        "H4C1","H2BC1","H2AC1","H1-0","H3-3A","H3-3B",
    },
}
# Explicitly resolve symbols with multiple plausible families. The module panel is
# a visualization aid, not an ontology, so each displayed symbol gets one color.
SYMBOL_MODULE_OVERRIDES = {
    "FOXP3": "Immune",
    "GATA1": "Erythroid / iron",
}


def build_symbol_to_module() -> dict[str, str]:
    out: dict[str, str] = {}
    duplicates: dict[str, set[str]] = {}
    for mod, syms in MODULE_GENES.items():
        for sym in syms:
            key = sym.upper()
            if key in out and out[key] != mod:
                duplicates.setdefault(key, {out[key]}).add(mod)
            out.setdefault(key, mod)
    for sym, mod in SYMBOL_MODULE_OVERRIDES.items():
        if mod not in MODULE_GENES:
            raise ValueError(f"Unknown module override for {sym}: {mod}")
        out[sym.upper()] = mod
        duplicates.pop(sym.upper(), None)
    if duplicates:
        details = "; ".join(f"{sym}: {sorted(mods)}" for sym, mods in sorted(duplicates.items()))
        raise ValueError(f"Ambiguous module symbols without overrides: {details}")
    return out


# Build reverse map: symbol -> module (case-insensitive; zebrafish GN symbols are
# typically lowercase versions of the human gene, e.g. "il4r" vs IL4R)
SYMBOL_TO_MODULE: dict[str, str] = build_symbol_to_module()


def module_of(symbol: str) -> str:
    return SYMBOL_TO_MODULE.get(str(symbol).upper(), "Unlabeled")

SPECIES_COLORS = {
    # Colorblind-safe Okabe-Ito family with lamprey tracks kept separate.
    "Sea lamprey (RefSeq)":         "#0072B2",
    "Sea lamprey (Evo2 additions)": "#56B4E9",
    "Zebrafish (UniProt)":          "#E69F00",
    "Human (UniProt)":              "#009E73",
    "Elephant shark (UniProt)":     "#D55E00",
    "Octopus (UniProt)":            "#CC79A7",
}
MODULE_COLORS = {
    "Immune":           "#0072B2",
    "TF":               "#009E73",
    "Erythroid / iron": "#D55E00",
    "Cytoskeleton":     "#CC79A7",
    "Histone":          "#E69F00",
    "Unlabeled":        "#D0D0D0",
}


# ----------------------------- helpers -----------------------------
def _gn_from_header(h: str) -> str:
    m = re.search(r"GN=([A-Za-z0-9-]+)", h)
    if m:
        return m.group(1)
    parts = h.split("|")
    return parts[2].split("_")[0] if len(parts) >= 3 else ""


def load_uniprot_gn_map(fasta: Path) -> dict[str, str]:
    """One generic loader for any UniProt-formatted FASTA. Keys include the full
    record id ('tr|ACC|ENTRY_X'), the bare UniProt accession, and the bare entry
    name — all mapping to the GN= gene symbol. Used both for per-species GN
    lookup (when the proteome is its own species) and as the human-side resolver
    on top of the lamprey -> human DIAMOND chain.
    """
    out: dict[str, str] = {}
    if not fasta.exists():
        print(f"  [warn] FASTA not found at {fasta}; module labels for that species will be sparse")
        return out
    with open(fasta) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            hdr = line[1:].strip()
            sym = _gn_from_header(hdr)
            if not sym:
                continue
            key = hdr.split()[0]
            out[key] = sym
            p = key.split("|")
            if len(p) >= 3:
                out[p[1]] = sym                  # UniProt accession
                out[p[2].split()[0]] = sym       # entry name
    return out


def load_diamond_best(tsv: Path) -> dict[str, str]:
    """query protein -> best human UniProt subject (sp|ACC|ENTRY_HUMAN), keyed with and without version."""
    best: dict[str, tuple[float, str]] = {}
    with open(tsv) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12:
                continue
            try:
                bits = float(c[11])
            except ValueError:
                continue
            if c[0] not in best or bits > best[c[0]][0]:
                best[c[0]] = (bits, c[1])
    out: dict[str, str] = {}
    for q, (_, subj) in best.items():
        out[q] = subj
        out[q.split(".")[0]] = subj
    return out


def load_evo2_traceback(traceback_csv: Path) -> tuple[set[str], dict[str, str]]:
    """Accepted Evo2 additions -> display symbol from the frozen RefSeq+Evo2 traceback."""
    if not traceback_csv.exists():
        raise SystemExit(f"Missing Evo2 traceback: {traceback_csv}")
    df = pd.read_csv(traceback_csv, low_memory=False)
    required = {"origin", "transcript_id", "display_name", "human_symbol"}
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"Evo2 traceback lacks required columns: {sorted(missing)}")
    evo = df[df["origin"].eq("Evo2")].copy()
    accepted_ids = set(evo["transcript_id"].dropna().astype(str))
    symbol_map: dict[str, str] = {}
    for row in evo.itertuples(index=False):
        tid = str(getattr(row, "transcript_id", "") or "")
        if not tid or tid == "nan":
            continue
        human_symbol = str(getattr(row, "human_symbol", "") or "")
        display_name = str(getattr(row, "display_name", "") or "")
        if human_symbol and human_symbol != "nan":
            symbol_map[tid] = human_symbol
        elif display_name and display_name != "nan":
            symbol_map[tid] = display_name
    return accepted_ids, symbol_map


def resolve_symbol(key: str, kind: str,
                   dia: dict, species_gn_maps: dict[str, dict[str, str]],
                   evo2_symbols: dict[str, str]) -> str:
    """Per-species symbol resolution.

    * lamprey_refseq : XP_/NP_ protein -> human UniProt (DIAMOND) -> GN (human FASTA)
    * *_uniprot      : look up the FASTA-derived GN map for that species directly
    * evo2 (lamprey) : accepted frozen traceback additions only
    """
    if kind == "evo2":
        return evo2_symbols.get(key, "")
    if kind == "lamprey_refseq":
        subj = dia.get(key) or dia.get(key.split(".")[0])
        if not subj:
            return ""
        p = subj.split("|")
        if len(p) < 3:
            return ""
        human_map = species_gn_maps.get("human_uniprot", {})
        return human_map.get(p[1]) or human_map.get(p[2].split()[0], "")
    if kind.endswith("_uniprot"):
        m = species_gn_maps.get(kind, {})
        if key in m:
            return m[key]
        p = key.split("|")
        if len(p) >= 3:
            return m.get(p[1]) or m.get(p[2], "")
        return ""
    return ""


def load_species_embeddings(path: Path, kind: str, label: str, cap: int | None,
                            dia: dict, species_gn_maps: dict[str, dict[str, str]],
                            evo2_accepted: set[str], evo2_symbols: dict[str, str],
                            sample_seed: int):
    """Load embeddings, resolve symbols, and prioritize-sample: all curated-module
    keys are kept deterministically; the remainder is filled by random sampling.
    Returns the embedding matrix, key list, and per-key resolved symbol list."""
    d = torch.load(str(path), map_location="cpu", weights_only=False)
    all_keys = list(d.keys())
    if kind == "evo2":
        all_keys = [k for k in all_keys if k in evo2_accepted]
        if not all_keys:
            raise SystemExit(f"No accepted Evo2 IDs from {EVO2_TRACEBACK} found in {path}")
    syms_all = [resolve_symbol(k, kind, dia, species_gn_maps, evo2_symbols) for k in all_keys]
    curated_mask = [str(s).upper() in SYMBOL_TO_MODULE for s in syms_all]
    curated_idx = [i for i, keep in enumerate(curated_mask) if keep]
    curated_idx_set = set(curated_idx)
    other_idx = [i for i in range(len(all_keys)) if i not in curated_idx_set]
    if cap is not None and len(all_keys) > cap:
        rng = np.random.default_rng(sample_seed)
        remaining = max(0, cap - len(curated_idx))
        sampled_other = list(rng.choice(other_idx, size=min(remaining, len(other_idx)), replace=False))
        idx = list(curated_idx) + sampled_other
    else:
        idx = list(range(len(all_keys)))
    keys = [all_keys[i] for i in idx]
    syms = [syms_all[i] for i in idx]
    X = np.stack([np.asarray(d[k]) for k in keys]).astype(np.float32)
    df = pd.DataFrame({"key": keys, "species": label, "kind": kind, "symbol": syms})
    return X, df


def main():
    print(f"loading symbol maps ...")
    dia = load_diamond_best(DIAMOND)
    evo2_accepted, evo2_symbols = load_evo2_traceback(EVO2_TRACEBACK)
    species_gn_maps = {
        "human_uniprot":     load_uniprot_gn_map(HUMAN_FASTA),
        "zebrafish_uniprot": load_uniprot_gn_map(ZFISH_FASTA),
        "shark_uniprot":     load_uniprot_gn_map(SHARK_FASTA),
        "octopus_uniprot":   load_uniprot_gn_map(OCT_FASTA),
    }
    print(f"  DIAMOND queries: {len(dia):,}")
    print(f"  accepted Evo2 additions: {len(evo2_accepted):,}")
    for k, m in species_gn_maps.items():
        print(f"  {k}: {len(m):,} GN entries")

    Xs, dfs = [], []
    for sp_idx, (label, path, kind) in enumerate(SPECIES):
        if not Path(path).exists():
            print(f"  [skip] {label}: {path} not found")
            continue
        print(f"loading {label} ({path.name}) ...")
        X, df = load_species_embeddings(path, kind, label, SAMPLES_PER_SPECIES,
                                        dia, species_gn_maps,
                                        evo2_accepted, evo2_symbols,
                                        sample_seed=SEED + sp_idx + 1)
        n_cur = (df["symbol"].astype(str).str.upper().isin(SYMBOL_TO_MODULE)).sum()
        print(f"  -> {X.shape[0]:,} proteins ({n_cur} curated-module keys kept)")
        Xs.append(X); dfs.append(df)

    X = np.concatenate(Xs, axis=0)
    meta = pd.concat(dfs, ignore_index=True)
    meta["module"] = meta["symbol"].apply(module_of)
    print(f"\ncombined matrix: {X.shape}")
    print(f"  symbols resolved: {(meta['symbol']!='').sum():,} / {len(meta):,}")
    print(f"  module counts: {meta['module'].value_counts().to_dict()}")

    # Cosine-friendly projection for protein embeddings:
    # L2-normalize -> PCA -> UMAP(metric=cosine)
    n_components = max(2, min(PCA_COMPONENTS, X.shape[0] - 1, X.shape[1]))
    print(f"running L2 normalize + PCA({n_components}) + UMAP({UMAP_PARAMS}) ...")
    Xn = normalize(X, norm="l2")
    Xp = PCA(n_components=n_components, random_state=SEED).fit_transform(Xn)
    Z = umap.UMAP(**UMAP_PARAMS).fit_transform(Xp)
    meta["UMAP1"] = Z[:, 0]
    meta["UMAP2"] = Z[:, 1]
    meta.to_csv(OUT_CSV, index=False)
    print(f"[OK] coords -> {OUT_CSV}")

    # ---- plot: (A) species, (B) module ----
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.4))

    # (A) species
    ax = axes[0]
    sp_order = [s for s in SPECIES_COLORS if s in set(meta["species"])]
    for s in sp_order:
        m = (meta["species"] == s).values
        ax.scatter(Z[m, 0], Z[m, 1], s=3.2, alpha=0.66, c=SPECIES_COLORS[s], label=s, linewidths=0)
    ax.set_title("(A) ESM-2 embedding UMAP — by species", fontweight="bold", loc="left")
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.legend(markerscale=4, frameon=False, fontsize=8, loc="best")
    for sp in ax.spines.values():
        sp.set_visible(False)

    # (B) module — plot Unlabeled in grey first as backdrop, then curated on top
    ax = axes[1]
    bg = (meta["module"] == "Unlabeled").values
    ax.scatter(Z[bg, 0], Z[bg, 1], s=1.9, alpha=0.32, c=MODULE_COLORS["Unlabeled"],
               label=f"Unlabeled ({bg.sum():,})", linewidths=0)
    for mod, color in MODULE_COLORS.items():
        if mod == "Unlabeled":
            continue
        m = (meta["module"] == mod).values
        if m.sum() == 0:
            continue
        ax.scatter(Z[m, 0], Z[m, 1], s=16, alpha=0.95, c=color,
                   label=f"{mod} ({m.sum():,})", linewidths=0.3, edgecolors="white")
    ax.set_title("(B) Same UMAP — by curated gene-module family", fontweight="bold", loc="left")
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    ax.legend(markerscale=2.5, frameon=False, fontsize=8, loc="best")
    for sp in ax.spines.values():
        sp.set_visible(False)

    fig.tight_layout()
    fig.savefig(OUT_FIG, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] figure -> {OUT_FIG}")


if __name__ == "__main__":
    main()
