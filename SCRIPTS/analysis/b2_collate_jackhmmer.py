#!/usr/bin/env python3
"""
B2 jackhmmer collation — parse tblout results and merge TE status for stratified recall.

Merges:
  - jackhmmer tblout results (B2 full sweep; DB = multi-species human+zebrafish+shark+octopus)
  - TEsorter classifications (rescue_all, hub_evo2, refseq_dark scans)
  - b2_gene_index.tsv (annotation_source, is_hub, length_aa)

Recall definition — HUMAN-ONLY hits:
  jackhmmer searched the multi-species DB for profile-building power. Recall is scored
  strictly as hits with "_HUMAN" in the target accession (UniProt format). This preserves
  the same axis as DIAMOND (human reference), while the multi-species DB gives jackhmmer
  the diversity it needs to build a sensitive profile for divergent queries.

  Two recall columns per locus:
    has_human_hit: any _HUMAN accession in tblout (E ≤ threshold)
    has_nonhuman_hit: any non-human hit but no human hit (DIAMOND-dark but jackhmmer
                      detects a conserved ortholog in fish/shark/octopus — not on the
                      human axis, but informative for how "dark" these loci truly are)

Stratified recall (the thesis-relevant quantity):
  TE recall inflates aggregate numbers; non-TE recall is the load-bearing figure.
  Reported separately for: Evo2-hub-TE, Evo2-hub-nonTE, Evo2-nonhub-TE,
                           Evo2-nonhub-nonTE, RefSeq-TE, RefSeq-nonTE.
"""

from pathlib import Path
import pandas as pd

BASE      = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
B2_ROOT   = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2")
TE_OLD    = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/a1_calibration/te_scan")
TE_B2     = B2_ROOT / "te_scan"
RESULTS   = BASE / "RESULTS/tables"
OUT_TSV   = RESULTS / "b2_jackhmmer_stratified.tsv"
OUT_SUM_TSV = RESULTS / "jackhmmer_full_scale_summary.tsv"
OUT_SUM   = RESULTS / "b2_jackhmmer_summary.txt"
EVALUE_THRESHOLD = 0.01


def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Wilson 95% confidence interval for a binomial proportion."""
    if n == 0:
        return (float("nan"), float("nan"))
    phat = k / n
    denom = 1 + z * z / n
    centre = (phat + z * z / (2 * n)) / denom
    half = z * ((phat * (1 - phat) / n + z * z / (4 * n * n)) ** 0.5) / denom
    return centre - half, centre + half


def parse_tblout(tblout_path: Path) -> list[dict]:
    hits = []
    with open(tblout_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 6:
                continue
            hits.append({
                "target_name":    parts[0],
                "evalue":         float(parts[4]),
                "score":          float(parts[5]),
            })
    return hits


def load_jackhmmer_results(gene_ids: list[str]) -> pd.DataFrame:
    results_dir = B2_ROOT / "results"
    rows = []
    for gid in gene_ids:
        tblout = results_dir / f"{gid}.tblout"
        if not tblout.exists() or tblout.stat().st_size == 0:
            rows.append({"gene_id": gid, "jackhmmer_status": "result_missing",
                         "top_hit": "", "top_evalue": None, "top_score": None,
                         "n_unique_hits": 0, "has_human_hit": False, "has_nonhuman_hit": False})
            continue
        hits = [h for h in parse_tblout(tblout) if h["evalue"] < EVALUE_THRESHOLD]
        human_hits    = [h for h in hits if "_HUMAN" in h["target_name"]]
        nonhuman_hits = [h for h in hits if "_HUMAN" not in h["target_name"]]

        if human_hits:
            top = min(human_hits, key=lambda h: h["evalue"])
            status = "human_hit"
        elif nonhuman_hits:
            top = min(nonhuman_hits, key=lambda h: h["evalue"])
            status = "nonhuman_hit_only"
        elif hits:
            # Should not occur given the above, but guard
            top = min(hits, key=lambda h: h["evalue"])
            status = "hit"
        else:
            top = None
            status = "no_hit"

        rows.append({
            "gene_id":         gid,
            "jackhmmer_status": status,
            "top_hit":         top["target_name"] if top else "",
            "top_evalue":      top["evalue"]      if top else None,
            "top_score":       top["score"]       if top else None,
            "n_unique_hits":   len(set(h["target_name"] for h in hits)),
            "has_human_hit":   bool(human_hits),
            "has_nonhuman_hit": bool(nonhuman_hits) and not bool(human_hits),
        })
    return pd.DataFrame(rows)


def load_te_status() -> pd.DataFrame:
    """Load TEsorter .cls.tsv files from both old and new scans."""
    te_files = {
        "rescue_all": TE_OLD / "rescue_all.cls.tsv",
        "hub_evo2":   TE_B2  / "hub_evo2.cls.tsv",
        "refseq_dark": TE_B2 / "refseq_dark.cls.tsv",
    }
    dfs = []
    for label, p in te_files.items():
        if not p.exists():
            print(f"  WARNING: TEsorter output missing: {p}")
            continue
        df = pd.read_csv(p, sep="\t")
        # TEsorter cls.tsv typically has columns: #ID, Clade, Superfamily, Order, ...
        id_col_candidates = {"#ID", "ID", "#id", "id", "#TE", "TE", "#Name", "Name"}
        matched = [c for c in df.columns if c in id_col_candidates]
        if not matched:
            print(f"  WARNING: unrecognised TEsorter ID column in {p}; columns={list(df.columns)[:5]}")
            continue
        id_col = matched[0]
        df = df.rename(columns={id_col: "gene_id"})
        dfs.append(df[["gene_id"]].assign(te_source=label, is_te=True))
    if not dfs:
        print("  WARNING: No TEsorter outputs found — TE stratification will be absent.")
        return pd.DataFrame(columns=["gene_id", "is_te"])
    te_all = pd.concat(dfs, ignore_index=True)
    te_dedup = te_all.groupby("gene_id").first().reset_index()
    return te_dedup[["gene_id", "is_te"]]


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)

    print("Loading gene index ...")
    index = pd.read_csv(B2_ROOT / "b2_gene_index.tsv", sep="\t")
    print(f"  Total: {len(index)} loci (Evo2={len(index[index['annotation_source']=='Evo2'])}, "
          f"RefSeq={len(index[index['annotation_source']=='Baseline'])})")

    print("Loading jackhmmer results ...")
    jh = load_jackhmmer_results(list(index["gene_id"]))
    print(f"  Completed: {(jh['jackhmmer_status'] != 'result_missing').sum()}/{len(jh)}")

    print("Loading TE status ...")
    te = load_te_status()
    if len(te) > 0:
        n_te = te["is_te"].sum()
        print(f"  TE loci with classification: {n_te}")

    # Merge
    df = index.merge(jh, on="gene_id", how="left")
    if len(te) > 0:
        df = df.merge(te[["gene_id", "is_te"]], on="gene_id", how="left")
        df["is_te"] = df["is_te"].fillna(False).astype(bool)
    else:
        df["is_te"] = False

    df.to_csv(OUT_TSV, sep="\t", index=False)
    print(f"Written: {OUT_TSV}")

    # ── Stratified summary ───────────────────────────────────────────────────────
    lines = [
        "B2 jackhmmer full-scale stratified recall",
        "=" * 60,
        f"DB: multi-species (human+zebrafish+elephant_shark+octopus, ~250k seqs)",
        f"jackhmmer: -N 3 -E 0.01 --noali",
        f"Total loci: {len(df)}",
        "",
    ]

    def recall_block(label, mask):
        sub = df[mask & (df["jackhmmer_status"] != "result_missing")]
        if len(sub) == 0:
            return [f"  {label}: N=0"]
        n_human    = int(sub["has_human_hit"].sum())
        n_nonhuman = int(sub["has_nonhuman_hit"].sum())
        n_dark     = len(sub) - n_human - n_nonhuman
        return [
            f"  {label}  N={len(sub)}",
            f"    human hit (recall):        {n_human}/{len(sub)} = {100*n_human/len(sub):.1f}%",
            f"    non-human only (dark/human): {n_nonhuman}/{len(sub)} = {100*n_nonhuman/len(sub):.1f}%",
            f"    no hit (DIAMOND-dark):     {n_dark}/{len(sub)} = {100*n_dark/len(sub):.1f}%",
        ]

    is_evo2   = df["annotation_source"] == "Evo2"
    is_refseq = df["annotation_source"] == "Baseline"
    is_hub    = df["is_hub"] == True
    is_te     = df["is_te"] == True

    lines.append("Recall by stratum (jackhmmer human-only hit rate, E≤0.01):")
    lines.append("  DB: human+zebrafish+elephant_shark+octopus (~250k seqs, for profile power)")
    lines.append("  Recall axis: _HUMAN accessions only (same axis as DIAMOND)")
    lines.append("")
    strata = [
        ("Overall", pd.Series(True, index=df.index)),
        ("Evo2 (all)", is_evo2),
        ("Evo2 hub", is_evo2 & is_hub),
        ("Evo2 non-hub", is_evo2 & ~is_hub),
        ("Evo2 non-hub TE", is_evo2 & ~is_hub & is_te),
        ("Evo2 non-hub non-TE", is_evo2 & ~is_hub & ~is_te),
        ("RefSeq dark (all)", is_refseq),
        ("RefSeq dark TE", is_refseq & is_te),
        ("RefSeq dark non-TE", is_refseq & ~is_te),
    ]
    summary_rows = []
    for label, mask in strata:
        lines += recall_block(label, mask)
        sub_all = df[mask]
        sub = sub_all[sub_all["jackhmmer_status"] != "result_missing"]
        n_completed = len(sub)
        n_missing = len(sub_all) - n_completed
        n_human = int(sub["has_human_hit"].sum()) if n_completed else 0
        n_nonhuman = int(sub["has_nonhuman_hit"].sum()) if n_completed else 0
        n_nohit = n_completed - n_human - n_nonhuman
        ci_low, ci_high = wilson_ci(n_human, n_completed)
        summary_rows.append({
            "stratum": label,
            "n_total": len(sub_all),
            "n_completed": n_completed,
            "n_missing": n_missing,
            "n_human_hit": n_human,
            "human_hit_fraction": n_human / n_completed if n_completed else float("nan"),
            "human_hit_ci95_low": ci_low,
            "human_hit_ci95_high": ci_high,
            "n_nonhuman_only": n_nonhuman,
            "nonhuman_only_fraction": n_nonhuman / n_completed if n_completed else float("nan"),
            "n_no_hit": n_nohit,
            "no_hit_fraction": n_nohit / n_completed if n_completed else float("nan"),
        })
    pd.DataFrame(summary_rows).to_csv(OUT_SUM_TSV, sep="\t", index=False)
    print(f"Summary TSV written: {OUT_SUM_TSV}")
    lines.append("")
    lines.append("Reading guide — two distinct quantities for the non-hub non-TE stratum:")
    lines.append("")
    lines.append("  STATE 1 (has_human_hit):  jackhmmer found a human homolog DIAMOND missed.")
    lines.append("    This is EROSION of the DIAMOND-dark claim.")
    lines.append("    Low state-1 rate = human assignments were beyond sensitive alignment.")
    lines.append("    Low is the thesis-supporting result.")
    lines.append("")
    lines.append("  STATE 3 (neither):  jackhmmer round 1 returned no seed hit; iterated")
    lines.append("    profile never engaged. Mechanically 'undetectable by jackhmmer against")
    lines.append("    this DB' — a real bound, stronger than DIAMOND-dark — but NOT 'no")
    lines.append("    homolog exists.' A high state-3 rate is the result you want AND exactly")
    lines.append("    the shape DB underpowering produces; the two are indistinguishable inside")
    lines.append("    B2. The relevant absence is near-lamprey sequences (hagfish, other")
    lines.append("    cyclostomes) needed to seed profiles for the most divergent queries.")
    lines.append("    Label: 'undetectable by jackhmmer against the assembled DB.'")
    lines.append("    Do NOT label as 'novel' or 'no homolog anywhere.'")
    lines.append("    Practical call: report as undetermined, same as A1 confident-fold floor.")
    lines.append("    Principled push toward resolution: two levers, one available.")
    lines.append("      HHpred (profile-profile, seeds independently of round-1 hits)")
    lines.append("        — blocked: requires UniRef, absent on this cluster.")
    lines.append("      Hagfish DB addition (UP000494871, Eptatretus burgeri, ~24k seqs)")
    lines.append("        — available: nearest non-lamprey cyclostome, directly addresses")
    lines.append("          the query-side seed gap. Upgrade DB and rerun the array.")
    lines.append("          state-3 shrinks → was under-detection from missing near-lamprey seed")
    lines.append("          state-3 holds  → darkness survives closest available cyclostome seed")
    lines.append("        — CONDITIONAL: only needed if state-3 rate is HIGH here.")
    lines.append("          See SPECIES_FASTAS in b2_prepare_inputs.py (commented entry).")
    lines.append("          Caveat: UP000494871 is likely incomplete (hagfish assembles poorly).")
    lines.append("")
    lines.append("  STATE 2 (has_nonhuman_hit only):  conserved in fish/shark/octopus but not")
    lines.append("    human-alignable at this E-value. Real gene, not novel, not on the thesis")
    lines.append("    axis. Report separately; do not collapse into state 3.")
    lines.append("")
    lines.append("  Hubs (predominantly <50 aa) excluded from A1 structural calibration —")
    lines.append("  report their recall separately; do not fold into the non-hub non-TE figure.")

    summary = "\n".join(lines)
    print("\n" + summary)
    OUT_SUM.write_text(summary + "\n")
    print(f"\nSummary written: {OUT_SUM}")


if __name__ == "__main__":
    main()
