#!/usr/bin/env python3
"""
B2 input preparation — jackhmmer full-scale sweep.

Builds the ≥100 aa floored B2 population:
  Evo2 (7,033): all ≥100 aa Evo2 rescue loci (pre-registered floor set, including hubs)
  RefSeq dark (4,363): all Alignment-dark Baseline loci from classification table

Also builds the multi-species jackhmmer search DB:
  human + zebrafish + elephant_shark + octopus ≈ 250k sequences
  Jackhmmer iterates against this diverse DB to build a sensitive profile,
  then recall is scored as human-only hits (_HUMAN accessions in tblout).
  This separates profile power (multi-species) from recall axis (human-only),
  fixing the weakness of human-only search where jackhmmer ≈ DIAMOND for
  divergent queries below the first-pass threshold.

Outputs (under OUT_ROOT):
  b2_evo2.fasta          — 7,033 Evo2 protein sequences
  b2_refseq_dark.fasta   — 4,363 RefSeq dark protein sequences
  b2_hub_evo2.faa        — 394 hub Evo2 sequences (for TEsorter extension)
  b2_refseq_dark.faa     — same as b2_refseq_dark.fasta (TEsorter input)
  batches/b2_{NNN}.fasta — per-task FASTA (BATCH_SIZE sequences each)
  b2_gene_index.tsv      — gene_id, annotation_source, length_aa, batch_id, is_hub
  b2_jackhmmer_db.fasta  — multi-species DB for profile building (symlink if already exists)

Usage:
  python3 SCRIPTS/analysis/b2_prepare_inputs.py [--out-root DIR] [--batch-size INT]
"""

import argparse
from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

BATCH_SIZE_DEFAULT = 20

# Multi-species jackhmmer DB: profile built across diverse vertebrate + invertebrate
# proteomes; recall scored as human-only hits (_HUMAN accessions in tblout).
#
# DB composition rationale (lineage coverage for lamprey→human bridging):
#   Query organism: sea lamprey (Petromyzon marinus) — jawless vertebrate (cyclostome),
#     the most basal extant vertebrate. Diverged from jawed vertebrates ~500 Mya.
#
#   Human (Homo sapiens, UP000005640, ~83k seqs):
#     Target recall axis. Mammal. Remote from lamprey but the biologically relevant endpoint.
#
#   Zebrafish (Danio rerio, UP000000437, ~87k seqs):
#     Ray-finned fish (Actinopterygii). Key chordate intermediate — jawed vertebrate, ~400 Mya
#     from lamprey. Largest bridging proteome; most likely to carry the intermediate-divergence
#     sequences that let jackhmmer build a profile connecting lamprey → fish → mammal.
#
#   Elephant shark (Callorhinchus milii, UP000314986, ~49k seqs):
#     Cartilaginous fish (Chondrichthyes). Jawed vertebrate, diverged ~450 Mya from lamprey.
#     Slower-evolving than teleosts — retains ancient gene complement. Second bridging layer
#     between the jawless/jawed split and the bony vertebrate radiation.
#
#   Octopus (Octopus sinensis, UP000515154, ~30k seqs):
#     Invertebrate mollusc. Not a chordate, but adds deep-time HMM column diversity for
#     conserved protein families (e.g., signaling domains, metabolic enzymes) that predate
#     the vertebrate split. Does not contribute to chordate-specific bridging.
#
#   What is absent — query-side gap (not target-side):
#     The gap that matters is NOT intermediate chordates between lamprey and human.
#     Amphioxus (Branchiostoma) and tunicates (Ciona) are *more basal* than lamprey —
#     they sit on the far side of the query, adding outgroup diversity like octopus does,
#     not bridging toward human. Their absence does not reduce jackhmmer's sensitivity
#     for lamprey→human detection.
#
#     The real absent sequences are near-lamprey: hagfish (Eptatretus burgeri, ~24k seqs,
#     UP000494871) and other cyclostome species (Lethenteron, Arctic lamprey). These
#     would provide the within-cyclostome diversity needed to seed an iterated profile
#     for the most divergent lamprey loci. Without them, jackhmmer round 1 may return
#     no hit for divergent queries, and if round 1 is empty the profile step never runs —
#     the locus lands in state 3 not because no homolog exists, but because the single
#     query wasn't close enough to any DB sequence to initiate iteration. This is the
#     correct framing of state 3; see b2_collate_jackhmmer.py.
#
#     UniRef50/90 and NCBI NR confirmed absent on this cluster (searched 2026-06-12).
#     DB is the best assembled from available proteomes; limitation is noted.
#
#   Conditional upgrade — hagfish (Eptatretus burgeri, UP000494871):
#     If B2 returns a HIGH state-3 rate in the non-hub non-TE stratum, download
#     UP000494871 and uncomment the hagfish entry below, then rerun b2_prepare_inputs.py
#     (it skips the DB build if already >1MB, so delete b2_jackhmmer_db.fasta first)
#     and resubmit the array. Decision rule:
#       state-3 shrinks  → some fraction was under-detection from missing near-lamprey seed
#       state-3 holds    → darkness surviving the closest available cyclostome seed
#     Either outcome resolves the indistinguishability; no rerun needed if state 3 is LOW.
#     Caveat: hagfish proteomes assemble poorly; UP000494871 is likely incomplete (~24k seqs
#     expected). Expect a partial fix only — partial near-lamprey seed still beats none.
#     Download: wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/
#               knowledgebase/reference_proteomes/Eukaryota/UP000494871/
#               UP000494871_7756.fasta.gz
#
#   Counts (run 2026-06-12): human=83,526 / zebrafish=86,691 /
#     elephant_shark=49,246 / octopus=30,332 = 249,795 total, 190 MB.
SPECIES_FASTAS = [
    Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/human_reference/human_proteome.fasta"),
    Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/esm2_results/new_species/zebrafish_UP000000437.fasta"),
    Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/esm2_results/new_species/elephant_shark_UP000314986.fasta"),
    Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/esm2_results/new_species/octopus_sinensis_UP000515154.fasta"),
    # CONDITIONAL: uncomment if B2 state-3 rate is HIGH — see note above
    # Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2/hagfish_UP000494871.fasta"),
]

ORF_TABLE   = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/evo2_orf_quality_metrics.tsv")
RBH_TABLE   = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/rescue_rbh_check.tsv")
CLASS_TABLE = Path("/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation/RESULTS/tables/full_rescue_space_classification.csv")
EVO2_FASTA  = Path("/dartfs-hpc/scratch/f007z2t/lamprey_annotation/functional_annotation/evo2_refresh_refseq_20260323/evo2_novel_proteins.fa")
REFSEQ_FASTA = Path("/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/refseq/GCF_048934315.1_RS_2025_08/refseq_proteins.fa")
OUT_ROOT_DEFAULT = "/dartfs-hpc/scratch/f007z2t/lamprey_annotation/jackhmmer_b2"


def build_jackhmmer_db(out_root: Path) -> Path:
    """
    Concatenate SPECIES_FASTAS into a single multi-species jackhmmer DB.
    Skipped if the file already exists and is non-empty.
    Returns the path to the DB file.
    """
    db_path = out_root / "b2_jackhmmer_db.fasta"
    if db_path.exists() and db_path.stat().st_size > 1_000_000:
        print(f"  Multi-species DB already exists ({db_path.stat().st_size // 1_000_000} MB), skipping build")
        return db_path

    print(f"  Building multi-species jackhmmer DB: {db_path}")
    n_total = 0
    with open(db_path, "w") as out_fh:
        for fa in SPECIES_FASTAS:
            if not fa.exists():
                print(f"  WARNING: species FASTA not found: {fa}")
                continue
            n = 0
            for rec in SeqIO.parse(fa, "fasta"):
                out_fh.write(f">{rec.id} {rec.description}\n{str(rec.seq)}\n")
                n += 1
            print(f"    {fa.name}: {n:,} sequences")
            n_total += n
    print(f"  Total DB sequences: {n_total:,}")
    return db_path


def load_evo2_floor():
    orf = pd.read_csv(ORF_TABLE, sep="\t")
    rbh = pd.read_csv(RBH_TABLE, sep="\t")
    merged = rbh.merge(orf[["gene_id", "length_aa"]], on="gene_id", how="inner")
    floor = merged[merged["length_aa"] >= 100].copy()
    print(f"  Evo2 >=100 aa (floor set, pre-registered S-bin base): {len(floor)}")
    print(f"    Hubs: {floor['is_hub'].sum()} | Non-hub: {(~floor['is_hub']).sum()}")
    return floor[["gene_id", "length_aa", "is_hub"]]


def load_refseq_dark():
    cls = pd.read_csv(CLASS_TABLE)
    dark = cls[(cls["annotation_source"] == "Baseline") & (cls["rescue_class"] == "Alignment-dark rescue")].copy()
    print(f"  RefSeq Alignment-dark rescue: {len(dark)}")
    return dark[["gene_id"]].copy()


def index_fasta(fasta_path: Path) -> dict:
    print(f"  Indexing {fasta_path.name} ...")
    return SeqIO.to_dict(SeqIO.parse(fasta_path, "fasta"))


def refseq_lookup(gid: str, refseq_idx: dict):
    rec = refseq_idx.get(gid)
    if rec is None:
        rec = refseq_idx.get(gid + ".1")
    if rec is None:
        base = gid.split(".")[0]
        matches = [k for k in refseq_idx if k.startswith(base)]
        rec = refseq_idx.get(matches[0]) if matches else None
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-root", default=OUT_ROOT_DEFAULT)
    ap.add_argument("--batch-size", type=int, default=BATCH_SIZE_DEFAULT)
    args = ap.parse_args()

    out_root  = Path(args.out_root)
    batches_d = out_root / "batches"
    out_root.mkdir(parents=True, exist_ok=True)
    batches_d.mkdir(parents=True, exist_ok=True)

    print("\n=== Building multi-species jackhmmer DB ===")
    db_path = build_jackhmmer_db(out_root)

    print("\n=== Loading tables ===")
    evo2_df    = load_evo2_floor()
    refseq_df  = load_refseq_dark()

    print("\n=== Indexing FASTAs ===")
    evo2_idx   = index_fasta(EVO2_FASTA)
    refseq_idx = index_fasta(REFSEQ_FASTA)

    # ── Evo2 sequences ──────────────────────────────────────────────────────────
    print("\n=== Building Evo2 sequences ===")
    evo2_rows, evo2_recs = [], []
    hub_recs = []
    missing = 0
    for _, row in evo2_df.iterrows():
        gid = row["gene_id"]
        rec = evo2_idx.get(gid)
        if rec is None:
            missing += 1
            continue
        clean = SeqRecord(Seq(str(rec.seq)), id=gid, description="")
        evo2_recs.append(clean)
        evo2_rows.append({"gene_id": gid, "annotation_source": "Evo2",
                          "length_aa": row["length_aa"], "is_hub": row["is_hub"]})
        if row["is_hub"]:
            hub_recs.append(clean)
    if missing:
        print(f"  WARNING: {missing} Evo2 gene_ids not found in FASTA (skipped)")
    print(f"  Evo2 sequences written: {len(evo2_recs)} (hub: {len(hub_recs)})")
    SeqIO.write(evo2_recs, out_root / "b2_evo2.fasta", "fasta")
    SeqIO.write(hub_recs,  out_root / "b2_hub_evo2.faa", "fasta")

    # ── RefSeq dark sequences ────────────────────────────────────────────────────
    print("\n=== Building RefSeq dark sequences ===")
    refseq_rows, refseq_recs = [], []
    missing_r = 0
    for _, row in refseq_df.iterrows():
        gid = row["gene_id"]
        rec = refseq_lookup(gid, refseq_idx)
        if rec is None:
            missing_r += 1
            continue
        clean = SeqRecord(Seq(str(rec.seq)), id=rec.id, description="")
        refseq_recs.append(clean)
        refseq_rows.append({"gene_id": rec.id, "annotation_source": "Baseline",
                            "length_aa": len(rec.seq), "is_hub": False})
    if missing_r:
        print(f"  WARNING: {missing_r} RefSeq gene_ids not found in FASTA (skipped)")
    print(f"  RefSeq dark sequences written: {len(refseq_recs)}")
    SeqIO.write(refseq_recs, out_root / "b2_refseq_dark.fasta", "fasta")
    SeqIO.write(refseq_recs, out_root / "b2_refseq_dark.faa", "fasta")

    # ── Gene index ───────────────────────────────────────────────────────────────
    all_rows = evo2_rows + refseq_rows
    all_recs = evo2_recs + refseq_recs
    total = len(all_rows)

    batch_ids = []
    n_batches = 0
    for batch_id, start in enumerate(range(0, total, args.batch_size), start=1):
        chunk_recs = all_recs[start: start + args.batch_size]
        chunk_rows = all_rows[start: start + args.batch_size]
        out_fa = batches_d / f"b2_{batch_id:04d}.fasta"
        SeqIO.write(chunk_recs, out_fa, "fasta")
        batch_ids.extend([batch_id] * len(chunk_rows))
        n_batches = batch_id

    index_df = pd.DataFrame(all_rows)
    index_df["batch_id"] = batch_ids
    index_df.to_csv(out_root / "b2_gene_index.tsv", sep="\t", index=False)

    print(f"\n=== Summary ===")
    print(f"  Total sequences:  {total} (Evo2={len(evo2_rows)}, RefSeq={len(refseq_rows)})")
    print(f"  Batches:          {n_batches} (batch_size={args.batch_size})")
    print(f"  Output root:      {out_root}")
    print(f"  Jackhmmer DB:     {db_path}  ({db_path.stat().st_size // 1_000_000} MB)")
    print(f"  DB species:       human + zebrafish + elephant_shark + octopus (~250k seqs)")
    print(f"  Recall scoring:   human-only hits (_HUMAN accessions in tblout)")
    print(f"\nSubmit with:")
    print(f"  sbatch --array=1-{n_batches} SCRIPTS/launchers/submit_b2_jackhmmer.sh")


if __name__ == "__main__":
    main()
