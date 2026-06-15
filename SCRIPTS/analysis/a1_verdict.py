#!/usr/bin/env python3
"""
A1 TM-score calibration — pre-registered verdict script.

PRE-REGISTRATION DATE: 2026-06-10 (written and committed BEFORE A1 results exist).
DO NOT modify the PRE-REGISTERED CONSTANTS block after A1 output is generated.
Any post-hoc threshold change must be logged with a reason in the CHANGE LOG.

Decision statistic: fraction of Q4 (top-S-quartile) rescue loci with TM ≥ 0.5,
its margin over the shuffled negative-control rate, and s_gradient (high-half vs
low-half TM-pass rate) — evaluated against pre-registered numeric cutoffs.

Input TSV (produced by the A1 ESMFold + TM-align pipeline):
    columns: gene_id, group, s_score, tm_score[, plddt]
    group ∈ {"rescue", "shuffled", "diamond_pos"}
    - rescue: ≥100 aa non-hub Evo2 rescue loci (6,639 non-hub set; 7,033 includes hubs)
    - shuffled: composition-preserving shuffles of the same rescue loci, same
                human reference structure — the negative control
    - diamond_pos: DIAMOND-confident alignment-supported loci, ≥100 aa — the
                   positive ceiling. Draw from low-%id confirmed hits, then verify
                   that the pLDDT and length distributions overlap the rescue set
                   before queuing (see checklist A1 positive control construction
                   note). f_ceiling is an optimistic bound by construction: any
                   DIAMOND-confirmed locus is less divergent than DIAMOND-dark
                   rescue loci. frac_plddt_pass (rescue) is the primary reliability
                   signal; ceiling_margin is supporting.
    The optional 'plddt' column (mean per-residue ESMFold pLDDT for each model)
    triggers pre-registered pLDDT filtering (pLDDT >= PLDDT_FLOOR) before computing
    TM-pass rates. Rows below the floor are excluded from all f-rate statistics;
    frac_plddt_pass is reported as a diagnostic.

Output: human-readable verdict report + one-line verdict token written to stdout.
Usage: python3 a1_verdict.py a1_tmscore_calibration.tsv [--out a1_verdict_report.txt]
"""

import sys, argparse
import numpy as np
import pandas as pd

# =============================================================================
# PRE-REGISTERED CONSTANTS — locked 2026-06-10; do not change post-data
# =============================================================================

# Structural similarity gate (same threshold used throughout for Foldseek)
TM_THRESHOLD = 0.5

# S-bin boundaries (equal-N quartiles from the full ≥100 aa rescue set, n=7,033)
# Source: RESULTS/tables/rescue_rbh_check.tsv merged with evo2_orf_quality_metrics.tsv
# Computed 2026-06-10 from the unfloored rescue S-distribution, ≥100 aa subset
S_Q1_Q2 = 0.9797   # 25th-percentile boundary
S_Q2_Q3 = 0.9831   # 50th-percentile boundary
S_Q3_Q4 = 0.9876   # 75th-percentile boundary

# Branch decision cutoffs
F_TOP_HIGH      = 0.50   # f_Q4 threshold for Branches 1 & 4 (structural signal present)
MARGIN_HIGH     = 0.25   # margin (f_Q4 - f_shuffled) threshold for Branches 1 & 4
S_GRAD_DISC     = 0.10   # s_gradient threshold separating Branch 1 from Branch 4
F_TOP_PARTIAL   = 0.20   # f_Q4 threshold for Branch 2 (partial TM)
MARGIN_PARTIAL  = 0.10   # margin threshold for Branch 2

# Positive control gate: DIAMOND ceiling must exceed shuffled floor by this margin.
# If not, ESMFold cannot fold these proteins reliably and no branch verdict is trusted.
CEILING_MIN_MARGIN = 0.30

# ESMFold model quality gate: mean pLDDT floor for TM-align reliability.
# TM-align between a reference crystal structure and a low-confidence fold prediction
# is noise; condition all f-rate computation on this floor when pLDDT data are present.
PLDDT_FLOOR = 70

# Minimum-n guard: any group below this size (post-pLDDT) yields an unreliable f rate.
# pLDDT filtering can disproportionately thin Q4 (S is length- not quality-driven per A3),
# so this is a hard gate, not a warning.  Set while pre-data.
N_MIN = 50

# =============================================================================
# CHANGE LOG — append below if any constant is modified after 2026-06-10
# =============================================================================
# (none)


def bin_label(s: float) -> int:
    """Return Q1/Q2/Q3/Q4 bin index (1-4), or -1 for NaN s_score (excluded from bins)."""
    if pd.isna(s):  return -1
    if s <= S_Q1_Q2: return 1
    if s <= S_Q2_Q3: return 2
    if s <= S_Q3_Q4: return 3
    return 4


def tm_pass_rate(sub: pd.DataFrame) -> float:
    if len(sub) == 0:
        return float("nan")
    return float((sub["tm_score"] >= TM_THRESHOLD).mean())


def compute_verdict(df: pd.DataFrame) -> dict:
    """
    Core computation. Returns a dict with all statistics and the branch verdict.

    Waterfall — evaluated in sequence, first match wins:
      INDETERMINATE_INSUFFICIENT_DATA              (any group below N_MIN post-pLDDT)
      INDETERMINATE_EMPTY_TOP_BIN                  (Q4 empty after filtering)
      INDETERMINATE_NO_SHUFFLED_CONTROL            (shuffled absent)
      INDETERMINATE_NO_POSITIVE_CONTROL            (diamond_pos absent)
      INDETERMINATE_UNRELIABLE_STRUCTURE_PREDICTOR (ceiling gate fails)
      BRANCH_1 (fold-level)
      BRANCH_4 (structural real, S flat)
      BRANCH_2 (partial TM)
      BRANCH_3 (not structural — only reachable after ceiling gate clears)

    B2's gate is a SUPERSET of B1/B4 (f_top≥0.20 AND margin≥0.10 is satisfied by
    anything with f_top≥0.50 AND margin≥0.25), so B1/B4 evaluate before B2.
    """
    rescue   = df[df["group"] == "rescue"].copy()
    shuffled = df[df["group"] == "shuffled"].copy()
    diamond  = df[df["group"] == "diamond_pos"].copy()

    if "s_score" not in rescue.columns or rescue["s_score"].isna().all():
        raise ValueError("rescue rows must have s_score values")

    # ---- Optional pLDDT filtering ----
    # TM-align between a reference structure and a low-confidence ESMFold model is
    # noise.  If 'plddt' column is present, filter all three groups to pLDDT >=
    # PLDDT_FLOOR before any f-rate computation.  frac_plddt_pass < 0.50 means TM
    # estimates are unreliable for the majority of rescue models.
    has_plddt = "plddt" in df.columns
    if has_plddt:
        n_rescue_before         = len(rescue)
        rescue                  = rescue[rescue["plddt"]     >= PLDDT_FLOOR].copy()
        shuffled                = shuffled[shuffled["plddt"] >= PLDDT_FLOOR].copy()
        diamond                 = diamond[diamond["plddt"]   >= PLDDT_FLOOR].copy()
        frac_plddt_pass         = len(rescue) / n_rescue_before if n_rescue_before > 0 else float("nan")
        n_rescue_plddt_filtered = n_rescue_before - len(rescue)
    else:
        frac_plddt_pass         = float("nan")
        n_rescue_plddt_filtered = 0

    n_shuffled_post = len(shuffled)
    n_diamond_post  = len(diamond)

    # Bin rescue loci; bin_label returns -1 for NaN s_score — exclude from bins
    rescue["s_bin"] = rescue["s_score"].apply(bin_label)
    rescue_valid    = rescue[rescue["s_bin"] != -1]
    n_nan_s         = int((rescue["s_bin"] == -1).sum())
    bins = {i: rescue_valid[rescue_valid["s_bin"] == i] for i in range(1, 5)}

    f_q1 = tm_pass_rate(bins[1])
    f_q2 = tm_pass_rate(bins[2])
    f_q3 = tm_pass_rate(bins[3])
    f_q4 = tm_pass_rate(bins[4])

    f_floor   = tm_pass_rate(shuffled)
    f_ceiling = tm_pass_rate(diamond)

    f_top  = f_q4
    margin = f_top - f_floor if not np.isnan(f_floor) else float("nan")

    # s_gradient: high half (Q3+Q4) minus low half (Q1+Q2), robust to one bad bin.
    # NOTE: s_gradient >= 0.10 is a steep bar — the full rescue S range spans only
    # ~0.02 S-units (0.9766–1.000, inter-quartile ~0.008).  Branch 4 (structural
    # real, S flat) is the more probable win outcome.  Do not second-guess it.
    # NaN-safe mean avoids RuntimeWarning when a half is entirely empty.
    def _nanmean2(a, b):
        vals = [v for v in (a, b) if not np.isnan(v)]
        return float(np.mean(vals)) if vals else float("nan")

    f_high     = _nanmean2(f_q3, f_q4)
    f_low      = _nanmean2(f_q1, f_q2)
    s_gradient = f_high - f_low if not (np.isnan(f_high) or np.isnan(f_low)) else float("nan")

    # ceiling_margin is NaN if either f_ceiling or f_floor is NaN; those cases are
    # caught by the explicit NaN checks in the waterfall before we reach the gate.
    ceiling_margin = (
        f_ceiling - f_floor
        if not np.isnan(f_ceiling) and not np.isnan(f_floor)
        else float("nan")
    )

    def _fmt(v) -> str:
        return f"{v:.4f}" if not np.isnan(v) else "NaN"

    # ---- Branch evaluation (waterfall — first match wins) ----
    # Each INDETERMINATE token maps to a distinct failure mode so the operator
    # debugs the right thing.  Check order:
    #   1. Absent groups (n=0) — wrong group name / pipeline omission
    #   2. Thin groups (0 < n < N_MIN) — pLDDT filtering / insufficient sample
    #   3. Ceiling gate failure — predictor unreliable at this divergence
    #   4. B1/B4 before B2 (B2 is a superset of B1/B4 conditions)

    # ---- 1. Absent-group checks (n=0 is a different failure from n too small) ----
    if n_shuffled_post == 0:
        branch  = "INDETERMINATE"
        verdict = "INDETERMINATE_NO_SHUFFLED_CONTROL"
        action  = (
            "Shuffled negative control is absent (n=0 after filtering). "
            "Check that shuffled pairs were generated and that 'group' column is set "
            "to 'shuffled'. Re-run A1 with shuffled pairs."
        )
    elif n_diamond_post == 0:
        branch  = "INDETERMINATE"
        verdict = "INDETERMINATE_NO_POSITIVE_CONTROL"
        action  = (
            "DIAMOND positive control is absent (n=0 after filtering). "
            "Check that diamond_pos pairs were generated and that 'group' column is "
            "set to 'diamond_pos'. Re-run A1 with a diamond_pos group, or relax the "
            "pLDDT floor if filtering removed all diamond rows."
        )
    # ---- 2. Minimum-n guard — groups exist but too thin for reliable f rates ----
    elif (thin := [s for s, n in [
            (f"n_q4={len(bins[4])}", len(bins[4])),
            (f"n_shuffled={n_shuffled_post}", n_shuffled_post),
            (f"n_diamond={n_diamond_post}", n_diamond_post),
          ] if n < N_MIN]):
        branch  = "INDETERMINATE"
        verdict = "INDETERMINATE_INSUFFICIENT_DATA"
        action  = (
            f"One or more groups are below N_MIN={N_MIN} (post-pLDDT): "
            f"{'; '.join(t + ' < ' + str(N_MIN) for t in thin)}. "
            "Thin groups produce unreliable f-rate estimates; pLDDT filtering can "
            "disproportionately shrink Q4 (S is length- not quality-driven). "
            "Re-run with a larger sample or relax the pLDDT floor after inspection."
        )
    # ---- Defensive NaN checks (unreachable if N_MIN > 0, kept for edge cases) ----
    elif np.isnan(f_top):
        branch  = "INDETERMINATE"
        verdict = "INDETERMINATE_EMPTY_TOP_BIN"
        action  = (
            "Q4 (top-S-bin) is empty after filtering — f_top is undefined. "
            "Re-run with a relaxed pLDDT floor or verify S-bin assignments."
        )
    # ---- 3. Ceiling gate ----
    elif ceiling_margin < CEILING_MIN_MARGIN:
        branch  = "INDETERMINATE"
        verdict = "INDETERMINATE_UNRELIABLE_STRUCTURE_PREDICTOR"
        action  = (
            f"Positive control (DIAMOND loci, ESMFold→TM pipeline) did not clear the "
            f"pre-registered ceiling margin: ceiling_margin = {_fmt(ceiling_margin)} "
            f"(need >= {CEILING_MIN_MARGIN}; f_ceiling = {_fmt(f_ceiling)}, "
            f"f_floor = {_fmt(f_floor)}). "
            "ESMFold may be unable to fold proteins at this divergence level. "
            "A low f_top here is a verdict on the structure predictor, not the embedding. "
            "Re-run with a validated structure predictor, or revisit positive control "
            "selection, before interpreting any branch verdict."
        )
    elif (f_top >= F_TOP_HIGH
          and margin >= MARGIN_HIGH
          and s_gradient >= S_GRAD_DISC):
        branch  = "BRANCH_1"
        verdict = "FOLD_LEVEL_ASSIGNMENT"
        action  = (
            "Language advances to 'fold-level structural assignment'. "
            "C1 ~20-25% family agreement is supporting evidence, not contradiction: "
            "a fold-level locator crossing gene-family boundaries produces exactly "
            "this combination (high TM, low family-label match). "
            "S8.12: replace 'nearest neighbor in ESM-2 space' with "
            "'fold-level structural assignment'. Rescue count unchanged (7,033)."
        )
    elif (f_top >= F_TOP_HIGH
          and margin >= MARGIN_HIGH
          and (np.isnan(s_gradient) or s_gradient < S_GRAD_DISC)):
        # np.isnan(s_gradient) fires when lower bins are empty (all rescue in Q4) —
        # treat as "not discriminating" rather than "insufficient data," since an
        # all-Q4 rescue set is the clearest possible win.
        branch  = "BRANCH_4"
        verdict = "STRUCTURAL_REAL_S_NOT_DISCRIMINATING"
        action  = (
            "Assignments are structurally real (f_Q4 >= 0.50, margin >= 0.25), "
            "but S does not discriminate within the >=0.9587 range (s_gradient < 0.10 "
            "or undefined due to empty lower bins). "
            "The threshold is all-or-nothing, not graded within the rescue space. "
            "Language advances to 'fold-level structural assignment' with annotation: "
            "'ESM-2 cosine similarity functions as a binary gate at 550 Myr divergence "
            "rather than a graded structural score above the 0.9587 threshold; "
            "the S-bin gradient is below the pre-registered 0.10 discriminator.' "
            "Rescue count unchanged; S-metric recalibration recommended for future work."
        )
    elif f_top >= F_TOP_PARTIAL and margin >= MARGIN_PARTIAL:
        branch  = "BRANCH_2"
        verdict = "PARTIAL_TM_ADD_GATE"
        action  = (
            "Add TM >= 0.5 gate to rescue definition. "
            "Report embedding-only count (7,033) and TM-gated count side by side. "
            "Language: 'TM-supported nearest neighbor in ESM-2 space' for TM-passing loci; "
            "'nearest neighbor in ESM-2 space (TM-score below fold-similarity threshold)' "
            "for the remainder. Headline rescue count revises downward to TM-gated N."
        )
    else:
        branch  = "BRANCH_3"
        verdict = "NOT_STRUCTURAL"
        action  = (
            "Embedding is not a structural locator at 550 Myr divergence. "
            "Low RBH+ (8%) and C1 family-agreement (24%) were accurate. "
            "Do not use fold-family or fold-level language anywhere. "
            "Paper narrows to: decoupling framework + sequence-supported candidates "
            "(CXCL12-like/CXCR5-like, IL4R calibration) + VLR expression result + "
            "cautionary methods result (ESM-2 mean-pool nearest-neighbor assignments "
            "do not correlate with TM-score at 550 Myr divergence). "
            "Breadth claim (7,033 structurally supported loci) does not survive."
        )

    return {
        "branch": branch,
        "verdict": verdict,
        "action": action,
        # Per-bin statistics
        "n_q1": len(bins[1]), "n_q2": len(bins[2]),
        "n_q3": len(bins[3]), "n_q4": len(bins[4]),
        "f_q1": f_q1, "f_q2": f_q2, "f_q3": f_q3, "f_q4": f_q4,
        # Key derived statistics
        "f_top": f_top, "f_floor": f_floor, "f_ceiling": f_ceiling,
        "margin": margin, "s_gradient": s_gradient,
        "f_high_half": f_high, "f_low_half": f_low,
        # Positive control
        "ceiling_margin": ceiling_margin,
        # pLDDT and control-set diagnostics
        "has_plddt": has_plddt,
        "frac_plddt_pass": frac_plddt_pass,
        "n_rescue_plddt_filtered": n_rescue_plddt_filtered,
        "n_shuffled_post_plddt": n_shuffled_post,
        "n_diamond_post_plddt": n_diamond_post,
        # NaN s_score diagnostic
        "n_nan_s": n_nan_s,
        # Pre-registered cutoffs used (for auditability)
        "cutoff_f_top_high": F_TOP_HIGH, "cutoff_margin_high": MARGIN_HIGH,
        "cutoff_s_grad": S_GRAD_DISC, "cutoff_f_top_partial": F_TOP_PARTIAL,
        "cutoff_margin_partial": MARGIN_PARTIAL,
        "cutoff_ceiling_min_margin": CEILING_MIN_MARGIN,
        "cutoff_plddt_floor": PLDDT_FLOOR,
        "cutoff_n_min": N_MIN,
    }


def format_report(stats: dict, input_path: str) -> str:
    def _s(v) -> str:
        return f"{v:.4f}" if not np.isnan(v) else "   NaN"

    lines = [
        "=" * 70,
        "A1 TM-SCORE CALIBRATION — PRE-REGISTERED VERDICT",
        f"Input: {input_path}",
        f"Pre-registration date: 2026-06-10 (before A1 results existed)",
        "=" * 70,
        "",
        f"VERDICT:  {stats['verdict']}",
        f"BRANCH:   {stats['branch']}",
        "",
        "ACTION:",
    ]
    for line in stats["action"].split(". "):
        if line.strip():
            lines.append(f"  {line.strip()}.")
    n_nans = stats.get("n_nan_s", 0)
    lines += [
        "",
        "─" * 70,
        "DECISION STATISTICS (pre-registered cutoffs in brackets):",
        f"  f_Q4 (top-S-bin TM-pass rate):    {_s(stats['f_top'])}  [≥ {F_TOP_HIGH} for B1/B4, ≥ {F_TOP_PARTIAL} for B2]",
        f"  f_floor (shuffled TM-pass rate):   {_s(stats['f_floor'])}",
        f"  margin (f_Q4 - f_floor):           {_s(stats['margin'])}  [≥ {MARGIN_HIGH} for B1/B4, ≥ {MARGIN_PARTIAL} for B2]",
        f"  s_gradient (high-half - low):      {_s(stats['s_gradient'])}  [≥ {S_GRAD_DISC} for B1 vs B4]",
        f"  f_ceiling (DIAMOND positive):      {_s(stats['f_ceiling'])}",
        f"  ceiling_margin (f_ceil - f_floor): {_s(stats['ceiling_margin'])}  [GATE: need ≥ {CEILING_MIN_MARGIN} or INDETERMINATE]",
        f"  n_q4    (post-filter):             {stats['n_q4']:,}  [need ≥ {N_MIN}]",
        f"  n_shuffled (post-filter):          {stats['n_shuffled_post_plddt']:,}  [need ≥ {N_MIN}]",
        f"  n_diamond  (post-filter):          {stats['n_diamond_post_plddt']:,}  [need ≥ {N_MIN}]",
    ]
    if n_nans > 0:
        lines.append(f"  NOTE: {n_nans} rescue loci had NaN s_score and were excluded from S-binning.")
    if stats.get("has_plddt"):
        fp = stats["frac_plddt_pass"]
        nf = stats["n_rescue_plddt_filtered"]
        lines += [
            "",
            f"  pLDDT filter (floor = {PLDDT_FLOOR}): {fp:.1%} rescue models passed",
            f"  {nf:,} rescue loci excluded by pLDDT floor",
        ]
        if not np.isnan(fp) and fp < 0.50:
            lines.append(
                "  WARNING: <50% of rescue models passed pLDDT floor — "
                "TM estimates may be unreliable for the majority of loci."
            )
    else:
        lines.append(
            "  pLDDT column absent — TM-score quality not conditioned on model confidence."
        )
    lines += [
        "",
        "PER-BIN BREAKDOWN (S boundaries: Q1≤0.9797, Q2≤0.9831, Q3≤0.9876, Q4>0.9876):",
        f"  Q1 (n={stats['n_q1']:4d}): f(TM≥0.5) = {_s(stats['f_q1'])}",
        f"  Q2 (n={stats['n_q2']:4d}): f(TM≥0.5) = {_s(stats['f_q2'])}",
        f"  Q3 (n={stats['n_q3']:4d}): f(TM≥0.5) = {_s(stats['f_q3'])}",
        f"  Q4 (n={stats['n_q4']:4d}): f(TM≥0.5) = {_s(stats['f_q4'])}",
        "",
        "BRANCH EVALUATION (waterfall — B1→B4→B2→B3, first match wins):",
        f"  B1 (fold-level):        f_Q4≥{F_TOP_HIGH} AND margin≥{MARGIN_HIGH} AND s_grad≥{S_GRAD_DISC}  → {'MATCH' if stats['branch']=='BRANCH_1' else 'no match'}",
        f"  B4 (structural, S flat): f_Q4≥{F_TOP_HIGH} AND margin≥{MARGIN_HIGH} AND s_grad<{S_GRAD_DISC}  → {'MATCH' if stats['branch']=='BRANCH_4' else 'no match'}",
        f"  B2 (partial TM):         f_Q4≥{F_TOP_PARTIAL} AND margin≥{MARGIN_PARTIAL}                    → {'MATCH' if stats['branch']=='BRANCH_2' else 'no match'}",
        f"  B3 (not structural):     otherwise                                                            → {'MATCH' if stats['branch']=='BRANCH_3' else 'no match'}",
        "=" * 70,
    ]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="A1 pre-registered verdict script")
    parser.add_argument("input_tsv", help="TSV with columns: gene_id, group, s_score, tm_score")
    parser.add_argument("--out", default=None, help="Path to write verdict report (default: stdout)")
    args = parser.parse_args()

    df = pd.read_csv(args.input_tsv, sep="\t")
    required = {"gene_id", "group", "tm_score"}
    missing = required - set(df.columns)
    if missing:
        print(f"ERROR: missing required columns: {missing}", file=sys.stderr)
        sys.exit(1)
    if "s_score" not in df.columns:
        df["s_score"] = float("nan")

    stats = compute_verdict(df)
    report = format_report(stats, args.input_tsv)

    if args.out:
        with open(args.out, "w") as fh:
            fh.write(report + "\n")
        print(f"Verdict: {stats['verdict']}  (Branch: {stats['branch']})")
        print(f"Report written to: {args.out}")
    else:
        print(report)

    # Always emit one-line machine-readable verdict to stdout for pipeline capture
    print(f"\nVERDICT_TOKEN: {stats['branch']}:{stats['verdict']}")


if __name__ == "__main__":
    main()
