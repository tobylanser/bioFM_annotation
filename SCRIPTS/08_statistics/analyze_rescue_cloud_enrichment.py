#!/usr/bin/env python3
import os
import sys
import pandas as pd
import scipy.stats as stats

from pathlib import Path

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME

CLASSIFICATION_CSV = PROJECT_HOME / "RESULTS" / "tables" / "full_rescue_space_classification.csv"
OUTPUT_CSV = PROJECT_HOME / "RESULTS" / "statistics" / "rescue_cloud_enrichment.csv"


def main():
    os.makedirs(OUTPUT_CSV.parent, exist_ok=True)
    df = pd.read_csv(CLASSIFICATION_CSV)
    df["is_full_rescue"] = df["rescue_class"].isin(["Twilight-zone rescue", "Alignment-dark rescue"])
    total_rescue = int(df["is_full_rescue"].sum())
    total_non = len(df) - total_rescue

    families = {
        "Fox transcription factors": lambda x: str(x).upper().startswith("FOX"),
        "Sox transcription factors": lambda x: str(x).upper().startswith("SOX"),
        "Hox transcription factors": lambda x: str(x).upper().startswith("HOX"),
        "Interleukins": lambda x: str(x).upper().startswith("IL") and not str(x).upper().startswith("ILK"),
        "Toll-like receptors": lambda x: str(x).upper().startswith("TLR"),
        "CD markers": lambda x: str(x).upper().startswith("CD") and any(c.isdigit() for c in str(x)),
    }

    rows = []
    for family, fn in families.items():
        fam = df["final_name"].apply(fn)
        a = int((df["is_full_rescue"] & fam).sum())
        b = int((~df["is_full_rescue"] & fam).sum())
        c = total_rescue - a
        d = total_non - b
        oddsratio, pvalue = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append({
            "Gene_Family": family,
            "Full_Rescue_Count": a,
            "Non_Rescue_Count": b,
            "Expected_In_Full_Rescue": (a + b) * (total_rescue / len(df)),
            "Enrichment_Fold_Change": oddsratio,
            "P_Value": pvalue,
        })

    out = pd.DataFrame(rows)
    out["FDR"] = stats.false_discovery_control(out["P_Value"])
    out["Enrichment_Fold_Change"] = out["Enrichment_Fold_Change"].replace(float("inf"), ">100")
    out.to_csv(OUTPUT_CSV, index=False)
    print(out)
    print(f"Saved enrichment stats to {OUTPUT_CSV}")


if __name__ == "__main__":
    main()
