import os
import sys
import pandas as pd

from pathlib import Path

CONFIG_DIR = Path(__file__).resolve().parents[1] / "configs"
sys.path.insert(0, str(CONFIG_DIR))

from paths import PROJECT_HOME, PROJECT_SCRATCH

SYMBOL_MAP = Path(
    os.environ.get(
        "SYMBOL_MAP",
        str(PROJECT_HOME / "RESULTS" / "tables" / "structural_rescue_symbol_map.csv"),
    )
)
OUTPUT_CSV = PROJECT_HOME / "RESULTS" / "tables" / "supplementary_table3_gene_family_expansion.csv"

def get_gene_count(names, condition):
    return sum(1 for name in names if pd.notna(name) and condition(str(name).upper()))

def main():
    os.makedirs(OUTPUT_CSV.parent, exist_ok=True)

    # Source of truth post-RefSeq switchover: the structural rescue symbol map
    # carries `origin` (Baseline=RefSeq vs Evo2) plus a resolved `human_symbol`
    # for the Evo2 side. The pre-RefSeq ensembl_consensus_annotation.csv and
    # evo2_consensus_annotation.csv are no longer maintained.
    m = pd.read_csv(SYMBOL_MAP, low_memory=False)
    baseline_names = m[m['origin'] == 'Baseline']['display_name'].dropna().tolist()
    evo2_sub = m[m['origin'] == 'Evo2'].copy()
    evo2_sub['family_name'] = evo2_sub['human_symbol'].where(
        evo2_sub['human_symbol'].notna(), evo2_sub['display_name']
    )
    novel_names = evo2_sub['family_name'].dropna().tolist()
    ensembl_names = baseline_names
    combined_names = ensembl_names + novel_names
    
    families = {
        'Complement System (C1-C9, CF, CR)': lambda x: any(x.startswith(p) for p in ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8', 'C9', 'CF', 'COMPLEMENT']),
        'Toll-like Receptors (TLR)': lambda x: 'TLR' in x,
        'Immunoglobulins (IG)': lambda x: x.startswith('IG') and not x.startswith('IGF'),
        'Interleukins (IL) & Receptors': lambda x: (x.startswith('IL') and not x.startswith('ILK')) or 'INTERLEUKIN' in x,
        'Chemokines (CXC, CC)': lambda x: x.startswith('CXC') or x.startswith('CC') or x.startswith('CCL') or x.startswith('CX3C') or 'CHEMOKINE' in x,
        'Kinases (JAK, STAT, MAPK)': lambda x: 'JAK' in x or 'STAT' in x or 'MAPK' in x,
        'Interferon & Effectors (IFN, IFI)': lambda x: x.startswith('IFN') or x.startswith('IFI') or x.startswith('IRF')
    }
    
    results = []
    
    for family_name, condition in families.items():
        base_count = get_gene_count(ensembl_names, condition)
        novel_count = get_gene_count(novel_names, condition)
        combined_count = base_count + novel_count
        
        results.append({
            'Gene_Family': family_name,
            'Ensembl_Baseline_Count': base_count,
            'Evo2_Novel_Rescued': novel_count,
            'Combined_Total_Count': combined_count,
            'Fold_Increase': f"{combined_count / max(1, base_count):.2f}x" if base_count > 0 else f"{combined_count}.00x"
        })
        
    df_results = pd.DataFrame(results)
    df_results.to_csv(OUTPUT_CSV, index=False)
    
    print("\nGene Family Expansion Analysis:")
    print(df_results.to_string(index=False))
    print(f"\nSaved to {OUTPUT_CSV}")

if __name__ == "__main__":
    main()
