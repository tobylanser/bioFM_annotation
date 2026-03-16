
import pandas as pd
import numpy as np
import re
import scanpy as sc
from scipy import sparse

def collapse_gene_counts(adata):
    """
    Collapse gene counts by summing duplicates (e.g., 'Gene-1', 'Gene-2' -> 'Gene').
    Handles Scanpy's make_unique() suffixes.
    """
    print("--- Collapsing redundant gene names ---")
    
    # 1. Identify base names
    def get_base_name(name):
        # Matches patterns like "-1", "-12", but NOT "HLA-A" (unless it ends in digit?)
        # Scanpy appends "-1", "-2" etc.
        # We assume any hyphen-digit suffix is a Scanpy duplicate artifact 
        # OR a result of step37 naming collision.
        # Regex: remove "-<digits>" at end of string
        return re.sub(r'-\d+$', '', name)

    # Apply to existing var_names
    original_names = adata.var_names.tolist()
    base_names = [get_base_name(x) for x in original_names]
    
    adata.var['base_name'] = base_names
    
    # Check redundancy
    n_original = len(original_names)
    n_unique = len(set(base_names))
    
    if n_original == n_unique:
        print("No redundant names found. Returning original adata.")
        return adata
        
    print(f"Collapsing {n_original} features -> {n_unique} unique genes.")
    
    # 2. Sum counts
    # Strategy: GroupBy on Transpose (Genes x Cells)
    # This is memory intensive for dense, but valid for sparse
    
    # Convert ADATA to DF (Genes x Cells) to use GroupBy
    # Transpose X so rows are genes
    X_T = adata.X.T
    
    if sparse.issparse(X_T):
        # Use simple summation via matrix multiplication?
        # Or just convert to dense if size permits?
        # For 30k genes x 30k cells, dense is huge.
        # Optimization: Create a summing matrix M (n_unique x n_original)
        # where M[i, j] = 1 if original_j maps to unique_i
        
        print("Using sparse aggregation...")
        # Map base names to integer indices
        base_name_series = pd.Series(base_names)
        unique_base_names = sorted(list(set(base_names)))
        name_to_idx = {name: i for i, name in enumerate(unique_base_names)}
        
        # Cols (original genes) -> Rows (new genes)
        # We want New = M * Old (where Old is Genes x Cells? No, X is Cells x Genes)
        # We want New_X (Cells x NewGenes) = Old_X (Cells x OldGenes) * M_T (OldGenes x NewGenes)
        
        # Build M_T (OldGenes x NewGenes)
        # Row j has 1 at col i if OldGene_j maps to NewGene_i
        
        row_indices = [] # Old gene index
        col_indices = [] # New gene index
        data = []
        
        for old_idx, b_name in enumerate(base_names):
            new_idx = name_to_idx[b_name]
            row_indices.append(old_idx)
            col_indices.append(new_idx)
            data.append(1)
            
        M_T = sparse.csr_matrix((data, (row_indices, col_indices)), 
                               shape=(n_original, n_unique))
                               
        # Multiply: (Cells x Old) * (Old x New) = (Cells x New)
        new_X = adata.X @ M_T
        
        # Create new AnnData
        new_var = pd.DataFrame(index=unique_base_names)
        # Copy overlapping metadata if possible (e.g. means, etc. likely invalid after sum)
        # We just keep indices
        
        new_adata = sc.AnnData(X=new_X, obs=adata.obs.copy(), var=new_var)
        
        # Return
        return new_adata
        
    else:
        # Dense fallback (smaller data)
        print("Using dense aggregation...")
        df = pd.DataFrame(adata.X, index=adata.obs_names, columns=adata.var_names)
        # Transpose to group by gene? No, group by columns
        # Sum columns with same base_name
        df.columns = base_names
        df_summed = df.groupby(level=0, axis=1).sum()
        
        new_adata = sc.AnnData(df_summed, obs=adata.obs.copy())
        return new_adata
