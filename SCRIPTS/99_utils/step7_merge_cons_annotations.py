import pandas as pd
import re
import sys
import os

CONFIG_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "configs"))
sys.path.insert(0, CONFIG_DIR)

from paths import PROJECT_SCRATCH

# --- CONFIGURATION ---
SCRATCH_DIR = str(PROJECT_SCRATCH)
GTF_INPUT = f"{SCRATCH_DIR}/evo2_final.compatible.cleaned.gtf"
# UPDATED: Use the Consensus CSV from step19c
ANNOTATION_CSV = f"{SCRATCH_DIR}/final_annotation/evo2_consensus_annotation.csv"
GTF_OUTPUT = f"{SCRATCH_DIR}/final_annotation/lamprey_annotated.gtf"

def main():
    print(f"Loading annotations from {ANNOTATION_CSV}...")
    
    if not os.path.exists(ANNOTATION_CSV):
        print(f"Error: Annotation file {ANNOTATION_CSV} not found!")
        sys.exit(1)
        
    # Load CSV
    # Columns expected: braker_id, final_name, source, confidence...
    df = pd.read_csv(ANNOTATION_CSV)
    
    # Create mapping dictionary
    # braker_id (which is evo2_id in this context) -> final_name
    # Filter out "Uncharacterized" to keep those anonymous
    valid_df = df[df.final_name != "Uncharacterized"]
    gene_map = pd.Series(valid_df.final_name.values, index=valid_df.braker_id).to_dict()
    source_map = pd.Series(valid_df.source.values, index=valid_df.braker_id).to_dict()
    
    print(f"Loaded {len(gene_map)} valid annotations (filtered Uncharacterized).")
    
    print("Processing GTF...")
    with open(GTF_INPUT, 'r') as infile, open(GTF_OUTPUT, 'w') as outfile:
        count = 0
        annotated_count = 0
        
        for line in infile:
            if line.startswith("#"):
                outfile.write(line)
                continue
            
            # Extract transcript_id using regex
            # Looks for: transcript_id "EVO2_XXXXX";
            match = re.search(r'transcript_id "([^"]+)"', line)
            
            if match:
                transcript_id = match.group(1)
                
                # If we have a match for this transcript
                if transcript_id in gene_map:
                    gene_name = gene_map[transcript_id]
                    source = source_map.get(transcript_id, "Unknown")
                    
                    # Remove newline to append new attribute
                    line = line.strip()
                    
                    # Append gene_name attribute (standard for IGV/Browsers)
                    # We also add a custom 'ortholog_source' tag
                    new_attributes = f' gene_name "{gene_name}"; ortholog_source "{source}";'
                    
                    # Check if gene_name already exists to avoid duplication
                    if 'gene_name "' not in line:
                        line += new_attributes
                    else:
                        # If gene_name exists, just add the custom tag
                        line += f' ortholog_source "{source}";'
                        
                    line += "\n" # Add newline back
                    annotated_count += 1
            
            outfile.write(line)
            count += 1
            
    print(f"Done! Wrote {count} lines.")
    print(f"Added annotations to {annotated_count} features.")
    print(f"Saved to: {GTF_OUTPUT}")

if __name__ == "__main__":
    main()
