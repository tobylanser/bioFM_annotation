#!/bin/bash
#SBATCH --job-name=masked_compare
#SBATCH --output=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/masked_compare_%j.log
#SBATCH --error=/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/validation_stress_test/logs/masked_compare_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32GB
#SBATCH --time=4:00:00
#SBATCH --partition=standard

echo "Starting Masked Zebrafish Pipeline Comparison"

# Paths
LAB_DIR="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation"
BASE_DIR="${LAB_DIR}/validation_stress_test"
FULL_GENOME_DIR="${BASE_DIR}/full_genome"

TRUTH_GTF="${BASE_DIR}/Danio_rerio.GRCz11.113.gtf"
BRAKER_GTF="${FULL_GENOME_DIR}/braker_out_masked/braker/augustus.hints.gtf"

EVO2_SHARDS_DIR="${BASE_DIR}/evo2_streaming_results_masked"
EVO2_MERGED_GFF="${BASE_DIR}/lamprey_evo2_masked_merged.gff3"

OUTPUT_DIR="${BASE_DIR}/masked_stress_test_results"

# 1. Fetch Ground Truth GTF if missing
if [ ! -f "$TRUTH_GTF" ]; then
    echo "Ground Truth GTF missing! Downloading..."
    cd $BASE_DIR
    wget -qO- http://ftp.ensembl.org/pub/release-113/gtf/danio_rerio/Danio_rerio.GRCz11.113.gtf.gz | gunzip > Danio_rerio.GRCz11.113.gtf
    echo "Downloaded Ground Truth GTF."
fi

# 2. Merge Evo2 Shards
echo "Merging Masked Evo2 GFF3 shards..."
if ls ${EVO2_SHARDS_DIR}/*_evo2.gff3 1> /dev/null 2>&1; then
    echo "##gff-version 3" > $EVO2_MERGED_GFF
    cat ${EVO2_SHARDS_DIR}/*_evo2.gff3 | grep -v "^##" >> $EVO2_MERGED_GFF
    echo "Merged $(ls -1 ${EVO2_SHARDS_DIR}/*_evo2.gff3 | wc -l) contig gff3s."
else
    echo "ERROR: Masked Evo2 GFF3 shards not found in $EVO2_SHARDS_DIR! Check if the Evo2 job completed."
    exit 1
fi

# 3. Check BRAKER Result
if [ ! -f "$BRAKER_GTF" ]; then
    echo "ERROR: Masked BRAKER GTF not found at $BRAKER_GTF!"
    exit 1
fi

# 4. Run Python Comparison
echo "Executing Python Structural Comparison..."

# Use native HPC python mapping
export PYTHONPATH="/dartfs-hpc/rc/lab/F/FrostH/members/f007z2t/lamprey_annotation/evo2_user_libs_v2/lib/python3.10/site-packages"

python ${LAB_DIR}/SCRIPTS/06_validation_stress_test/step104d_compare_masked_zebrafish.py \
    --truth "$TRUTH_GTF" \
    --braker "$BRAKER_GTF" \
    --evo2 "$EVO2_MERGED_GFF" \
    --output "$OUTPUT_DIR"

echo "Masked comparison finished. Results available in $OUTPUT_DIR"
