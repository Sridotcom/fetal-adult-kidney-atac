#!/bin/bash
# Parent script: this will submit individual jobs for each sample
# ATAC directory and paths
CELLRANGER_ATAC_DIR=/wynton/protected/group/loeb/software/cellranger-ATAC/cellranger-atac-2.1.0
CELLRANGER_ATAC_BINARY=$CELLRANGER_ATAC_DIR/bin/cellranger-atac
# Input/output paths + reference
ATAC_PATH="/wynton/protected/group/loeb/srivishal/srivishal/fastqs/renamed_fastqs"
REFERENCE="/wynton/protected/group/loeb/software/cellranger-ATAC/references/refdata-cellranger-arc-GRCh38-2024-A"
# Check samples
echo "Checking samples..."
$CELLRANGER_ATAC_BINARY count --dry --fastqs=$ATAC_PATH
# Get unique sample IDs
SAMPLES=($(find $ATAC_PATH -name "*.fastq" | xargs -n1 basename | cut -d'_' -f1 | sort | uniq))
echo "Detected samples: ${SAMPLES[@]}"
# Create a job script for each sample
for sample in "${SAMPLES[@]}"; do
    JOB_SCRIPT="${sample}_job.sh"
    
    cat > $JOB_SCRIPT << EOF
#!/bin/bash
#$ -N cellranger_atac_${sample}
#$ -l h_rt=240:00:00
#$ -l h_vmem=200G
#$ -pe smp 10
#$ -cwd
#$ -j y
#$ -o cellranger_atac_${sample}.log
#$ -M srivishal@berkeley.edu
#$ -m bea
# ATAC directory and paths
CELLRANGER_ATAC_DIR=/wynton/protected/group/loeb/software/cellranger-ATAC/cellranger-atac-2.1.0
CELLRANGER_ATAC_BINARY=\$CELLRANGER_ATAC_DIR/bin/cellranger-atac
# Set environment variables
export PATH="\$CELLRANGER_ATAC_DIR/bin:\$CELLRANGER_ATAC_DIR/bin/tenkit:\$CELLRANGER_ATAC_DIR/external/anaconda/bin:\$CELLRANGER_ATAC_DIR/external/martian/bin:\$CELLRANGER_ATAC_DIR/lib/bin:\$PATH"
export PYTHONPATH="\$CELLRANGER_ATAC_DIR/lib/python:\$CELLRANGER_ATAC_DIR/external/martian/adapters/python:\$PYTHONPATH"
export MROPATH="\$CELLRANGER_ATAC_DIR/mro:\$MROPATH"
export LANG="C"
export LC_CTYPE="en_US.UTF-8"
export PYTHONNOUSERSITE="1"
export MKL_CBWR="COMPATIBLE"
xexport HDF5_USE_FILE_LOCKING="FALSE"
# Input/output paths + reference
ATAC_PATH="$ATAC_PATH"
REFERENCE="$REFERENCE"
echo "Processing: ${sample}"
\$CELLRANGER_ATAC_BINARY count \\
    --id=${sample}_atac \\
    --reference=\$REFERENCE \\
    --fastqs=\$ATAC_PATH \\
    --sample=${sample} \\
    --localcores=10 \\
    --localmem=200
    
echo "${sample} complete."
EOF
    chmod +x $JOB_SCRIPT
    
    echo "submitting job for sample: $sample"
    qsub $JOB_SCRIPT
done
echo "all jobs have submitted"
