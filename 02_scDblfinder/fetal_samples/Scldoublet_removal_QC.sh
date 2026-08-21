#!/bin/bash
samples_list = (
  "1_10.6wk_dnb"
 "2_11.1wk_dnb"
 "3_11.6wk_dnb"
 "4_11.3wk_dnb"
 "5_11.2wk_illmn"
 "6_17.1wk_illmn"
 "7_17.5wk_illmn"
)

for sample in "${datasets[@]}"; do
  job_script="${sample}_qc_filter_submit.sh"
  cat > "$job_script" << EOF

#!/bin/bash
#$ -cwd
#$ -j y
#$ -o ${sample}_Scl_doublet_removal_QC.log
#$ -l mem_free=150G
#$ -l h_rt=3:00:00
#$ -pe smp 4
#$ -m ea
#$ -M srivishal@berkeley.edu

module load CBI r
Rscript Scldoublet_removal_with_QC.R $sample

