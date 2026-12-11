#!/usr/bin/env bash

#SBATCH -c 2
#SBATCH --mem=5G

module load Miniforge3
conda activate /scratch/mcarazo/envs/R

vast_dir="TO BE COMPLETED/vast_out"

coverage_filtered_table="${vast_dir}/coverage_events_INCLUSION_LEVELS_FULL-hg38-6.tab"
full_table="${vast_dir}/INCLUSION_LEVELS_FULL-hg38-6.tab"
output_path="${vast_dir}/coverage_variance_filtered_INCLUSION_LEVELS_FULL-hg38-6.tab"


Rscript Filter_coverage_variance.R $coverage_filtered_table $full_table $output_path