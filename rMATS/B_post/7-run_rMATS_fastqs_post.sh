#!/bin/bash

#SBATCH --job-name=rmats
#SBATCH --partition=biogipuzkoa-exclusive
#SBATCH --account=biogipuzkoa-exclusive
#SBATCH --time=24:00:00
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH --output=rmats_%j.out

# ---- set the environment ----
module load Miniforge3
module load GSL
conda activate /scratch/mcarazo/envs/rmats-turbo/conda_envs/rmats

export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"

dir="TO BE COMPLETED"
cd ${dir}


new_outname="TO BE COMPLETED" #example rmats_X_vs_Y
group_A=Disease #contrast
group_B=Control


# ---- INPUTS ----
gtf=/data/mcarazo/indexes/h_index/gencode.v48.primary_assembly.annotation.gtf

paired=paired
strandedness=fr-firststrand
length=150

echo "$(date +"%T") - Starting contrast"

#extraigo bams y genero b1/b2
b1_file=${new_outname}/b1_${group_A}.txt
b2_file=${new_outname}/b2_${group_B}.txt

cd $new_outname
mkdir -p "${new_outname}/output"

# ---- run rmats ----
echo "$(date +"%T") - Running rMATS"

#! remember to replace the path to the python and rmats binaries
/scratch/mcarazo/envs/rmats-turbo/conda_envs/rmats/bin/python3 /scratch/mcarazo/envs/rmats-turbo/rmats.py \
    --b1 $b1_file \
    --b2 $b2_file \
    --gtf $gtf \
    --od output \
    --tmp tmp \
    -t $paired \
    --libType $strandedness \
    --readLength $length \
    --variable-read-length \
    --task post \
    --cstat 0.05 \
    --novelSS

echo "$(date +"%T") - Finished contrast"