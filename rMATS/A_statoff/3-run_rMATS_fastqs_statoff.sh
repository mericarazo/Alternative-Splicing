#!/bin/bash

#SBATCH --job-name=rmats
#SBATCH --partition=biogipuzkoa-exclusive
#SBATCH --account=biogipuzkoa-exclusive
#SBATCH --time=192:00:00
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH --output=rmats_%j.out

# ---- set the environment ----
module load Miniforge3
module load GSL
conda activate /scratch/mcarazo/envs/rmats-turbo/conda_envs/rmats

export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"

dir="TO BE COMPLETED"
cd ${dir}

# ---- INPUTS ----
star_index=/data/mcarazo/indexes/h_index/index_h149/
gtf=/data/mcarazo/indexes/h_index/gencode.v48.primary_assembly.annotation.gtf


paired=paired
strandedness=fr-firststrand
length=150

echo "$(date +"%T") - Starting contrast"

# ---- create the output directories ----
cd rmats_out_statoff
mkdir -p output tmp
#mkdir output_0-1

# ---- run rmats ----
echo "$(date +"%T") - Running rMATS"

#! remember to replace the path to the python and rmats binaries
python /scratch/mcarazo/envs/rmats-turbo/rmats.py \
    --s1 s_statoff.txt \
    --bi $star_index \
    --gtf $gtf \
    --od output \
    --tmp tmp \
    -t $paired \
    --libType $strandedness \
    --readLength $length \
    --variable-read-length \
	--statoff \
    --novelSS

echo "$(date +"%T") - Finished contrast"