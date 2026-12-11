#!/bin/bash

#SBATCH --job-name=rmats_files
#SBATCH -c 5
#SBATCH --mem=32G
#SBATCH --output=rmats_files_%j.out

# ---- set the project directory, it should have a fastp_out dir ----
dir="TO BE COMPLETED"
cd ${dir}

outname=rmats_out_statoff #try not to change
mkdir -p $outname
fastqs_dir=fastp_out/

# ---- INPUTS ----
design=design.tab

# ---- create the necessary files for running rMATS ----
echo -n > $outname/s.txt

samples=$(awk '{print $1}' $design)

for line in ${samples[@]}; do
    #dev/null me recoge los mensajes de error de aquellas muestras que no encuentra
    fR1=$(realpath $fastqs_dir/"$line"_trim_1.fq.gz 2>/dev/null)
    if [[ -f "$fR1" ]]; then
        fR2=$(echo $fR1 | sed 's/_1.fq.gz/_2.fq.gz/')
        echo -n "$fR1:$fR2," >> $outname/s.txt
    else
        echo "Sample $line not compared."
    fi
done

sed '$ s/.$//' $outname/s.txt > $outname/s_statoff.txt
rm $outname/s.txt

echo "File created!"