#!/bin/bash

#SBATCH --job-name=extract_bams
#SBATCH --time=01:00:00
#SBATCH --output=ebams_%j.out

dir="TO BE COMPLETED" #a rmats_out_statoff dir should be found here
cd ${dir}/rmats_out_statoff

# ---- INPUTS ----
new_outname="TO BE COMPLETED" #example rmats_Disease_vs_Control
design=design.tab
group_A=Disease #contrast
group_B=Control

mkdir -p bams

folders=($(ls -d tmp/*/))

for folder in "${folders[@]}"; do
	# Extract the basename of the read file from the log.out
	basename=$(grep "readFilesIn" ${folder}/Log.out | awk 'NR==1{print $28}' | sed 's|.*/||; s|_R[12]\.fastq\.gz||')

	# COPYING (not moving) the BAM file
	cp ${folder}/Aligned.sortedByCoord.out.bam "bams/${basename}.bam"
done

cd ..
mkdir -p $new_outname
echo -n > $new_outname/b.txt

A=$(awk -v GroupName="$group_A" '$2 == GroupName {print $1}' "$design")

for line in ${A[@]}; do
    #dev/null me recoge los mensajes de error de aquellas muestras que no encuentra
    bamfile=$(realpath rmats_out_statoff/bams/"$line".bam 2>/dev/null)
    if [[ -f "$bamfile" ]]; then
        echo -n "$bamfile," >> $new_outname/b.txt
    else
        echo "Sample $line not compared."
    fi
done

sed '$ s/.$//' $new_outname/b.txt > $new_outname/b1_${group_A}.txt

echo -n > $new_outname/b.txt

B=$(awk -v GroupName="$group_B" '$2 == GroupName {print $1}' "$design")

for line in ${B[@]}; do
    bamfile=$(realpath rmats_out_statoff/bams/"$line".bam 2>/dev/null)
    if [[ -f "$bamfile" ]]; then
        echo -n "$bamfile," >> $new_outname/b.txt
    else
        echo "Sample $line not compared."
    fi
done


sed '$ s/.$//' $new_outname/b.txt > $new_outname/b2_${group_B}.txt

rm $new_outname/b.txt

echo "Files created."