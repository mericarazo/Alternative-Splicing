#!/bin/bash

#SBATCH --job-name=rmats_files
#SBATCH -c 5
#SBATCH --mem=32G
#SBATCH --output=rmats_files_%j.out

# ---- set the project directory, it should have a fastp_out dir ----
dir="TO BE COMPLETED"
cd ${dir}

outname="TO BE COMPLETED" #example rmats_X_vs_Y
mkdir -p $outname

# ---- INPUTS ----
design=design.tab
group_A=Disease #contrast
group_B=Control

# ---- create the necessary files for running rMATS ----
echo -n > $outname/s.txt

A=$(awk -v GroupName="$group_A" '$2 == GroupName {print $1}' "$design")

for line in ${A[@]}; do
    #dev/null me recoge los mensajes de error de aquellas muestras que no encuentra
    fR1=$(realpath fastp_out/"$line"_trim_1.fq.gz 2>/dev/null)
    if [[ -f "$fR1" ]]; then
        fR2=$(echo $fR1 | sed 's/_1.fq.gz/_2.fq.gz/')
        echo -n "$fR1:$fR2," >> $outname/s.txt
    else
        echo "Sample $line not compared."
    fi
done

sed '$ s/.$//' $outname/s.txt > $outname/s1_${group_A}.txt

echo -n > $outname/s.txt

B=$(awk -v GroupName="$group_B" '$2 == GroupName {print $1}' "$design")

for line in ${B[@]}; do
    fR1=$(realpath fastp_out/"$line"_trim_1.fq.gz 2>/dev/null)
    if [[ -f "$fR1" ]]; then
        fR2=$(echo $fR1 | sed 's/_1.fq.gz/_2.fq.gz/')
        echo -n "$fR1:$fR2," >> $outname/s.txt
    else
        echo "Sample $line not compared."
    fi
done


sed '$ s/.$//' $outname/s.txt > $outname/s2_${group_B}.txt

rm $outname/s.txt

echo "Files created."