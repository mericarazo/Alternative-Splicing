#!/bin/bash

#SBATCH --job-name=prepare
#SBATCH --partition=biogipuzkoa-exclusive
#SBATCH --account=biogipuzkoa-exclusive
#SBATCH --time=1:00:00
#SBATCH -c 2
#SBATCH --output=prepare_%j.out

dir="TO BE COMPLETED" #the new rmats_Disease_vs_Control and the rmats_out_statoff dirs should be found here
cd ${dir}

new_outname="TO BE COMPLETED" #example rmats_Disease_vs_Control
group_A=Disease #contrast
group_B=Control


b1_file=$new_outname/b1_${group_A}.txt
b2_file=$new_outname/b2_${group_B}.txt

mkdir -p $new_outname/"tmp"

bash -c '
    tr "," "\n" < "$1" > "$3"
    tr "," "\n" < "$2" >> "$3"
    ' _ "${b1_file}" "${b2_file}" "${new_outname}/selected_bams.txt"

for rmats_file in rmats_out_statoff/tmp/*.rmats; do
    old_bam=$(head -n 1 "${rmats_file}") #primera linea del .rmats o directorio bam original
    folder=$(dirname "rmats_out_statoff/${old_bam}")

    sample=$(grep "readFilesIn" "${folder}/Log.out" |
        awk 'NR == 1 {print $28}' |
        sed 's|.*/||; s|_trim_R[12].fq.gz||')

    # Busca en b1/b2 el BAM
    new_bam=$(awk -v target="${sample}.bam" -F/ \
        '$NF == target {print; exit}' "${new_outname}/selected_bams.txt")

    # Si la muestra no está en b1 ni b2, se ignora
    [ -z "${new_bam}" ] && continue

    # Copia el .rmats y sustituye exclusivamente la primera línea
    awk -v bam="${new_bam}" 'NR == 1 {$0 = bam} {print}' \
        "${rmats_file}" > "${new_outname}/tmp/$(basename "${rmats_file}")"

    echo "Copiado: ${sample}"
done