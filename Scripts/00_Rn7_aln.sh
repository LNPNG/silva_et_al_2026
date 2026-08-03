#!/bin/bash
# Activar ambiente de conda
eval "$(conda shell.bash hook)"
conda activate samtools
export PATH="/media/administrator/Storage_1/JPS_2/Dorado/dorado-0.9.6-linux-x64/bin:$PATH"
# Definimos las muestras
samples=("1_FCN" "2_FCN" "3_FCN" "1_FCS" "2_FCS" "3_FCS" "1_MCN" "2_MCN" "3_MCN" "1_MCS" "2_MCS" "3_MCS")

input_ubam_dir=("/media/administrator/Storage_1/JPS_2/00_basecalled_ubams")
# Recorremos cada muestra
for sample in "${samples[@]}"
do
    echo "Procesando muestra: ${sample}"  # Mensaje de depuración

    # Verificar que el archivo de entrada existe
    if [[ -f ${input_ubam_dir}/${sample}.ubam ]]; then
        echo "Archivo ${sample}.ubam encontrado. Procediendo con el alineamiento..."
    else
        echo "Archivo ${sample}.ubam no encontrado. Saltando ${sample}."
        continue  # Saltar al siguiente ciclo si el archivo no existe
    fi

    # Crear un directorio para los nuevos archivos
    mkdir -p ${sample}_Rn7  # Usa -p para evitar errores si ya existe

    # Alineamiento del ubam con la secuencia RCS
    dorado aligner -t 32 /media/administrator/Storage_1/JPS/reference/Rattus_norvegicus.mRatBN7.2.dna.toplevel.fa --mm2-opts "-x splice -k 14" ${input_ubam_dir}/${sample}.ubam > ${sample}_aln_2.bam 2> ${sample}_dorado_error.log
    # Verifica que el alineamiento haya generado el archivo de salida
    if [[ -f ${sample}_aln_2.bam ]]; then
        echo "Alineamiento de ${sample} completado con éxito."
    else
        echo "Error en el alineamiento de ${sample}. Saltando a la siguiente muestra."
        continue
    fi


    # Obtener solo las lecturas mapeadas
    samtools view -b -F 4 ${sample}_aln_2.bam > ${sample}_aln_3.bam

    # Ordenar el bam obtenido   
    samtools sort ${sample}_aln_3.bam -o ${sample}_aln_3_sort.bam

    # Genera un índice para cargarlos en el IGV
    samtools index ${sample}_aln_3_sort.bam

     # Mover archivos generados al directorio de la muestra
    mv ${sample}*.bam ${sample}_Rn7
    mv ${sample}*.bam.bai ${sample}_Rn7
    mv ${sample}*.log ${sample}_Rn7
done