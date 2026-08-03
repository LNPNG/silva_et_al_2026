# Activar ambiente de conda
eval "$(conda shell.bash hook)"
conda activate samtools

# Definimos las muestras
#samples=("1_FCN" "2_FCN" "3_FCN")
#samples=("1_MCN" "2_MCN" "3_MCN")
#samples=("1_FCS" "2_FCS" "3_FCS")
#samples=("1_MCS" "2_MCS" "3_MCS")

# Recorremos cada muestra
for sample in "${samples[@]}"
do
    # Activar ambiente de conda
    eval "$(conda shell.bash hook)"
    conda activate samtools

    echo "Procesando muestra: ${sample}"  # Mensaje de depuración


    # Crear un directorio para los nuevos archivos
    mkdir -p ${sample}_RCS  # Usa -p para evitar errores si ya existe

    # Alineamiento del ubam con la secuencia RCS
#    dorado aligner -t 32 /home/administrador/Escritorio/JPS/scripts/RCS_reference/YHR174W.fa --mm2-opts "-x splice -k 14" /media/administrator/Storage_1/JPS_2/01_F_Npl/00_basecalled_ubams/${sample}.ubam > ${sample}_aln_RCS_2.bam 2> ${sample}_dorado_error.log
#    dorado aligner -t 32 /home/administrador/Escritorio/JPS/scripts/RCS_reference/YHR174W.fa --mm2-opts "-x splice -k 14" /media/administrator/Storage_1/JPS_2/01_M_Npl/00_basecalled_ubams/${sample}.ubam > ${sample}_aln_RCS_2.bam 2> ${sample}_dorado_error.log
#    dorado aligner -t 32 /home/administrador/Escritorio/JPS/scripts/RCS_reference/YHR174W.fa --mm2-opts "-x splice -k 14" /media/administrator/Storage_1/JPS_2/01_F_Smt/00_basecalled_ubams/${sample}.ubam > ${sample}_aln_RCS_2.bam 2> ${sample}_dorado_error.log
#    dorado aligner -t 32 /home/administrador/Escritorio/JPS/scripts/RCS_reference/YHR174W.fa --mm2-opts "-x splice -k 14" /media/administrator/Storage_1/JPS_2/01_M_Smt/00_basecalled_ubams/${sample}.ubam > ${sample}_aln_RCS_2.bam 2> ${sample}_dorado_error.log
    
    # Verifica que el alineamiento haya generado el archivo de salida
    if [[ -f ${sample}_aln_RCS_2.bam ]]; then
        echo "Alineamiento de ${sample} completado con éxito."
    else
        echo "Error en el alineamiento de ${sample}. Saltando a la siguiente muestra."
        continue
    fi


    # Obtener solo las lecturas mapeadas
    samtools view -b -F 4 ${sample}_aln_RCS_2.bam > ${sample}_aln_RCS_3.bam

    # Ordenar el bam obtenido   
    samtools sort ${sample}_aln_RCS_3.bam -o ${sample}_aln_RCS_3_sort.bam

    # Genera un índice para cargarlos en el IGV
    samtools index ${sample}_aln_RCS_3_sort.bam

    # Obtiene el número de las lecturas mapeadas al RCS
    samtools view ${sample}_aln_RCS_3_sort.bam | awk '{print length($10)}' | sort -n | wc -l > ${sample}_RCS_read_num.txt

    # Obtiene el largo de las lecturas mapeadas al RCS
    samtools view ${sample}_aln_RCS_3_sort.bam | awk '{print length($10)}' | sort -n > ${sample}_RCS_read_length.txt

eval "$(conda shell.bash hook)"
conda deactivate
    # Verifica que el archivo no esté vacío antes de calcular el promedio
    if [[ -s ${sample}_RCS_read_length.txt ]]; then
        awk '{ total += $1 } END { print total/NR }' ${sample}_RCS_read_length.txt > ${sample}_RCS_read_length_mean.txt
    else
        echo "0" > ${sample}_RCS_read_length_mean.txt  # Valor por defecto si está vacío
    fi

    # Mover archivos generados al directorio de la muestra
    mv ${sample}_aln_RCS_2.bam ${sample}_RCS
    mv ${sample}_aln_RCS_3.bam ${sample}_RCS
    mv ${sample}_aln_RCS_3_sort.bam ${sample}_RCS
    mv ${sample}_RCS_read_length.txt ${sample}_RCS
    mv ${sample}_RCS_read_length_mean.txt ${sample}_RCS
    mv ${sample}_RCS_read_num.txt ${sample}_RCS
    mv ${sample}_aln_RCS_3_sort.bam.bai ${sample}_RCS

    echo "Muestra ${sample} procesada y archivos movidos a ${sample}_RCS" 
done