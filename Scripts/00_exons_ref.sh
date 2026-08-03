#Depth evaluation in exons
#gffread Rattus_norvegicus_mRatBN7.2_113.gtf --exons -bed > exones.bed
gffread Rattus_norvegicus_mRatBN7.2_113.gtf --force-exons --bed -o exones.bed
bash 00_bam_to_bigwig.sh
bash 00_mosdepth_exons.sh
computeMatrix scale-regions -R /home/administrador/Escritorio/JPS/reference/exones.bed -S *.bw -b 1000 -a 1000 -o matrix_body.gz
plotProfile -m matrix_body.gz -o profile_groups_2.pdf 