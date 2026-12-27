# al.sh aligner sample outdir
a=$1 s=$2 o=$3; R1=${D:-s}/${s}_1.fq.gz R2=${D:-s}/${s}_2.fq.gz; mkdir -p $o
case $a in
STAR*) B=${BIN:-STAR}; $B --chimSegmentMin 2 --outFilterMismatchNmax ${MM:-3} --twopassMode ${TP:-Basic} --alignEndsType ${ENDS:-EndToEnd} --runThreadN 4 --outSAMstrandField intronMotif --outSAMtype BAM SortedByCoordinate --alignSJDBoverhangMin ${ANC:-6} --alignIntronMax 299999 --genomeDir ${IDX:-idx/star} ${NOGTF:---sjdbGTFfile ${GTF:-ref/sub.gtf}} --outFileNamePrefix $o/ --readFilesIn $R1 $R2 --readFilesCommand zcat --limitBAMsortRAM 3000000000 && ln -sf Aligned.sortedByCoord.out.bam $o/out.bam;;
hisat2) hisat2 -p 4 --no-softclip --known-splicesite-infile ${SS:-ref/ss.txt} --max-intronlen 299999 --rna-strandness RF --no-unal -x idx/h2/sub -1 $R1 -2 $R2 2>$o/log | samtools sort -@3 -m 700M -T $o/t -o $o/out.bam -;;
minimap2) minimap2 -ax splice:sr -t4 -j ${BED:-ref/sub.bed} idx/mm/sub.mmi $R1 $R2 2>$o/log | awk 'BEGIN{FS=OFS="\t"} /^@/{print;next} {print $0, "NH:i:" ($5>=10?1:2)}' | samtools sort -@3 -m 700M -T $o/t -o $o/out.bam -;;
esac
