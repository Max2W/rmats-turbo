# url out : stream BAM, keep proper pairs on the test chromosomes, write paired fastq
set -o pipefail
curl -sS --retry 5 "$1" | samtools view -u -F 0x900 -f 2 -e 'rname=="chr1"||rname=="chr16"||rname=="chr17"||rname=="chr19"||rname=="chr20"||rname=="chr21"||rname=="chr22"' - | samtools collate -u -O - fq/tmp_$2 | samtools fastq -n -c 1 -1 fq/$2_1.fq.gz -2 fq/$2_2.fq.gz -s /dev/null -0 /dev/null -
echo "$2 exit $?"
