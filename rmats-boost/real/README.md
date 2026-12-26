# Public human data

Runs both programs on two public ENCODE RNA-seq sets (2 x 100, reverse-stranded, aligned with STAR to GRCh38) and compares every output table.

| Set | Group 1 | Group 2 | BAM size | Alignments |
|---|---|---|---|---|
| `hepg2_ptbp1` | HepG2, PTBP1 knocked down (ENCSR064DXG) | HepG2 control (ENCSR603TCV) | 24.7 GB | 298 million |
| `k562_hnrnpk` | K562, HNRNPK knocked down (ENCSR529JNJ) | K562 control (ENCSR129RWD) | 18.4 GB | 304 million |

`hepg2_ptbp1` was used while the prototype's BAM reader was tuned. `k562_hnrnpk` was downloaded only after that code was final.

    export RMATS=/path/to/built/rmats-turbo RMX=/path/to/prototype/rmx
    ./get.sh k562_hnrnpk /big/disk/k562                                  # downloads from the public ENCODE bucket and checks MD5 sums
    ./run.sh /big/disk/k562 /new/work/dir 3 results.jsonl                # full runs, both programs in turn; extra rMATS options go at the end
    ./split.sh /big/disk/k562 /new/work/dir2                             # one prep job per BAM, then post
    ./fastq.sh s1.txt s2.txt annotation.gtf star_index 100 /new/dir3     # FASTQ input through STAR

`data.tsv` lists accessions, sizes, checksums and addresses. The FASTQ test used read pairs taken from two HepG2 BAM files (chromosomes 19 to 22, two 25% samples of each)
with a STAR index of those four chromosomes, because an index of the whole genome does not fit in 15 GB of memory. The two samples of one BAM overlap by chance, so its statistics have no biological meaning.
