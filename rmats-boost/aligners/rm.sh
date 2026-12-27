# rm.sh aligner extra-args : rMATS on the 4 BAMs
a=$1; shift; echo bam/$a.g1r1/out.bam,bam/$a.g1r2/out.bam > b1_$a.txt; echo bam/$a.g2r1/out.bam,bam/$a.g2r2/out.bam > b2_$a.txt; rm -rf rm/$a tmp/$a; mkdir -p rm tmp
python3 rmats_build/rmats.py --b1 b1_$a.txt --b2 b2_$a.txt --gtf ref/sub.gtf -t paired --readLength ${RL:-100} --libType fr-firststrand --nthread 4 --od rm/$a --tmp tmp/$a "$@"
