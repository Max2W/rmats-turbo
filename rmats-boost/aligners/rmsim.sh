a=$1; shift; o=sim_$a; echo bam/$a.a1/out.bam,bam/$a.a2/out.bam > b1_$o.txt; echo bam/$a.b1/out.bam,bam/$a.b2/out.bam > b2_$o.txt; rm -rf rm/$o$SUF tmp/$o$SUF
python3 rmats_build/rmats.py --b1 b1_$o.txt --b2 b2_$o.txt --gtf sim/part.gtf -t paired --readLength 100 --libType fr-firststrand --nthread 4 --od rm/$o$SUF --tmp tmp/$o$SUF "$@"
