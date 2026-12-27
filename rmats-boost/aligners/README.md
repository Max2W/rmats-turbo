# Aligners for FASTQ input

December 27, 2026. When rMATS-turbo starts from FASTQ files, STAR takes over 99% of the time, so faster code in rMATS-turbo itself does not help. This test compares existing aligners.

**Result: use the faster STAR** ([STAR pull request 2714](https://github.com/alexdobin/STAR/pull/2714), commit 732e1fb). It takes about half the time, with identical alignments and identical rMATS-turbo results. `build_fast_star` in the main directory builds it, and `rmats.py` then uses it.

| Aligner | Time, 2M read pairs | Time, 7.8M read pairs | True splicing changes found | Unannotated junction reads recovered |
|---|---|---|---|---|
| STAR 2.7.11b, two-pass (as rMATS-turbo runs it) | 196 s | 439 s | 87% | 94% |
| **Faster STAR**, same options | **96 s** | **247 s** | 87% | 94% |
| rustar-aligner, annotation in the index | 138 s | not run | 87% | 94% |
| STAR one-pass | 135 s | not run | 86% | 71% |
| HISAT2 | 58 s | 249 s | 88% | 94% |
| minimap2 | 77 s | 283 s | 76% | 64% |

- **Annotation in the index:** if the STAR index is built with the GTF, STAR takes 108 s and the faster STAR 63 s per 2M pairs. rMATS-turbo does not use this, because it always passes the GTF when aligning.
- **HISAT2** is as accurate as STAR on simulated reads and needs far less memory (2.4 against 11 GB here), but only 76% of the significant events are shared with STAR. Changing aligner in the middle of a study would change results.
- **rustar-aligner** differs from STAR in 123 to 140 of 2 million pairs, and ran out of memory when the GTF was inserted during alignment.

## How it was tested

- **Machine:** 4 virtual cores, 15 GB of memory. Times are per sample; the 2M column is the mean of 4 samples, the 7.8M column is one sample.
- **Real reads:** public ENCODE K562 data, HNRNPK knockdown and control, proper pairs on GRCh38 chromosomes 1, 16, 17 and 19 to 22, with GENCODE v29.
- **Simulated reads:** 4 samples of 1 million 2 x 100 pairs with SNPs and errors, 137 true splicing changes, and 719 transcripts held out of the annotation.
- **Versions:** STAR 2.7.11b (Bioconda), rustar-aligner a41c6ff, HISAT2 2.2.3, minimap2 2.31 (`splice:sr`).

## Limits

- The faster STAR is an unmerged proposal, written largely with AI. It was not tested on a whole human genome, which does not fit in this memory. Compare it with the release version on a full sample before relying on it.
- Only human, paired-end reads on one machine were tested.

## Files

These are the scripts as they were run, kept as a record. They expect the inputs in the current directory and are not a one-command rerun.

| File | Content |
|---|---|
| `ext.sh` | extract read pairs from the public BAM files |
| `prep.py`, `sim.py`, `tj.py` | simulated transcripts, reads and true junctions |
| `al3.sh` | the command line of each aligner |
| `rm.sh`, `rmsim.sh` | rMATS-turbo on the real and the simulated alignments |
| `cmp.py`, `cmpt.py`, `ev.py` | compare results between aligners, with the true changes, and read by read |
| `meas.py`, `timings.csv` | time and memory measurement, raw values |

In `timings.csv`, labels starting `o1.` use rMATS-turbo's default junction overhang (`--tophatAnchor 1`). STAR labels without `o1.` used 6 by mistake; ignore them. The file has no `o1.` times for STAR and the faster STAR on simulated reads. HISAT2 and minimap2 are not affected. `-g` means that the annotation was built into the index.
