# Slurm validation kit

Runs the pinned rMATS-turbo (015c0305) and the prototype on your own BAM files, on any Linux Slurm cluster, and says PASS or FAIL.
Your inputs are only read. Everything is written below one new directory (`RUN_ROOT`) plus the two setup directories you name.

## Steps

1. `cp slurm/config.example.sh config.sh` and edit it. Write a manifest like `manifest.example.tsv` (sample, group 1 or 2, absolute BAM path; at least one BAM per group, ideally 3 or more).
2. On a node with internet access: `bash slurm/0_setup.sh config.sh`. It creates a conda environment, clones and builds the pinned baseline, builds the prototype and runs the synthetic truth set. Expect `setup: PASS`. Set `CONDA=mamba` or `CONDA=micromamba` if you use those, or `USE_CONDA=0` to use modules you loaded yourself. The default CPU target is `x86-64-v2`; set `MARCH=x86-64-v3` for AVX2 nodes.
3. `bash slurm/1_submit.sh config.sh`. It checks the manifest and BAMs, refuses an existing `RUN_ROOT`, and submits three jobs. `LOCAL=1` runs the same scripts without Slurm.
4. When the jobs have ended: `bash slurm/2_check.sh RUN_ROOT`.

## What is submitted

| Job | Tasks | What it does |
|---|---|---|
| rmats_run | 2 x REPEATS, one at a time, exclusive node | full runs, alternating baseline and prototype |
| rmats_prep | one per BAM, 1 CPU | independent prep with both programs |
| rmats_post | 1 | baseline integrity check, then post with both programs from the separate preps |

## Resource estimates

These are extrapolated from synthetic BAMs of 1 to 4 million read pairs on a 4-core 2.3 GHz cloud machine, so treat them as starting points.
For six BAMs of 50 million pairs on 4 CPUs expect roughly 10 minutes per baseline run and 2 minutes per prototype run; real BAMs carry real sequences, qualities and tags,
which inflate more slowly, so allow three times that. Memory was below 0.6 GB for the baseline and 0.3 GB for the prototype in every synthetic run; the
script asks for at least 8 GB. Disk: the kit asks you to have about one fifth of the BAM size plus 5 GB free, which is far above what was seen.
Override with `HOURS=` and `MEM_GB=` when you submit.

## Pass and fail

`2_check.sh` prints one line per check and ends with `OVERALL PASS` (exit 0) or `OVERALL FAIL` (exit 1). PASS needs all of these:

- every expected job directory has its completion mark; missing or partial output fails
- no output file is older than the submission; the two programs and all inputs are unchanged since submission
- repeats of the same program are byte-identical
- the prototype equals the baseline: same files, events, IDs, order, counts, lengths, PSI values, summary; p-values and FDRs within 1e-3 relative or 1e-6 absolute; no event crosses FDR 0.01, 0.05 or 0.1
- prep on separate nodes followed by post gives the same tables as the combined run, for both programs

If the p-value line fails, look at `compare.private.txt`: the baseline's own p-values can move by about 6e-5 because of uninitialised memory, so a baseline repeat that is not byte-identical points to that defect.

## Privacy

`config.sh`, `RUN_ROOT/config.private.sh`, `inputs.private.txt`, `b1.txt`, `b2.txt`, every `*.private*` file, the logs and the result tables name your data. Keep them local.
`summary.share.json` holds only the number and total size of BAMs, timings, memory, disk and PASS/FAIL per check. Read it before you share it.

## Supported by the prototype

Unpaired model, all five event types, `--task both`, every library type, `--novelSS`, `--allow-clipping`, `--variable-read-length`, `--anchorLength`, `--individual-counts`, `--fixed-event-set`, `--cstat`.
Not supported: FASTQ input through STAR, `--paired-stats`, `--darts-model`, `--imbalance-ratio`, `--tophatAnchor`. An unsupported option stops the prototype with an error.
