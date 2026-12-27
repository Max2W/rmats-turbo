# rMATS-turbo redesign: evidence and recommendation

December 26, 2026. Tables replace the chart and diagram of the original document.

**Status, December 27, 2026:** steps 3 and 4 of the roadmap are done in the rMATS-turbo source on this branch, and FASTQ input now uses a faster STAR, which takes about half the time ([aligner tests](aligners/README.md)). The rest of this report describes the research as of December 26 and is unchanged.

## Recommendation

**Build the single-process redesign (design B below), and start with read processing. Drop 100x as a target for fresh runs.** On two public human data sets the working prototype was 6.2 and 5.8 times faster than rMATS-turbo 4.4.0 from BAM files to final tables. It used 69% and 66% less memory and wrote no intermediate files.

**Updated December 26, 2026** with real data, the options that were missing, and a faster prototype. The order of work changed: on real data read processing takes 80% to 85% of the time, so it now comes before the statistics stage.

- **Results are the same in substance.** Every event, ID, count, length, PSI value and row order matched in all tests, real and synthetic. P-values and FDRs matched within 0.04%, and no event crossed FDR 0.01, 0.05 or 0.1.
- **Read processing can be replaced without touching any p-value.** From the measured stage times, that change alone would make the real sets about 3 to 3.5 times faster.
- **The p-value question matters less than I first reported.** With the original optimiser kept inside the new design, the HepG2 set is still 4.4 times faster.
- **What limits it now is decompressing BAM files.** That takes 25 to 29 s of the prototype’s 40 s, so no design that reads the BAM can be more than about 8 to 9 times faster than rMATS-turbo on these 4 cores.
- **Starting from FASTQ, there is no visible gain.** Alignment with STAR took over 99% of the prototype’s time in that test.
- **rMATS-turbo 4.4.0 needs care today.** It can finish normally with wrong counts when a BAM or prep file is damaged. See Problems found in the baseline.

## Designs compared

Design B is the best trade. Design A looked like a good first step on small synthetic data, but on real data it saves only about a tenth of the time. Design C is worth adding only for growing cohorts.

- **A, conservative:** keep the current read processing and counting, and replace the ten rounds of statistics and table scripts with one program.
- **B, substantial:** one program from BAM to tables, with compact evidence in memory and an optional checked store per sample.
- **C, radical:** B plus a permanent evidence store for a cohort, so each BAM is read only once. Skipping BAM files entirely, with the aligner emitting evidence, is a further step that was not tested.

| Target | A: new statistics stage | B: single process | C: cohort evidence store |
| --- | --- | --- | --- |
| 100x faster | About 1.1x on real data, calculated; 1.5x on synthetic, measured | 5.8x and 6.2x on real data; 5.5x to 7.9x on synthetic, measured | 7.0x for the merge step on real data, measured |
| 50 to 70% less complexity | Small reduction, estimated | About 25% less code by token count, with all options included | Less reduction than B, estimated |
| 70% less memory | 1% less, measured | 66% and 69% less on real data; 49% to 67% on synthetic, measured | 76% less in the merge step, measured |
| 90% less intermediate disk | None, measured | 100% less, or 87% less with the store kept, measured | 87% less, measured |
| Better scaling | Statistics stage only | All stages use all threads: 3.4x on 4 threads against 2.7x, real data | As B, and prep runs once per sample |
| Simpler install | About the same | Two fewer build systems if finished; needs one small extra library | As B |
| Same results | Yes, p-values within 0.04% | Yes, p-values within 0.04%; stops on damaged input | As B; store checks GTF, BAM and settings |
| Effort, my estimate | 2 to 4 weeks | 3 to 5 months | 2 to 3 months after B |
| Compatibility | Drop-in | Same options and tables; prep files differ | New store to manage |
| Portability | Same as today | Linux on x86 tested; Linux on ARM tested under emulation; macOS untested | As B |
| Maintenance risk | Low | Medium: one C++ code base, new optimiser code to own | Medium to high: stored data needs version rules |
| Confidence | High | High on results and speed on one machine; medium on other clusters | Medium |

**Complexity did not meet the target.** With comments removed, rMATS-turbo’s own code is 5,689 lines and 46,785 tokens. The prototype has 17% of the lines but 75% of the tokens, because its lines are dense, so lines alone would overstate the gain. It now covers every rMATS-turbo option, and still uses STAR and rMATS-turbo’s own R scripts for alignment and for the paired and DARTS models. The structural gains are real: 1 program instead of 8, and no text files passed between stages in the default model.

## Results on public human data

Both sets come from ENCODE: two samples with a splicing factor knocked down against two controls, 2 x 100 reads, aligned to GRCh38, with the GENCODE v29 annotation. I tuned the prototype on HepG2 only. K562 was downloaded after that code was final, and it passed first time.

| 4 threads, median of 3 runs | HepG2, PTBP1 knockdown | K562, HNRNPK knockdown |
| --- | --- | --- |
| Input | 4 BAMs, 24.7 GB, 298 million alignments | 4 BAMs, 18.4 GB, 304 million alignments |
| rMATS-turbo 4.4.0 | 246.7 s (235 to 250) | 238.9 s (233 to 250) |
| Prototype | 39.6 s (39 to 40) | 41.3 s (41 to 43) |
| Speedup | 6.2x | 5.8x |
| Peak memory | 1,171 MB against 363 MB | 1,160 MB against 394 MB |
| Events tested, junction counts | 62,221 | 61,672 |
| Largest p-value or FDR difference | 0.008% | 0.0006% |
| Counts, events and PSI values | Identical | Identical |

Other runs on the same data, one run each unless noted. Every table matched in each of them.

| Run | rMATS-turbo | Prototype | Speedup |
| --- | --- | --- | --- |
| HepG2, novel splice sites, clipped reads, individual counts | 384.8 s, 3.9 GB | 75.9 s, 1.5 GB | 5.1x |
| HepG2, prep of one BAM on 4 threads (range over 4 BAMs) | 108 to 202 s | 8 to 13 s | 13x to 16x |
| HepG2, merge of the 4 separate preps | 36.0 s | 5.1 s | 7.0x |
| HepG2, original optimiser kept | 246.7 s | 55.5 s | 4.4x |
| K562, anchor length 8, variable read length | 239.3 s | 43.6 s | 5.5x |
| K562, 1 thread | 652.8 s | 139.3 s | 4.7x |
| FASTQ through STAR, 5.2 million reads, 4 chromosomes | 541.7 s | 542.4 s | 1.0x |

- **The large prep gain** comes from rMATS-turbo using one thread per BAM, so extra threads sit idle when each sample is a separate job.
- **The biology is as expected.** PTBP1 is known to suppress exon 10 of PTBP2. In the HepG2 set, both programs show a PTBP2 exon rising from about 7% to 97% inclusion after the knockdown.
- **Real data showed a weakness that synthetic data hid.** Threads waited while the file was read. Overlapping the steps cut the HepG2 time from 56.5 s to 39.6 s and memory from 441 MB to 363 MB, with the same results.

## Measured speed, memory and disk

| Workload (4 threads, median of 3) | rMATS-turbo 4.4.0 | Prototype | Speedup |
| --- | --- | --- | --- |
| HepG2, public, 4 BAMs, 298M alignments | 246.7 s | 39.6 s | 6.2x |
| K562, public, 4 BAMs, 304M alignments | 238.9 s | 41.3 s | 5.8x |
| Synthetic reference case: 6 BAMs, 1M pairs each | 34.4 s | 5.5 s | 6.2x |
| 6 BAMs, 0.25M pairs each | 15.5 s | 2.4 s | 6.4x |
| 6 BAMs, 4M pairs each | 79.2 s | 12.1 s | 6.6x |
| 6 BAMs, few isoforms | 26.1 s | 3.8 s | 6.9x |
| 6 BAMs, many isoforms | 53.0 s | 8.8 s | 6.0x |
| 2 BAMs, 1M pairs each | 14.0 s | 1.8 s | 7.9x |
| 6 BAMs, replicate series | 32.5 s | 5.4 s | 6.1x |
| 12 BAMs, 1M pairs each | 50.8 s | 8.8 s | 5.8x |
| 8 BAMs, 2M single reads, held out | 35.6 s | 6.4 s | 5.5x |

4 cores at 2.3 GHz, warm file cache. Seconds from BAM and GTF to final tables. Sources: `results/real.jsonl` and `results/raw_v2.jsonl`.

Seconds from BAM and GTF to final tables, 4 threads, median of 3 runs. The two groups use different scales.\
rMATS-turbo 4.4.0 · Prototype, with speedup\
Public human data\
Synthetic data

In the synthetic reference case the three runs spanned 29.5 to 36.1 s for rMATS-turbo and 5.3 to 6.1 s for the prototype. Memory, disk and time below come from the same runs.

| Synthetic reference case, 6 BAMs, 95,125 events | rMATS-turbo | Prototype | Change |
| --- | --- | --- | --- |
| Peak memory, all processes | 372 MB | 136 MB | 63% less |
| Total written to disk | 111.5 MB | 26.7 MB | 76% less |
| Written beyond the final tables | 84.8 MB | 0 MB | none left |
| Per-sample evidence, if kept for reuse | 53.6 MB | 8.0 MB | 85% less |
| CPU time | 95.8 s | 18.3 s | 5.2x less |
| 1 thread | 79.2 s | 18.5 s | 4.3x faster |
| 4 threads | 34.4 s | 5.5 s | 6.2x faster |

Memory savings on synthetic data ranged from 49% (many isoforms) to 67% (12 BAMs). Going from 1 to 4 threads sped rMATS-turbo up 2.3 times and the prototype 3.3 times.

Reuse is reported separately, because rMATS-turbo can also reuse its prep files. These figures and the paragraph on thread options below were measured on December 25 with the first version of the prototype.

| Repeated work, same 6 BAMs | rMATS-turbo | Prototype |
| --- | --- | --- |
| Add a sixth sample: prep one, then merge all | 27.7 s | 4.1 s |
| Merge only, prep already done | 21.0 s | 3.2 s |
| Merge with a fixed event set | 20.8 s | 3.1 s |
| Statistics only | 17.3 s | 2.7 s |

Keeping the evidence store added no measurable time, so it pays back on its first reuse.

Thread options act on different stages. For rMATS-turbo, 4 prep threads with 1 statistics thread took 60.5 s, and 1 prep thread with 4 statistics threads took 56.6 s. Without statistics (`--statoff`) it took 19.1 s against 3.5 s.

## Why 100 times is not reachable for fresh runs

Every BAM must be decompressed once, and on real data that alone takes more than 10% of rMATS-turbo’s run time.

| Public human data, 4 BAMs, 4 threads | HepG2 | K562 |
| --- | --- | --- |
| rMATS-turbo, full run | 246.7 s | 238.9 s |
| Time a 100x design could spend | 2.5 s | 2.4 s |
| Decompression only, fastest library tested | 29.2 s | 25.2 s |
| Best possible speedup for any design that reads the BAM | 8.4x | 9.5x |
| Prototype | 6.2x | 5.8x |

The prototype is within 1.4 to 1.6 times of that ceiling, so more tuning on the same cores can add little. The synthetic files gave a ceiling of 15x to 24x, which was too hopeful, because real reads take longer to decompress.

The two data types point to different stages. On HepG2, making statistics free would gain at most 1.1x, while making read processing free would gain up to about 6x. In the synthetic reference case the limits were 2.0x and 1.5x.

**What 100x would need:** not reading the BAM again. With stored evidence, adding one sample to a large cohort could be over 100 times cheaper than rerunning everything. That gain comes from reuse, and rMATS-turbo’s prep files already provide much of it, so it is not a redesign speedup.

**Recomputing only changed genes helps less than hoped.** Adding a sample changed the events of only 77 to 121 of about 12,500 genes. But a new sample also adds counts to unchanged events, and the FDR depends on all p-values together, so most tests must still be rerun.

## How rMATS-turbo works today

| Stage (reference case, 4 threads) | rMATS-turbo 4.4.0 | Prototype |
| --- | --- | --- |
| 1. Read annotation (`parse_gtf`, line 105) | 1.3 s | 0.3 s |
| 2. Process reads, prep (`parse_bam`, 745; `locate_exon`, 434) | 12.0 s: one thread per BAM, scans all exons per read | 3.3 s: all threads share each BAM, reads with the same evidence are classified once |
| 3. Write and split text files (`save_job`, 3654; `split_sg_files_by_bam`, 3833) | 0.5 s | none: about 2 MB of evidence per sample in memory, optional checked store |
| 4. Find events (`detect_ase`, 2997) | 0.8 s, single thread | 0.15 s, genes in parallel |
| 5. Count (`count_occurrence`, 2440) | 2.4 s: every event checks its evidence once per BAM | 0.07 s: each distinct piece of evidence is checked once for all samples |
| 6. Test and build tables (`process_counts`, rmats.py 382) | 17.8 s: ten rounds of a C program and Python scripts | 2.6 s: one parallel loop, identical rows fitted once |

Line numbers are in `rMATS_pipeline/rmatspipeline/rmatspipeline.pyx` at 015c0305 unless noted.

The prototype column is from its first version (December 25).

The times in this table are from the synthetic reference case, where stages 2 and 6 take 85% of the time. On the real sets stage 2 alone takes 80% to 85%, because there are far more reads per event. Its cost is spread over string-keyed lookups, BAM record decoding, decompression and memory allocation, so no single fix removes it.

**Behaviour that must be kept:** event definitions, inclusion rules and effective lengths, one count per read per event, anchor and library rules, novel junctions, the likelihood and its stopping rule, column formats, and independent prep jobs with a later merge.

**Accidents of the current design:** ten rounds of helper scripts, text files as the in-process hand-off, a full exon scan per read, one thread per BAM (extra threads idle), and event numbers that follow a C++ hash table’s order. Event IDs are not stable: adding one sample to a cohort renumbered 53,000 to 80,000 of about 93,000 events. Match events across runs by coordinates, never by ID. The prototype reproduces the same numbering.

**Restart today:** prep files survive a failed merge and `--task inte` checks that each BAM has exactly one. It does not check their content. A run that fails during statistics can be resumed with `--task stat`.

## Correctness

The prototype reproduced every table of the baseline except late digits of p-values and FDRs.

| Check | Result |
| --- | --- |
| Two public human data sets, 602 million alignments, 4 sets of options | Same tables in every run |
| rMATS-turbo’s own tests, on this build | 39 of 39 pass, including the paired and DARTS models |
| Hand-derived truth set: 5 event types, both strands, zero coverage, reads that must be ignored | Both programs match all 24 expected rows |
| 24 combinations of options and data shapes, on seeds not used in development | All pass |
| Paired model, DARTS model and imbalance filter, 13 cases | All pass; paired and DARTS tables are byte-identical |
| Every synthetic benchmark dataset, including one held-out layout | All pass |
| Separate prep then merge, statistics only, fixed event set | Same tables as the combined run |
| 1 to 16 threads | Identical bytes |
| 40 damaged copies of a BAM file | Prototype stops with an error every time |
| 64-bit ARM Linux build under emulation, 7 cases | All pass |
| 10 deliberately corrupted results | All rejected by the comparison tool |
| Shortcut for reads with the same evidence: 20 million lookups on random genes | No difference from the full calculation |

In a typical comparison 26 of 36 files are byte-identical. The other 10 are the tables with p-values. The largest relative difference in any run was 3.5e-4, on HepG2 with novel splice sites. The gate also accepts absolute differences under 1e-6, so I compared the HepG2 set again without that allowance, and the largest difference stayed at 8.0e-5. The gate was fixed at 1e-3 before the held-out runs. That is wider than the baseline’s own 6e-5 wobble, so whether to accept it is your decision.

The new optimiser follows the same steps in one dimension, but about 10% of its searches take one or two fewer evaluations than the original. In 200,000 random problems the answers never differed by more than 7e-6.

The benchmark’s output check caught one real prototype bug: statistics-only mode did not trim untestable rows from the count files. It was fixed and has its own test. Speed work also produced two negative results. An index over evidence cut comparisons 5-fold but saved no time, because counting is already 0.07 s. Larger read buffers were slower.

## Problems found in the baseline

The pinned rMATS-turbo exits successfully on several damaged inputs and writes wrong tables. These were reproduced on synthetic data, and the prototype stops with an error in every case.

| Input problem | What rMATS-turbo 4.4.0 does |
| --- | --- |
| A BAM path does not exist | Prints one line, exits 0, and reports zero counts for that sample |
| A BAM is cut in half, or lacks its end marker | No message, exits 0, and counts whatever it could read |
| A `.rmats` prep file is cut in half | Python reports an ignored exception, exits 0, and that sample’s counts change |
| Post uses a GTF with fewer transcripts than prep | Hangs in one run and crashes in another, because stored exon numbers point outside the gene |
| Post uses a different anchor length, or the BAM was replaced after prep | No message, exits 0 |
| Post uses a different read length | Prints a warning, exits 0, and the results differ from a consistent run |
| A prep file is missing or listed twice | Correctly stops |

**P-values depend on uninitialised memory.** `l_bfgs_b_wrapper` ([rMATS\_C/src/util.c](https://github.com/Xinglab/rmats-turbo/blob/015c0305f87cdeec0edd56a99d5ab1689832fa40/rMATS_C/src/util.c#L519), work array `wa`) hands unset stack memory to the optimiser, which reads it. Filling that array with zeros changed 2,673 of 39,792 p-values, by at most 2.6e-5 relative. Filling it with ones changed 7,506, by at most 6.0e-5. No p-value crossed 0.05. Setting the array to zero is a one-line fix, but it changes output digits, so it counts as a changed result and not as a speedup.

The causes are visible in the source:

- `parse_bam` prints and returns when a BAM cannot be opened ([rmatspipeline.pyx, line 790](https://github.com/Xinglab/rmats-turbo/blob/015c0305f87cdeec0edd56a99d5ab1689832fa40/rMATS_pipeline/rmatspipeline/rmatspipeline.pyx#L790)).
- `.rmats` files hold exon numbers but no identity for the GTF, the BAM contents or the prep settings (`save_job`, line 3654).
- The return codes of the statistics, FDR and join programs are ignored ([rmats.py, lines 454 to 497](https://github.com/Xinglab/rmats-turbo/blob/015c0305f87cdeec0edd56a99d5ab1689832fa40/rmats.py#L454)).
- `--task stat` rewrites the user’s count files in place (`filter_countfile`, rmats.py line 336), so an interruption can damage them.

## Roadmap

1. **Run the Slurm kit on your own data and cluster.** Public data has passed at about 6x, so this now tests your machines and libraries. It writes a summary without names or paths.
2. **Input checks.** Stop on missing or truncated BAMs and on prep files from another GTF or other settings. This is worth doing even if nothing else is.
3. **First production change: read processing and counting**, behind a switch, with both paths compared in automated tests for one release. It should give about 3x on real data with byte-identical tables, so no p-value decision is needed yet.
4. **Statistics and tables**, which takes the total to about 6x. Decide first whether to accept the p-value tolerance; keeping the original optimiser gives 4.4x. Set the uninitialised array to zero in the same release, listed as a bug fix.
5. **Builds** for macOS and native ARM.
6. **Cohort store** (design C), only if you often add samples to large cohorts.

**Reasons to stop:** your own data shows a count or event difference that cannot be explained; the speedup on your cluster is under 3x; or you usually start from FASTQ, where alignment dominates and rMATS is not the bottleneck.

The licence allows academic and non-profit research use only. Commercial use needs an agreement with the authors, and the prototype links their optimiser source, so it carries the same terms.

## Limits of this evidence

- **Real data is two human sets** from one consortium, both paired-end, with two samples per group. Other species, single-end libraries and large cohorts were tested only on synthetic data or not at all.
- **One machine:** 4 virtual cores, 15 GB of memory. Nothing was timed beyond 4 threads, so gains on 16 or more cores are unknown.
- **FASTQ input** was tested on small samples and four chromosomes, because an index of the whole genome does not fit in this memory.
- **The paired and DARTS models** match on synthetic data but were not timed on real data. The prototype calls the same R scripts, so their own run time does not change.
- **ARM** was tested under emulation, which shows correct results but says nothing about speed. macOS was not tested.
- **The Slurm kit** passed on a one-node test cluster with the K562 data, not on a real cluster. Other checks were running at the same time, so I do not use its timings.
- **Build difference:** benchmarks used GCC 13.3 and Python 3.13. The Slurm kit builds with the project’s pinned GCC 15 and Python 3.14, and the K562 set gives the same tables with that build too.
- **Baseline version:** commit 015c0305 is tagged v4.4.0, the newest tag. The GitHub releases page could not be queried from here to confirm it is also the latest release.
- **Memory and scratch** were sampled every 50 ms, so shorter spikes are missed.
- **Effort figures** are my judgement, not measurements.

Code, raw measurements and commands are in this directory; `README.md` lists every file.
