# rMATS-turbo redesign: evidence and recommendation

December 25, 2026. Tables replace the chart and diagram of the original document.

## Recommendation

**Build the single-process redesign (design B below), and start with its statistics stage. Drop 100x as a target for fresh runs.** On synthetic data the working prototype was 5.0 to 7.0 times faster than rMATS-turbo 4.4.0 from BAM files to final tables. It used 47% to 66% less memory and wrote no intermediate files.

- **Results are the same in substance.** Every event, ID, count, length, PSI value and row order matched in all tests. P-values and FDRs matched within 0.03%, and no event crossed FDR 0.01, 0.05 or 0.1.
- **Part of the speed depends on that tolerance.** With the original optimiser kept inside the new design, the speedup is 2.4 times and p-values agree more closely.
- **What limits it now is reading BAM files.** Decompression alone takes 1.5 s of the prototype’s 6.4 s, and its share grows with depth.
- **The most useful next experiment** is the Slurm kit on your real BAM files. It is the test most likely to change this recommendation, because everything here is synthetic.
- **rMATS-turbo 4.4.0 needs care today.** It can finish normally with wrong counts when a BAM or prep file is damaged. See Problems found in the baseline.

## Designs compared

Design B is the best trade. Design A is a safe first step on the way to it, and design C is worth adding only for growing cohorts.

- **A, conservative:** keep the current read processing and counting, and replace the ten rounds of statistics and table scripts with one program.
- **B, substantial:** one program from BAM to tables, with compact evidence in memory and an optional checked store per sample.
- **C, radical:** B plus a permanent evidence store for a cohort, so each BAM is read only once. Skipping BAM files entirely, with the aligner emitting evidence, is a further step that was not tested.

| Target | A: new statistics stage | B: single process | C: cohort evidence store |
| --- | --- | --- | --- |
| 100x faster | 1.5x, measured | 5.0x to 7.0x, measured | 6.7x when adding a sample, like for like; 8.5x against a full rerun, measured |
| 50 to 70% less complexity | Small reduction, estimated | About 34% less code by token count, with features still missing | Less reduction than B, estimated |
| 70% less memory | 1% less, measured | 47% to 66% less, measured | 57% less in the merge step, measured |
| 90% less intermediate disk | None, measured | 100% less, or 85% less with the store kept, measured | 85% less, measured |
| Better scaling | Statistics stage only | All stages use all threads: 2.5x on 4 threads against 2.3x | As B, and prep runs once per sample |
| Simpler install | About the same | Two fewer build systems if finished; needs one small extra library | As B |
| Same results | Yes, p-values within 0.03% | Yes, p-values within 0.03%; stops on damaged input | As B; store checks GTF, BAM and settings |
| Effort, my estimate | 2 to 4 weeks | 3 to 5 months | 2 to 3 months after B |
| Compatibility | Drop-in | Same options and tables; prep files differ | New store to manage |
| Portability | Same as today | Linux tested; macOS and ARM untested | As B |
| Maintenance risk | Low | Medium: one C++ code base, new optimiser code to own | Medium to high: stored data needs version rules |
| Confidence | High | High on synthetic data, medium on real data | Medium |

**Complexity did not meet the target.** With comments removed, rMATS-turbo’s own code is 5,689 lines and 46,785 tokens. The prototype has 16% of the lines but 66% of the tokens, because its lines are dense. It also lacks FASTQ input, the paired and DARTS models and `--imbalance-ratio`. Lines alone would overstate the gain. The structural gains are real: 1 program instead of 8, and no text files passed between stages.

## Measured speed, memory and disk

| Workload (4 threads, median of 3) | rMATS-turbo 4.4.0 | Prototype | Speedup |
| --- | --- | --- | --- |
| Reference: 6 BAMs, 1M pairs each | 35.1 s | 6.4 s | 5.5x |
| 0.25M pairs per BAM | 16.1 s | 2.9 s | 5.5x |
| 4M pairs per BAM | 83.2 s | 14.4 s | 5.8x |
| Few isoforms | 24.8 s | 4.3 s | 5.8x |
| Many isoforms | 51.9 s | 9.4 s | 5.5x |
| 2 BAMs | 14.4 s | 2.0 s | 7.0x |
| 6 BAMs, replicate series | 31.2 s | 5.3 s | 5.9x |
| 12 BAMs | 50.5 s | 9.6 s | 5.3x |
| Held-out layout | 35.8 s | 6.8 s | 5.2x |

Synthetic data, 4 cores at 2.3 GHz, warm file cache. Seconds from BAM and GTF to final tables.

In the reference case the three runs spanned 34.1 to 35.6 s for rMATS-turbo and 6.3 to 6.6 s for the prototype. With an empty file cache the result was the same (two runs each: 31.7 and 35.3 s against 5.9 and 6.1 s). Memory, disk and time below come from the same runs.

| Reference case, 6 BAMs, 95,125 events | rMATS-turbo | Prototype | Change |
| --- | --- | --- | --- |
| Peak memory, all processes | 372 MB | 128 MB | 66% less |
| Total written to disk | 111.5 MB | 26.7 MB | 76% less |
| Written beyond the final tables | 84.8 MB | 0 MB | none left |
| Per-sample evidence, if kept for reuse | 53.6 MB | 8.0 MB | 85% less |
| CPU time | 96.9 s | 21.9 s | 4.4x less |
| 1 thread | 80.2 s | 16.0 s | 5.0x faster |
| 4 threads | 35.1 s | 6.4 s | 5.5x faster |

Memory savings ranged from 47% (many isoforms) to 66%. Going from 1 to 4 threads sped rMATS-turbo up 2.3 times and the prototype 2.5 times.

Reuse is reported separately, because rMATS-turbo can also reuse its prep files.

| Repeated work, same 6 BAMs | rMATS-turbo | Prototype |
| --- | --- | --- |
| Add a sixth sample: prep one, then merge all | 27.7 s | 4.1 s |
| Merge only, prep already done | 21.0 s | 3.2 s |
| Merge with a fixed event set | 20.8 s | 3.1 s |
| Statistics only | 17.3 s | 2.7 s |

Keeping the evidence store added no measurable time, so it pays back on its first reuse.

Thread options act on different stages. For rMATS-turbo, 4 prep threads with 1 statistics thread took 60.5 s, and 1 prep thread with 4 statistics threads took 56.6 s. Without statistics (`--statoff`) it took 19.1 s against 3.5 s.

## Why 100 times is not reachable for fresh runs

Every BAM must be decompressed once, and that alone takes more than 1% of rMATS-turbo’s run time.

| 6 BAMs, 4 threads | 1M pairs each | 4M pairs each |
| --- | --- | --- |
| rMATS-turbo, full run | 35.1 s | 83.2 s |
| Time a 100x design could spend | 0.35 s | 0.83 s |
| Decompression only, fastest library tested | 1.45 s | 5.57 s |
| Best possible speedup for any design that reads the BAM | 24x | 15x |
| Prototype | 5.5x | 5.8x |

The ceiling falls as depth grows. Each extra million read pairs costs rMATS-turbo 2.06 s, the prototype 0.37 s and decompression 0.23 s. So for deep data the ceiling is about 9x on the same cores, and the prototype is within 1.6x of it.

Fixing one stage is not enough. With statistics made free, the reference case could be at most 2.0x faster. With read processing made free, at most 1.5x.

**Extrapolated, not measured:** six BAMs of 50 million pairs would take about 11 minutes with rMATS-turbo and 2 minutes with the prototype on this 4-core machine.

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

Stages 2 and 6 take 85% of the time in the reference case. With 4 times the reads, stage 2 alone takes 59%. Its cost is spread over string-keyed lookups, BAM record decoding, decompression and memory allocation, so no single fix removes it.

**Behaviour that must be kept:** event definitions, inclusion rules and effective lengths, one count per read per event, anchor and library rules, novel junctions, the likelihood and its stopping rule, column formats, and independent prep jobs with a later merge.

**Accidents of the current design:** ten rounds of helper scripts, text files as the in-process hand-off, a full exon scan per read, one thread per BAM (extra threads idle), and event numbers that follow a C++ hash table’s order. Event IDs are not stable: adding one sample to a cohort renumbered 53,000 to 80,000 of about 93,000 events. Match events across runs by coordinates, never by ID. The prototype reproduces the same numbering.

**Restart today:** prep files survive a failed merge and `--task inte` checks that each BAM has exactly one. It does not check their content. A run that fails during statistics can be resumed with `--task stat`.

## Correctness

The prototype reproduced every table of the baseline except late digits of p-values and FDRs.

| Check | Result |
| --- | --- |
| rMATS-turbo’s own tests, on this build | 39 of 39 pass, including the paired and DARTS models |
| Hand-derived truth set: 5 event types, both strands, zero coverage, reads that must be ignored | Both programs match all 24 expected rows |
| 24 combinations of options and data shapes, on seeds not used in development | All pass |
| Every benchmark dataset, including one held-out layout | All pass |
| Separate prep then merge, statistics only, fixed event set | Same tables as the combined run |
| 1 against 4 threads | Identical bytes |
| 10 deliberately corrupted results | All rejected by the comparison tool |
| Shortcut for reads with the same evidence: 20 million lookups on random genes | No difference from the full calculation |

In a typical comparison 26 of 36 files are byte-identical. The other 10 are the tables with p-values. The largest relative difference in any run was 3.0e-4, on an FDR near 0.052. The gate also accepts absolute differences under 1e-6, so I checked very small p-values separately in the reference case: all 1,794 below 1e-6 agreed within 1e-5 relative. The gate was fixed at 1e-3 before the held-out runs. That is wider than the baseline’s own 6e-5 wobble, so whether to accept it is your decision.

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

1. **Run the Slurm kit on real data.** It compares both programs on your BAM files and writes a summary without names or paths. Go on only if it passes and the speedup is at least 3x.
2. **First production change: the statistics and table stage (design A).** It is the largest single cost in the reference case, has the clearest interface, and gives 1.5x on its own. Decide first whether to accept the p-value tolerance. Set the uninitialised array to zero and check program return codes in the same release, listed as bug fixes.
3. **Input checks.** Stop on missing or truncated BAMs and on prep files from another GTF or other settings. This is worth doing even if nothing else is.
4. **Read processing and counting (rest of design B),** behind a switch, with both paths compared in automated tests for one release.
5. **Missing features:** paired and DARTS models, `--imbalance-ratio`, FASTQ input, macOS and ARM builds.
6. **Cohort store (design C),** only if you often add samples to large cohorts.

**Reasons to stop:** the real-data comparison shows a count or event difference that cannot be explained; the speedup on real data is under 3x; you or reviewers need p-values identical to the last digit, which leaves 2.4x; or alignment dominates your total time, so rMATS is not the bottleneck.

The licence allows academic and non-profit research use only. Commercial use needs an agreement with the authors, and the prototype links their optimiser source, so it carries the same terms.

## Limits of this evidence

- **All data is synthetic.** Real BAMs have varied sequences, qualities and tags, more junction noise and very uneven expression. Expect different ratios.
- **One machine:** 4 virtual cores, 15 GB of memory. Nothing was measured beyond 4 threads, 12 BAMs or 4 million pairs per BAM.
- **FASTQ input through STAR was not run.** Alignment is outside the redesign, but it would shrink the overall gain for people who start from FASTQ.
- **The paired and DARTS models** were tested only with rMATS-turbo’s own tests, and were not timed or rebuilt.
- **The Slurm kit** passed on a one-node test cluster with synthetic data, not on a real cluster.
- **Build difference:** benchmarks used GCC 13.3 and Python 3.13. The Slurm kit builds with the project’s pinned GCC 15 and Python 3.14, and passes there too.
- **Baseline version:** commit 015c0305 is tagged v4.4.0, the newest tag. The GitHub releases page could not be queried from here to confirm it is also the latest release.
- **Memory and scratch were sampled** every 50 ms, so shorter spikes are missed.
- Effort figures are my judgement, not measurements.

Code, raw measurements and commands are in this directory; `README.md` lists every file.
