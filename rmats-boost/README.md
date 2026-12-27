# rMATS-turbo redesign: research package

Evidence for a decision, not a product. Compares rMATS-turbo 015c0305 (tag v4.4.0) with a prototype (`rmx`) that runs the same analysis in one process.
Benchmarks use synthetic data generated here from fixed seeds and two public ENCODE human data sets that `real/` downloads. The findings and recommendation are in [REPORT.md](REPORT.md).

Since December 27, 2026 the rMATS-turbo source around this directory is no longer the unmodified baseline. It includes the production work that followed from this research:

- **Faster BAM reading** (pull request 1): byte-identical results. `--legacy-bam-reader` runs the 4.4.0 code.
- **Faster statistics** (pull request 2): p-values within 0.001% of 4.4.0 on the public data. `--legacy-stats` runs the 4.4.0 code.
- **Faster STAR** for FASTQ input: built by `build_fast_star`, tested in [aligners/](aligners/README.md). `--star` selects another STAR.

From BAM files to final tables on 4 cores, HepG2 went from 319 to 72 s and K562 from 243 to 68 s. The research scripts here still download and use the unmodified baseline.

## Run it

    cd rmats-boost
    bash reproduce.sh /new/directory          # about 3 minutes on 4 cores: builds both programs, runs every check and a small benchmark
    bash reproduce.sh /new/directory full     # also the whole benchmark suite: about 1 hour and 12 GB of disk

Packages needed are in `environment.txt`. The directory must not exist. The last line is `ALL CHECKS PASSED`; any failure stops the script with a non-zero exit.
Expected: truth set 24 of 24 for both programs, `matrix: 24 passed, 0 failed`, `workflows: PASS`, `threads: PASS`, a speedup of about 5 to 7.
With `MODELS=1` in front, the script also checks the paired, DARTS and imbalance options. That needs R with PAIRADISE and Darts and takes about 15 minutes.
To repeat the public-data comparison, start at `real/README.md`. To test your own BAM files on a cluster, start at `slurm/README.md`.

## What is here

| Path | Content |
|---|---|
| `REPORT.md` | recommendation, design comparison, measurements, baseline problems, roadmap |
| `reproduce.sh` | the one command above. Clones the baseline from Xinglab/rmats-turbo; set `UPSTREAM=/path/to/clone` to use a local clone |
| `prototype/` | `rmx` source (C++17, about 1,000 dense lines), Makefile, `tests/` with the evidence-key and optimiser checks. Links L-BFGS-B from the baseline build |
| `generator/` | synthetic annotation and BAM generator; `make_dataset.sh` makes one dataset |
| `truth/` | hand-derived expected counts for all event types on both strands |
| `compare/compare_outputs.py` | compares two result directories; the tolerance is stated in its help text |
| `verify/` | `truth.sh`, `matrix.sh` (24 option and data cases), `workflows.sh` (split runs, 10 corrupted results, damaged inputs), `threads.sh` (1 to 16 threads, 40 damaged BAM copies), `models.sh` (paired, DARTS, imbalance), `arm.sh` (ARM build under emulation), `uninitialised.sh` (baseline p-values against stack contents) |
| `bench/` | `measure.py` (time, memory, scratch), `suite.py`, `reuse.py`, `growth.py`, `decode_floor.cpp`, `hybrid.sh` (design A), `complexity.py`, `make_data.sh`, `summarise.py` |
| `real/` | downloads two public human data sets, checks them, and runs both programs on them |
| `aligners/` | comparison of aligners for FASTQ input |
| `slurm/` | validation kit for a Linux Slurm cluster |
| `results/real.jsonl`, `real_summary.tsv`, `real_k562.log`, `real_split_prep.log` | public-data measurements and comparisons |
| `results/raw_v2.jsonl`, `summary_v2.tsv` | synthetic benchmarks with the current prototype |
| `results/raw.jsonl`, `summary.tsv`, `reuse.jsonl`, `extra.jsonl` | the same with the first version of the prototype (December 25), including reuse, thread-option and design A runs that were not repeated |
| `results/` other files | check logs, decompression floor, cohort growth, code size, Slurm test summaries (synthetic, and K562 while other checks were running, so its timings are not representative) |

## Notes

- Prototype options are those of rMATS-turbo, including FASTQ input (it calls STAR) and the paired and DARTS models (it calls rMATS-turbo's R scripts from the baseline build; set `RMATS_R` to use another copy), plus `--solver scalar|legacy` (legacy uses the baseline's own optimiser code), `--count-mode matrix|index` and `--keep-store`.
- In the public data the original version of the reader is labelled `hepg2_v1_reader`; every other row uses the current one.
- Counts, events, IDs, lengths and PSI values must match exactly. P-values and FDRs may differ by 1e-3 relative or 1e-6 absolute, and no event may cross FDR 0.01, 0.05 or 0.1.
- In `raw.jsonl`, first repeats and later repeats used prototype builds that differ only in the statistics-only mode, which that file times only through `hybrid` rows (all measured with the later build).
- `peak_scratch_mb` and `wchar_mb` are sampled and can miss the last files written by a short run; `end_bytes_mb` is exact.
- rMATS-turbo is free for academic and non-profit research only. The prototype links its source, so the same terms apply.
