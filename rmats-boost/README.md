# rMATS-turbo redesign: research package

Evidence for a decision, not a product. Compares rMATS-turbo 015c0305 (tag v4.4.0) with a prototype (`rmx`) that computes the same unpaired analysis in one process.
All data is synthetic and generated here from fixed seeds. The findings and recommendation are in [REPORT.md](REPORT.md).

This directory is the only change on its branch: the rMATS-turbo source around it is the unmodified baseline commit 015c0305.

## Run it

    cd rmats-boost
    bash reproduce.sh /new/directory          # about 3 minutes on 4 cores: builds both programs, runs every check and a small benchmark
    bash reproduce.sh /new/directory full     # also the whole benchmark suite: about 1 hour and 12 GB of disk

Packages needed are in `environment.txt`. The directory must not exist. The last line is `ALL CHECKS PASSED`; any failure stops the script with a non-zero exit.
Expected: truth set 24 of 24 for both programs, `matrix: 24 passed, 0 failed`, `workflows: PASS`, a speedup of about 5 to 7.
To test your own BAM files on a cluster, start at `slurm/README.md`.

## What is here

| Path | Content |
|---|---|
| `REPORT.md` | recommendation, design comparison, measurements, baseline problems, roadmap |
| `reproduce.sh` | the one command above. Clones the baseline from Xinglab/rmats-turbo; set `UPSTREAM=/path/to/clone` to use a local clone |
| `prototype/` | `rmx` source (C++17, about 900 dense lines), Makefile, `tests/` with the evidence-key and optimiser checks. Links L-BFGS-B from the baseline build |
| `generator/` | synthetic annotation and BAM generator; `make_dataset.sh` makes one dataset |
| `truth/` | hand-derived expected counts for all event types on both strands |
| `compare/compare_outputs.py` | compares two result directories; the tolerance is stated in its help text |
| `verify/` | `truth.sh`, `matrix.sh` (24 option and data cases), `workflows.sh` (split runs, 10 corrupted results, damaged inputs), `uninitialised.sh` (baseline p-values against stack contents) |
| `bench/` | `measure.py` (time, memory, scratch), `suite.py`, `reuse.py`, `growth.py`, `decode_floor.cpp`, `hybrid.sh` (design A), `complexity.py`, `make_data.sh`, `summarise.py` |
| `slurm/` | validation kit for a Linux Slurm cluster |
| `results/raw.jsonl`, `reuse.jsonl`, `extra.jsonl` | every individual measurement; `summary.tsv` has medians and ranges |
| `results/` other files | check logs, decompression floor, cohort growth, code size, Slurm test summary |

## Notes

- Prototype options are those of rMATS-turbo plus `--solver scalar|legacy` (legacy uses the baseline's own optimiser code), `--count-mode matrix|index` and `--keep-store`.
- Not implemented: FASTQ input, `--paired-stats`, `--darts-model`, `--imbalance-ratio`. They stop with an error.
- Counts, events, IDs, lengths and PSI values must match exactly. P-values and FDRs may differ by 1e-3 relative or 1e-6 absolute, and no event may cross FDR 0.01, 0.05 or 0.1.
- In `raw.jsonl`, first repeats and later repeats used prototype builds that differ only in the statistics-only mode, which that file times only through `hybrid` rows (all measured with the later build).
- `peak_scratch_mb` is sampled and can miss the last files written; `end_bytes_mb` and `wchar_mb` are exact.
- rMATS-turbo is free for academic and non-profit research only. The prototype links its source, so the same terms apply.
