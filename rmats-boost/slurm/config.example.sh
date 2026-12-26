# Copy to config.sh, edit, and keep it private: it names your data. Nothing in the kit writes to these inputs.
MANIFEST=/path/to/manifest.tsv          # sample <TAB> group(1|2) <TAB> /absolute/path.bam   (see manifest.example.tsv)
GTF=/path/to/annotation.gtf             # uncompressed, the one used for alignment
READ_LENGTH=101
READ_TYPE=paired                        # paired | single
EXTRA=""                                # further rMATS options, for example: --libType fr-firststrand --variable-read-length
RUN_ROOT=/scratch/you/rmats_check       # a directory that does NOT exist yet; every write goes below it
ENV_PREFIX=/scratch/you/rmats_env       # environment made by 0_setup.sh (outside RUN_ROOT so it can be reused)
RMATS_SRC=/scratch/you/rmats-turbo-015c0305   # baseline copy made by 0_setup.sh; the prototype is built next to the kit copy
CPUS=8
REPEATS=3
SBATCH_ARGS=""                          # site options, for example: --partition=short --account=mylab
