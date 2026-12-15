Use `--profile profiles/cluster_generic` on Yazhou.
A profile named `slurm` engages the Slurm executor plugin which can stall on this cluster;
`cluster-generic` + short `submit.sh`/`status.sh` is verified reliable on Snakemake 8.18.2.
