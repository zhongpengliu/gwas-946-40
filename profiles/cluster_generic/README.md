# Yazhou Slurm controller

Run from the project root named in `config/config.yaml`. Create `log/` before
submission so Slurm can open the controller log. The bootstrap interpreter
uses the site Python or `python3` and requires PyYAML. Override it with
`GWAS_BOOTSTRAP_PYTHON` when needed.

```bash
mkdir -p log
snakemake --profile profiles/cluster_generic -n --config use_bpea=false downstream_tag=v350_no_bpea -- all
sbatch slurm/submit_pipeline.sbatch all --config use_bpea=false downstream_tag=v350_no_bpea
```

Use `submit_pipeline_bpea.sbatch` and a distinct tag for the BPEA branch.
Both launchers accept individual arguments or one quoted options string.
The controller combines configuration groups and rejects conflicting values.
Keep site paths and tools in `config/config.yaml` so the preflight and
workflow use the same installation.

The profile tracks dates, input lists, parameters, rule code and software
environment metadata. A first run after an upgrade may include upstream work.
Review the dry-run before submitting. Each submission writes a separate
`Stage00_Env/env_versions.*.json` under the configured output root. Stage 12
receives that file as an input, so its delivery and dependent summaries can
refresh even if the scans are current. Direct Snakemake runs leave this field
unrecorded unless given an explicit `env_versions_file` snapshot.

The status helper tolerates short accounting delays and stops with a
diagnostic after four inconclusive attempts. Verify scheduler records before
resubmission if a controller loses contact with Slurm.
