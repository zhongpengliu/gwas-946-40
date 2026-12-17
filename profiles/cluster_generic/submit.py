"""Submit one Snakemake rule. Slurm assigns memory according to the site defaults."""
import os
import sys
from pathlib import Path

import yaml


def submit(cpus, minutes, rule, jobscript):
    if int(cpus) <= 0 or int(minutes) <= 0:
        raise ValueError("CPU count and runtime must be positive")
    site = yaml.safe_load(Path("config/config.yaml").read_text())["slurm"]
    partition = site.get("partition")
    exclude = site.get("exclude")
    if not partition and site.get("partitions"):
        limits = site["partitions"]
        limit = next((n for n in sorted(limits) if int(minutes) <= n), None)
        if limit is None:
            raise ValueError(f"No partition configured for {minutes} minutes")
        partition = limits[limit]
        if rule in site.get("extra_rules", []) and site.get("extra_partition"):
            partition += "," + site["extra_partition"]
            exclude = site.get("extra_exclude", exclude)
    options = dict(partition=partition, account=site.get("account"), qos=site.get("qos"), exclude=exclude)
    cmd = ["sbatch", "--parsable", f"--cpus-per-task={cpus}", f"--time={minutes}",
           f"--job-name=gwas_{rule}", f"--output=log/slurm-%j-{rule}.out",
           f"--error=log/slurm-%j-{rule}.err"]
    cmd.extend(f"--{key}={value}" for key, value in options.items() if value)
    os.execvp("sbatch", [*cmd, jobscript])


if __name__ == "__main__":
    submit(*sys.argv[1:])
