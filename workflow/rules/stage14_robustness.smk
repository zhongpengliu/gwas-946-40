# This tabular audit depends only on Stage 12 and Stage 04.
# Publication rendering (Stage 13) can run separately after rule all.
rule s14_audit_robustness:
    input:
        impl = f"{SCRIPTS}/stage14/audit_robustness.py",
        master = f"{OUT}/{SUMMARY}_Master_QTL_Summary.{DOWNSTREAM_TAG}.tsv",
        qc = f"{S04_OUT}/gwas_lambda_qc.tsv",
    output:
        audit = f"{OUT}/{SUMMARY}_Tier_Robustness.{DOWNSTREAM_TAG}.tsv",
    log:
        f"{LOG_DIR}/stage14/robustness_{DOWNSTREAM_TAG}.log",
    threads: 1
    resources:
        mem_mb = 4000,
        runtime = 30,
        cpus_per_task = 1,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        {HOST_PY} {input.impl} --master-qtl {input.master} --lambda-qc {input.qc} \
            --out-tsv {output.audit} > {log} 2>&1
        """
