# Use Stage 12 and 04 for the fixed audit, plus the Stage 08 rebuilt overlaps.
# Stage 13 is independent. Each region uses its original representative.
rule s14_audit_robustness:
    input:
        impl = f"{SCRIPTS}/stage14/audit_robustness.py",
        sensitivity = f"{SCRIPTS}/stage14/model_sensitivity.py",
        comparisons = expand(f"{T_S08}/Fast3_Sensitivity.tsv",trait=GWAS_TRAITS),
        summary = f"{OUT}/{SUMMARY}_Pipeline_Summary.{DOWNSTREAM_TAG}.tsv",
        master = f"{OUT}/{SUMMARY}_Master_QTL_Summary.{DOWNSTREAM_TAG}.tsv",
        qc = f"{S04_OUT}/gwas_lambda_qc.tsv",
    output:
        models = f"{OUT}/{SUMMARY}_Model_Sensitivity.{DOWNSTREAM_TAG}.tsv",
        audit = f"{OUT}/{SUMMARY}_Tier_Robustness.{DOWNSTREAM_TAG}.tsv",
    log:
        f"{LOG_DIR}/stage14/robustness_{DOWNSTREAM_TAG}.log",
    threads: min(12, max(2, len(GWAS_TRAITS)))
    resources:
        mem_mb = 4000,
        runtime = 30,
    shell:
        r"""
        set -euo pipefail
        mkdir -p $(dirname {log})
        {HOST_PY} {input.impl:q} --workers {threads} --master-qtl {input.master} --lambda-qc {input.qc} \
            --out-tsv {output.audit} > {log} 2>&1
        {HOST_PY} {input.sensitivity:q} --master {input.master:q} --summary {input.summary:q} \
            --tag {DOWNSTREAM_TAG:q} --out {output.models:q} >> {log} 2>&1
        """
