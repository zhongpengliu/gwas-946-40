# One shared panel for all traits. For a read-only reference derive it inside the batch.
rule gapit_hd_panel:
    input:
        script = f"{SCRIPTS}/stage01/hd_panel.py",
        core = BASE_QC,
        bed = f"{S01_OUT}/{PRE}.final_clean.bed",
        bim = f"{S01_OUT}/{PRE}.final_clean.bim",
        fam = f"{S01_OUT}/{PRE}.final_clean.fam",
    output:
        bed = HD + ".bed",
        bim = HD + ".bim",
        fam = HD + ".fam",
        qc = SCAN_QC,
    params:
        window = config["qc"]["panel_hd_ld_window"],
        step = config["qc"]["panel_hd_ld_step"],
        r2 = config["qc"]["panel_hd_ld_r2"],
    log: f"{LOG_DIR}/gapit_hd_panel.log"
    benchmark: f"{BENCH_DIR}/gapit_hd_panel.tsv"
    threads: 4
    resources:
        runtime = 60,
    shell:
        r"""
        {HOST_PY:q} {input.script:q} --plink {HOST_PLINK:q} --source {S01_OUT}/{PRE}.final_clean \
            --metrics {input.core:q} --output {HD:q} --threads {threads} --seed {SEED} \
            --window {params.window} --step {params.step} --r2 {params.r2} > {log:q} 2>&1
        """
