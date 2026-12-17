# gwas-946-40: Multi-Model Rice GWAS & Downstream Fine-Mapping Pipeline

**v3.5.0** · [中文升级、测试和验收指南](docs/release-3.5.0.md)

Version 3.5.0 rechecks evidence against observed genotypes for each trait, validates upstream model outputs and links publication tables to run manifests. Upgrade in an isolated project and output directory. A new downstream tag still shares Stages 01–07.

A reproducible Snakemake + Slurm pipeline for **946 rice accessions before QC × 40 agronomic, grain-quality, abiotic-stress, and disease-resistance traits**, combining single-locus LMMs, multi-locus GWAS, haplotype/epistasis scans, gene-level MAGMA, SuSiE statistical fine-mapping, SnpEff functional annotation, and multi-tier QTL auditing (Stages 01–14).

---

## Pipeline Architecture (Stages 01–14)

| Stage | Module / Rule | Core Tools & Purpose |
|---:|---|---|
| **01** | `workflow/rules/stage01_genotype_qc.smk` | PLINK 1.9 sample & selfing-species SNP QC, effective marker count ($M_{\text{eff}}$) & Bonferroni thresholds |
| **02** | `workflow/rules/stage02_phenotype_model.smk` | Align precomputed phenotypes and audit supplied H². Optional upstream BLUP scripts in (`workflow/scripts/phenotype_curation/`) |
| **03** | `workflow/rules/stage03_structure_ld.smk` | PCA, ADMIXTURE subpopulation inference, PopLDdecay genome-wide LD decay |
| **04** | `workflow/rules/stage04_single_locus_lmm.smk` | **Camp A** Single-locus LMMs: GEMMA, rMVP MLM, EMMAX+PCA, EMMAX ($\lambda_{\text{GC}}$ QC) |
| **05** | `workflow/rules/stage05_multilocus_gwas.smk` | **Camp B** Multi-locus models: rMVP FarmCPU, BLINK, 3VmrMLM/FAST3-QTN, BLUPmrMLM |
| **06** | `workflow/rules/stage06_haplotype_interaction.smk` | Optional haplotype-based BPEA (`no_bpea` / `with_bpea` isolated downstream) & REMMAX epistasis |
| **07** | `workflow/rules/stage07_genomewide_magma.smk` | MSU7 GFF3 gene mapping & genome-wide MAGMA gene-level association + FDR |
| **08** | `workflow/rules/stage08_consensus_intervals.smk` | Trait-specific genotype checks and direct lead LD support for Tier 1 and inter-chromosomal LD (`WARN_InterChrLD`) filtering |
| **09** | `workflow/rules/stage09_statistical_finemap.smk` | Conditional LMM, local LD blocks, SuSiE-inf PSD 95% credible sets |
| **10** | `workflow/rules/stage10_functional_multiomics.smk` | SnpEff functional effect annotation (MSU7) & multi-omics/RicePilaf summarization |
| **11** | `workflow/rules/stage11_gene_haplotype_valid.smk` | 4-dimensional gene triangulation & QK-adjusted gene haplotype validation |
| **12** | `workflow/rules/stage12_final_delivery.smk` | Master 40-trait QTL aggregation, publication figures, and delivery manifest |
| **13** | `workflow/scripts/stage13/` | Publication synthesis, shared regions, descriptive allele scores and bilingual methods |
| **14** | `workflow/rules/stage14_robustness.smk` | Fixed-region Tier 1 sensitivity to LD, QC and individual model omission |

---

## Repository Structure

```text
gwas-946-40/
├── Snakefile                  # Main Snakemake entry point
├── config/config.yaml         # Pipeline parameters, thresholds & resource settings
├── env/                       # Environment setup & verification scripts
├── profiles/cluster_generic/  # Snakemake Slurm cluster submission profile
├── slurm/                     # Slurm sbatch entry scripts (no_bpea / with_bpea / Stage 13)
├── workflow/
│   ├── rules/                 # Snakemake rules (stage01–stage12, stage14 + common.smk)
│   └── scripts/               # Stage-specific Python, R, and Bash scripts + phenotype curation & Stage 13
├── plotting/                  # Self-service YAML + CLI modular GWAS plotting engine (v2)
│   ├── run_plots.py           # 5-module engine (Tier 1/2/3 color+marker encoding, skyline collision avoidance, // broken Y)
│   ├── plot_config.yaml       # User-editable trait, tier, model & plot toggles
│   ├── run_on_slurm.sh        # One-command Slurm compute-node launcher
│   ├── pull_plots_from_yazhou.sh
│   └── 00_自主可控绘图流程使用指南.md
└── docs/
    └── rice_gwas_946_workflow_documentation.html   # Interactive HTML technical workflow documentation
```

---

## Quick Start (Slurm HPC)

1. **Configure paths & software** in `config/config.yaml` and verify environments:
   ```bash
   mkdir -p log
   bash env/check_env.sh config/config.yaml --use-bpea false
   snakemake --profile profiles/cluster_generic -n --config use_bpea=false downstream_tag=v350_no_bpea -- all
   ```
2. **Run the full pipeline (`no_bpea` default version)** via Slurm:
   ```bash
   sbatch slurm/submit_pipeline.sbatch all --config use_bpea=false downstream_tag=v350_no_bpea
   ```
3. **Run the optional `with_bpea` isolated downstream branch**:
   ```bash
   sbatch slurm/submit_pipeline_bpea.sbatch all --config use_bpea=true downstream_tag=v350_with_bpea
   ```
4. **Run Stage 13 publication synthesis after the matching all job succeeds**:
   ```bash
   sbatch slurm/submit_stage13.sbatch v350_no_bpea
   ```
5. **Run the self-service modular plotting pipeline (`plotting/`, YAML + CLI override)** for any trait subset without rerunning GWAS:
   ```bash
   # List all 40 valid trait IDs & indices
   bash plotting/run_on_slurm.sh --list-traits

   # Run from plotting/plot_config.yaml
   bash plotting/run_on_slurm.sh

   # Or override traits, tiers, model, and modules directly from CLI
   bash plotting/run_on_slurm.sh \
     --job-name my_xoo_4races \
     --traits 36-39 \
     --tiers 1,2,3 \
     --model gemma_lmm \
     --plots phenotype,manhattan,grid,model_compare,locus
   ```
   See `plotting/00_自主可控绘图流程使用指南.md` for full parameter documentation (distinct Tier 1 ★ / Tier 2 ◆ / Tier 3 ▲ / InterChr-LD ✖ markers, trait-matched known-gene filtering, pixel-exact skyline collision avoidance, and automatic `//` broken Y-axis).

> **Note**: Raw genotypes (`.vcf.gz` / PLINK `.bed/.bim/.fam`), phenotype tables, and intermediate GWAS summary statistics (`output/`, `resources/`) are excluded via `.gitignore`.
