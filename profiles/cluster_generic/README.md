# v4.6.0 的 Slurm 提交方式

从仓库根目录逐阶段运行 [slurm/stage.sbatch](../../slurm/stage.sbatch)。00 执行环境检查，01 至 14 由 Snakemake 仅读取所选阶段的规则。15 在主控分配内按性状并行绘图，不提交子作业。只想查看任务时，直接执行 `~/miniconda3/bin/python3 gwas.py step height_01 04 --dry-run`。通过 sbatch 传入 `--dry-run` 仍会创建一个主控作业，但不提交计算子作业。

- 主控使用 Slurm 默认账号、分区和 QOS，申请 2 核，限时 12 小时。可在 sbatch 命令中显式改动主控参数。主控需要等所有子作业退出，时限应包含排队时间。
- 子作业按本批 `config/config.yaml` 中的 slurm 选项申请。固定 partition 优先，其次按 runtime 分钟数选分区。仅 extra_rules 指定的规则可增加 extra_partition。迁移站点时核对分区表、排除节点、账号、QOS 以及 Slurm 的 PATH。
- 主控与子作业都省略内存请求，未使用 `--mem=0`。规则里的 mem_mb 是 Snakemake 内部资源值，不传给 sbatch。站点可按 CPU 数量计算默认额度。省略内存参数不能保证作业会随用量扩容。用 `sacct -j 作业号 -o JobID,State,ReqMem,AllocCPUS,MaxRSS,Elapsed` 核对实际分配和用量。
- 崖州湾默认设置每个子作业最多 12 线程，保留同阶段的多作业并行。此前四性状 rMVP MLM 的内存峰值约 34 GiB，当地每 CPU 默认分配 3860 MiB，12 核合计约 45 GiB。实际额度以当时的 Slurm 配置为准。降至 8 核可能不足。资源宽裕时在站点副本中调高 max_threads，设为 null 时沿用各规则原始线程数。新建批次时传入 --site config/site.local.yaml，不要直接修改已初始化的批次。
- MAGMA 每个性状默认按染色体最多并行 12 个进程，每个进程内部的数学库设为 1 线程。GEMMA、EMMAX 和全基因组 LD 衰减采用相同的并行上限。LD 衰减的进程数和各染色体完成情况见 `log/stage03/s03_poplddecay.log`。减少并发时，后启动的染色体会延长总用时，需核对 4 小时子作业时限。质控和部分区间分析使用 8 或 10 核，便于在可申请内存较少的节点分批运行。00 使用主控作业的核数，建议显式给 8 核。
- 在单个计算节点内验证小数据时，可以使用 `sbatch --cpus-per-task=8 slurm/stage.sbatch height_01 04 --local 8`。此时 Snakemake 在主控的 8 核内执行该阶段，不再提交子作业。Slurm 作业内的 `--local` 不能大于每任务分配的 CPU 数。不要在登录节点直接执行耗时的本地计算。
- Snakemake 采用 greedy 调度。查询状态遇到短暂的计费延迟会重试，持续查不到作业时停止并报错。检查主控的 `slurm-作业号.out`、批次内的 `log/slurm-*` 和阶段日志。
