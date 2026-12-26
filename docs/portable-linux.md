# 在独立 Linux 站点部署 v4.9.1

首次部署需要已获授权的软件、参考数据和基因型。部署完成后，同一面板的定量表型通常只换 TSV 和批次名。工作流使用 Linux、Bash、支持 fork 的 R、Conda 和能执行 SIF 的 Singularity 或 Apptainer。Slurm 为可选项。macOS、原生 Windows 和其他参考基因组未经全流程验证。

## 准备工具

从未使用过的文件夹开始。下例以 /data/rice 为资源根目录，项目和输入均位于容器的绑定范围内。

```bash
# 在新目录克隆交付的 Git 包，核对标签后再填写站点路径。
git clone --branch general-v4.9.1 /data/rice/gwas-946-40-v4.9.1.bundle /data/rice/gwas-4.9.1
cd /data/rice/gwas-4.9.1
git describe --tags --exact-match
cp -n config/linux.example.yaml /data/rice/site.yaml
```

站点管理员通常只需填写 [示例配置](../config/linux.example.yaml) 中的路径。相对路径以该 YAML 所在目录为准，命令行提供的路径以执行目录为准。Conda 环境可以填写名字或路径。容器命令选 `singularity` 或 `apptainer`，须位于执行节点的 PATH。使用单个绝对目录绑定项目、输入和参考文件，避免路径含空格或特殊字符。分析和绘图可使用同一个 Python。专用绘图环境请填写实际虚拟环境内的 python3 路径。

`site_only: true` 仅替换部署项，不继承崖州湾的路径或分区。它保留本版默认统计设置。要调整模型开关，改用 [完整配置](../config/config.yaml) 的独立副本并逐项核实。默认配置中的计算站点路径只适用于已准备好这些资源的账号。

| 组件 | 复现环境与要求 |
|---|---|
| Python | 分析及绘图用 Python 3.13.2，直接依赖见 [linux-python.txt](../env/linux-python.txt)。工作流引擎单用 Python 3.11.15，见 [linux-workflow.txt](../env/linux-workflow.txt)。清单记录实测的直接依赖，未锁定系统库和传递依赖。 |
| 主机 | PLINK 1.90b7.2、Git、Bash、GNU 工具、Poppler 的 pdfinfo 和 pdftotext。容器入口在崖州湾使用 Apptainer 1.4.5 及其 singularity 兼容命令。 |
| SIF | bcftools 1.19 与 bgzip、PLINK 1.90b4.6、GEMMA 0.98.5、EMMAX、MAGMA 1.10、ADMIXTURE、PopLDdecay、LDBlockShow、Java 和 /opt/snpEff/snpEff.jar 5.2a。R 4.2.3 使用 rMVP 1.0.6、data.table 1.15.2、bigmemory 4.6.1 和绘图依赖。完整工具探测见 [Stage00](../env/check_env.py)。 |
| 模型环境 | BLUPmrMLM 使用 R 4.3.3、gaston 1.6、abess 0.4.10、mrMLM 5.1.1。仅额外启用 Fast3 时需要 Fast3VmrMLM 3.0 的对应接口。BLINK 和 MLMM 共用独立 R 4.4.3 和 GAPIT 4.1.0、BEDMatrix 2.0.4、data.table。Stage00 检查 mlmm_cof 接口。REMMAX 需要 GMAT。 |
| 注释和计算 | 同一组装的 FASTA、GFF3、染色体对应表及 SuSiE-inf 源码。使用四维模式时还需要 RicePilaf 程序、适配的日本晴坐标和网络数据及可导入其依赖的 Python。可选 BPEA 需完整运行库。 |
| 基因型 | `panel_dir` 下包含 Stage01_GenotypeQC 和 Stage03_StructureLD。清单见 [面板校验](../workflow/scripts/stage03/panel.py)。原始未填补分型、样本 FORMAT/DP、索引与面板统计要保留。没有现成面板时用原始 VCF 与样本清单重新生成。 |

不得把不同材料顺序的协变量、亲缘矩阵、VCF 或参考基因组混用。参考面板旁的 annotation/samples.tsv 和 annotation/known_genes.tsv 为选填材料。没有亚种注释时 ADMIXTURE 分组保留原标签，不能替代籼粳注释。没有已知基因表时不进行新颖性判定。

## 参考和面板

`chrom_map` 为无表头的两列文本，按 1 至 12 排列。第一列为该参考的序列名，第二列是编号。每条染色体只声明一个自定义名。允许不同文件分别采用该名称、`1`、`Chr1`、`Chr01` 等标准写法。同一文件同时使用两个别名代表同一条染色体会报错。BIM 仍需使用数字染色体。重用外部面板时，分别从 clean 和 keep 的索引取名。原始 VCF 也从实际索引取名。如果 VCF 采用标准名而注释采用自定义名，初始化会另存批次内的 `input/vcf.chrom.mapid`，Stage01 用它处理分型。参考映射表保持原样。初始化时还未放置原始文件的批次，Stage00 将严格核对实际索引与登记的名称，不一致请重新初始化。

新批次必须提供 12 条核染色体。FASTA 使用未压缩文本。若提供 `.fai`，Stage00 将对照实际序列复核。GFF3 需包含 12 条核染色体上的 `gene` 记录。额外序列须在 FASTA 中有同名序列，坐标不得越界。参考名和长度的检查无法确认序列同源性。请自行确认所有数据来自相同组装与版本。详见[版本说明](release-4.9.1.md)。

## 单节点逐步运行

使用已配置的 Python 运行 gwas.py，确保目录可写，Stage00 先作真实工具探测。以下命令只示范前三次操作。检查每次运行的输出后再执行下一条。

```bash
python3 gwas.py init first /data/rice/traits.tsv --site /data/rice/site.yaml
```

```bash
python3 gwas.py step first 00 --local 4
```

```bash
python3 gwas.py step first 02 --local 4
```

复用面板跳过 01 和 03，之后按 [阶段表](../README.md#3-单独提交每个阶段) 逐项执行 04 至 15。新建面板则在初始化时加入 `--vcf /data/rice/input.vcf.gz --keep-samples /data/rice/keep.txt`，按 00 至 15 顺序操作。输入 VCF 需要对应的索引。01 用到节点 /tmp，单染色体作业要求至少 45,000,000 KiB 可用。多作业并发应另留足空间。

`--local N` 限制此阶段可用的计算核数，不提交 Slurm 子作业。单机还需要为多份基因型矩阵和线程留足内存。可在 Slurm 已分配的节点内使用，N 不得超过分配的 CPU 数。集群常规方式见 [Slurm 说明](../profiles/cluster_generic/README.md)，提交前把 Python、容器引擎和 Slurm 命令加入 PATH，不填写内存参数。Stage15 对当前批次使用其 `plot_python`。推荐填写绘图环境中 Python 的绝对路径。使用启动脚本时，应将全部参数原样转交 Python。流程只切换一次解释器，并把已核验的批次路径传入绘图进程。显式指定历史批次 `--source-run` 时，须直接用可绘图的 Python 启动，避免执行外部批次声明的程序。

## 环境升级

Stage00 检查依赖和小型功能，不能替代真实数据复现。更换软件版本、BLAS 或运行站点后，请在新目录复核默认模型和候选结果。不要搬动已初始化批次后接着运行。将配置模板和外部资源移至新位置后先重新初始化。
