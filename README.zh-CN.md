# HapSV 1.0.1 使用说明

[非商业科研许可](LICENSE) · [许可咨询](NOTICE)

## 安装

推荐 Linux、Python 3.10–3.12、NumPy 1.26.4 和 pysam 0.23.3。请从 [v1.0.1 发布说明](https://github.com/yjhe-tc/HapSV/releases/tag/v1.0.1)下载附有现行许可的源码包，解压后在项目根目录执行以下命令。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
hapsv --version
hapsv phasing --help
hapsv call --help
```

也可使用 `python -m hapsv`。正式处理时请关闭 Python 的 -O 优化。工具未提供 Windows 原生支持。

## 在几秒内试跑

以下例子仅生成合成数据。请使用新的目录名。

```bash
python examples/make_demo.py demo
hapsv phasing demo/seed.bam demo/het.vcf.gz -r demo/ref.fa -t 1 -o demo/joint.bam
hapsv call demo/joint.bam -r demo/ref.fa -o demo/calls
gzip -cd demo/calls/hapsv.vcf.gz | grep -v '^#'
```

示例中 24 条比对有 22 条带初始标签，另外 2 条在唯一的 SNV 上没有信息。联合分相通过甲基化给这两条补标。调用器把一条初判为纯合的插入拆为两个等长但序列不同的 90 bp 插入，分别有 12 条读段支持。这个例子用于检查接口和处理逻辑。

## 第一步　改进单条读段的分相

准备单样本、坐标排序并带索引的 BAM，其中部分读段已有 HP 与 PS 标签，例如 WhatsHap haplotag 的结果。提供同一样本、同一参考版本的 bgzip 压缩且有索引的杂合 SNV VCF。VCF 中 GT 可以未定相，默认使用 PASS、双等位、QUAL ≥ 5 的杂合 SNV。多样本 VCF 用 `--sample` 指定。若 BAM 和 VCF 的样本名不同，请先确认对应同一个个体。

联合模式还需要可解析的 MM/ML 胞嘧啶 5mC 信息，以及带 .fai 的参考 FASTA。没有初始标签的比对 BAM 须先完成上游 SNV 分相和读段标记。

```bash
hapsv phasing tagged.bam het.vcf.gz -r ref.fa --check
hapsv phasing tagged.bam het.vcf.gz -r ref.fa -t 4 -o joint.bam
```

如需仅使用 SNV 的对照，另从相同的输入启动。

```bash
hapsv phasing tagged.bam het.vcf.gz --mode snv-only -t 4 -o snv.bam
```

- `-o` 指定新 BAM 文件。还会写出 .bam.bai 索引、.bam.stats.json 统计、.bam.blocks.tsv 区块定向表和 .bam.edges.tsv 连接证据表。
- `-t` 是最多同时处理的染色体数。默认处理有人类常染色体名称且有比对的序列。使用 `-c chr22` 时，其他序列的记录仍会写入输出。若只想跑小数据，请先生成有索引的子集。
- `--check` 用于预检并抽查标签。运行中断后，使用与原来一致的输入、参数、代码和输出路径追加 `--resume` 可复用已验证的分染色体计划。最终 BAM 写出不能按字节续写。请使用支持文件锁和硬链接的文件系统。
- HP 是单倍型编号，PS 为局部相位集，ZC 为相连分量。不同分量的 HP1 未必指向同一条亲本染色体。ZA 记录处理动作，ZS、ZM、ZL 分别记录 SNV、甲基化和合计得分。ZQ 是内部支持指标。部分原有标记在冲突时可能被清除。
- 此步骤不重写 SNV VCF。需自行保留输入 VCF 和上游分相结果。

## 第二步　调用插入和缺失

已有分相后的 BAM 可以直接从这里开始。需要带有索引的单样本 BAM 和对应 FASTA。按单倍型复核插入需要有 HP 和 PS 标签，不再读取甲基化概率。默认按顺序处理 BAM 头部所列的人类常染色体。若部分染色体没有比对数据，请用 `-c` 指定实际有数据的染色体。

```bash
hapsv call joint.bam -r ref.fa -s SAMPLE -c chr22 --check
hapsv call joint.bam -r ref.fa -s SAMPLE -c chr22 -o calls22
hapsv call joint.bam -r ref.fa -s SAMPLE -o calls
```

- `-o` 指定新的目录。主要结果为 `hapsv.vcf.gz` 和 `hapsv.vcf.gz.tbi`，请检查 `run.json` 的 status 为 complete。样本名默认取 BAM 的 SM，缺失时为 SAMPLE。
- 每条染色体目录保存 initial/calls.vcf、initial/support.tsv.gz、refined.vcf.gz 与索引、child_support.tsv.gz 和 summary.json，用于追踪初始候选、读段支持与拆分决策。
- 候选引擎基于修改后的 cuteHap。针对孤立的 PASS 纯合插入，复核步骤要求一个占主导的相位集，两组各至少 5 条合格读段。各组众数模板必须不同，在本组至少获得 3 条、严格超过半数的支持，在对侧最多 1 条。子记录通过 F_PARENT 指向原记录。子记录 DV 是精确模板支持数，QUAL、DR、PL 和 GQ 留空。PASS 表示通过拆分规则。
- 当前范围为单样本人类常染色体的胚系 INS/DEL。没有验证倒位、重复、易位或临床用途。

## 检查版本一致性

```bash
python -m unittest discover -s tests -v
python scripts/compare_runs.py phasing old.bam joint.bam
python scripts/compare_runs.py call old_calls calls
```

第一条命令独立运行合成测试。后两条仅用于已保留旧输出及配套统计文件的情况。输入、样本、区间与参数应一致。允许程序版本等头部字段变化，核对读段记录与标签、区块、连接、统计或 VCF 记录及支持名单。复核结果不代表生物学准确率。不要将数据、支持名单、运行日志、含路径的 JSON 或工作目录提交给代码仓库。

## 许可与致谢

HapSV 自编代码可按[非商业科研许可](LICENSE)用于非商业科研，允许修改和分享。商业使用须事先取得相应著作权人的书面许可。许可咨询方式见 [NOTICE](NOTICE)。

候选检测引擎改编自 [cuteHap](https://github.com/Meltpinkg/cuteHap)。上游代码沿用 [MIT 许可](src/hapsv/calling/_cutehap/LICENSE)，详见[第三方声明](THIRD_PARTY_NOTICES.md)。
