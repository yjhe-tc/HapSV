# HapSV

[Noncommercial research license](LICENSE) · [Permission inquiries](NOTICE)

**HapSV 1.0.1** refines haplotype tags on individual long reads and calls germline insertions and deletions in one sample. It uses SNVs and optional CpG methylation to assign reads within a local phase set. The caller uses those assignments to check whether a candidate homozygous insertion represents two distinct insertion sequences.

[中文使用说明](README.zh-CN.md) · [Changes](CHANGELOG.md) · [Third-party code](THIRD_PARTY_NOTICES.md)

## Installation

Use Linux, Python 3.10–3.12, NumPy 1.26 and pysam 0.23.3. The reference environment uses Python 3.10.19 and NumPy 1.26.4. Download the source with the current license from the [v1.0.1 release notes](https://github.com/yjhe-tc/HapSV/releases/tag/v1.0.1). Extract it and run the following commands from the project root.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
hapsv --version
hapsv phasing -h
hapsv call -h
```

The same commands are available through `python -m hapsv`. If you already have a local wheel and compatible versions of NumPy and pysam, install offline with `python -m pip install --no-index --no-deps /path/to/hapsv-1.0.1-py3-none-any.whl`. The wheel contains the HapSV code. It does not bundle NumPy or pysam.

## Try the complete workflow

From the repository root, choose a new directory for the synthetic example.

```bash
python examples/make_demo.py demo
hapsv phasing demo/seed.bam demo/het.vcf.gz -r demo/ref.fa -t 1 -o demo/joint.bam
hapsv call demo/joint.bam -r demo/ref.fa -o demo/calls
gzip -cd demo/calls/hapsv.vcf.gz | grep -v '^#'
```

This example has 24 artificial alignments. Two have no HP/PS and an uninformative base at the SNV. Joint phasing assigns both using methylation. The caller separates a candidate into two 90 bp insertions with distinct sequences, phased genotypes and 12 supporting reads each. These are designed test cases, not accuracy estimates.

## 1. Refine haplotype tags

Supply a coordinate-sorted, indexed BAM that already contains single-sample HP and PS seed tags, such as a WhatsHap haplotag output. The indexed, bgzip-compressed VCF must contain PASS biallelic heterozygous SNVs from the same sample and assembly. An unphased heterozygous genotype is sufficient. GT phase and PS from the VCF are not required. The default SNV quality threshold is QUAL ≥ 5. Use `--sample` to select the VCF sample if necessary. Confirm sample identity even if input labels differ.

Joint mode also requires C+m evidence in MM/ML and the matching indexed FASTA. The caller can use a previously tagged BAM directly. Neither command performs de novo SNV discovery. To prepare initial tags, see the [WhatsHap guide](https://whatshap.readthedocs.io/en/latest/guide.html).

```bash
hapsv phasing tagged.bam het.vcf.gz -r ref.fa --check
hapsv phasing tagged.bam het.vcf.gz -r ref.fa --mode joint -t 4 -o joint.bam
hapsv phasing tagged.bam het.vcf.gz --mode snv-only -t 4 -o snv.bam
```

The last line is an optional comparison. It starts from the same seed BAM. It does not require MM/ML. Keep the SNV and joint results in separate files.

| Output for `-o joint.bam` | Contents |
|---|---|
| `joint.bam` and `joint.bam.bai` | Alignment records with refined tags, plus an index |
| `joint.bam.stats.json` | Parameters, counts and per-chromosome statistics |
| `joint.bam.blocks.tsv` | Local PS, component PS and relative flip |
| `joint.bam.edges.tsv` | Bridge counts, weighted votes and decision |

`-t` limits simultaneous chromosome workers. Use `-c chr22` to process a subset. **Unselected records still pass through to the output BAM.** For a small trial, make an indexed regional input first. Provide enough space for the complete output and temporary files on a filesystem with advisory locks and hard links. For interrupted phasing, use `--resume` with identical inputs, settings, code and output path. Completed output files cannot be overwritten.

HP1 and HP2 are local labels. PS is the local phase set, ZC the linked component, ZA the assignment action, ZS and ZM the signed SNV and methylation scores, ZL their sum and ZQ an internal support measure. ZN and ZI count contributing evidence. Tags are emitted where applicable. Their values do not establish parental origin. Re-examining weak HP assignments may clear some tags. A larger tagged count does not establish higher accuracy.

## 2. Call insertions and deletions

```bash
hapsv call joint.bam -r ref.fa -s SAMPLE -c chr22 --check
hapsv call joint.bam -r ref.fa -s SAMPLE -c chr22 -o calls22
hapsv call joint.bam -r ref.fa -s SAMPLE -o calls
```

Use an indexed, coordinate-sorted BAM and indexed FASTA. The caller targets human autosomes, using the names in the BAM. It processes chromosomes serially. Use `-c chr1,chr2` to select a subset. Specify a **new directory** with `-o`. The default VCF sample ID is BAM SM, or SAMPLE if absent. For haplotype-specific refinement, reads must have HP and PS. The caller does not read methylation probabilities or invoke an external cuteHap executable.

| Output under `calls/` | Contents |
|---|---|
| `hapsv.vcf.gz` and `hapsv.vcf.gz.tbi` | Combined INS/DEL calls and index |
| `run.json` | Execution status, counts, inputs and software information |
| `<chrom>/initial/calls.vcf` and `support.tsv.gz` in the same directory | Initial candidates and their supporting read IDs |
| `<chrom>/refined.vcf.gz` and its index | Chromosome-specific calls |
| `<chrom>/child_support.tsv.gz` and `<chrom>/summary.json` | Split support, counts and decision details |

Check for `status = complete` in `run.json`. Candidate calling uses the modified cuteHap INS/DEL path. Local sequence review targets isolated homozygous PASS insertions. It requires one dominant phase set and at least five reads per haplotype. Distinct modal sequences must each have a strict majority with at least three supporters and at most one match on the other haplotype. Split calls carry F_PARENT and use exact template support for DV. QUAL, DR, PL and GQ are missing on these calls. PASS indicates that the split criteria were met. Calls and tags are intended for research.

## Verification and privacy

```bash
python -m unittest discover -s tests -v
python scripts/compare_runs.py phasing previous.bam joint.bam
python scripts/compare_runs.py call previous_calls calls
```

Only the first command needs no historical output. The optional comparisons require intact sidecars and identical inputs, intervals, sample and parameters. They compare records, tags and decisions while allowing program headers to change. They do not evaluate biological correctness.

Keep sequencing files, sample identifiers, paths, logs, manifests and support tables out of public repositories. Do not use Python optimization flags. Include the software version, Git commit, options, reference and upstream tagging procedure when reporting results.

## License and attribution

You may use, modify and share the original HapSV code for noncommercial research under the [HapSV Noncommercial Research License](LICENSE). Commercial use requires prior written permission from the applicable copyright holders. See [NOTICE](NOTICE) for contact information.

The candidate engine derives from [cuteHap](https://github.com/Meltpinkg/cuteHap). Its original [MIT notice](src/hapsv/calling/_cutehap/LICENSE) is included. See [third-party notices](THIRD_PARTY_NOTICES.md) for the upstream revision and changes.
