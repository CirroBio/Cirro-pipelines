# Plasmid Clone Validation (wf-clone-validation/v1.8.4)

De novo assembly and validation of plasmid clones from Nanopore sequencing

Workflow repository: [CirroBio/wf-clone-validation](https://github.com/CirroBio/wf-clone-validation),
a fork of [epi2me-labs/wf-clone-validation](https://github.com/epi2me-labs/wf-clone-validation)

Oxford Nanopore Technologies provides an analysis workflow that assembles a plasmid from
whole-plasmid sequencing reads, without a reference. For each sample it:

- filters reads by length and quality, and optionally removes host reads
- subsamples reads and assembles the construct (Flye by default, or Canu)
- polishes the assembly with Medaka
- annotates features with pLannotate
- optionally locates the insert with primers and compares it, or the whole plasmid, with a reference

## Inputs

Select a folder of nanopore FASTQ files, usually a whole FASTQ dataset:

- **Multiplexed**: a folder of barcode sub-folders (`barcode01/`, `barcode02/`, ...), each
  holding one sample's reads. Provide a sample sheet CSV with columns `barcode` and `alias`
  to name the samples. An optional `approx_size` column gives each sample its own expected
  plasmid size.
- **Single sample**: a flat folder of FASTQ files. Give it a sample name.

Set the approximate plasmid size close to the real one: reads are filtered by length around it.

## Outputs

Output files may be aggregated including information for all samples or provided per sample. Per-sample files will be prefixed with respective aliases and represented below as {{ alias }}.

| Title | File path | Description | Per sample or aggregated |
|-------|-----------|-------------|--------------------------|
| Workflow report | wf-clone-validation-report.html | A report bringing together the main results of the workflow, across samples. | aggregated |
| sample status | sample_status.txt | A CSV file with per-sample assembly success or failure reasons | aggregated |
| plasmid annotations | plannotate.json | Plasmid annotations in a JSON structure. | aggregated |
| annotations bed | {{ alias }}.annotations.bed | Plasmid annotations in a BED file format for onward use | per-sample |
| annotations gbk | {{ alias }}.annotations.gbk | Plasmid annotations in a GBK file format for onward use | per-sample |
| Assembly FASTQ | {{ alias }}.final.fastq | Sequence and quality score of the final assembly. | per-sample |
| Assembly statistics | {{ alias }}.assembly_stats.tsv | Assembly statistics from fastcat. | per-sample |
| Insert FASTA | {{ alias }}.insert.fasta | Insert sequence found in the final assembly, only relevant if the primers parameter was used. | per-sample |
| Variant stats report | {{ alias }}.full_construct.stats | A BCF stats report with any variants found, only relevant if a full reference was provided. | per-sample |
| Variants BCF file | {{ alias }}.full_construct.calls.bcf | A BCF file with any variants found per sample, only relevant if a full reference was provided. | per-sample |
| Reference alignment | {{ alias }}.bam | Reference aligned with the assembly in BAM format, only relevant if a full reference was provided. | per-sample |
| Reference alignment index | {{ alias }}.bam.bai | The index for the reference aligned with the assembly, only relevant if a full reference was provided. | per-sample |
| Host reference alignment | {{ alias }}.host.bam | Host reference aligned with sample in BAM format, only relevant if a host reference was provided. | per-sample |
| Host reference alignment index | {{ alias }}.host.bam.bai | The index for the host reference aligned with sample, only relevant if a host reference was provided. | per-sample |
| BAM Stats | {{ alias }}.bam.stats | Stats report for the reference aligned with the assembly, only relevant if a full reference was provided. | per-sample |

## Workflow source

`code.uri` points at the CirroBio fork, `CirroBio/wf-clone-validation` at `v1.8.4-cirro.1`:
upstream v1.8.4 with the `report` process no longer declaring a script variable named after
its `metadata` input, which Nextflow 25.10 refuses to compile.
`process-compute.config` pulls its `ontresearch` images from the `public.ecr.aws/cirrobio`
mirror, because HealthOmics cannot pull bare Docker Hub names, and pins the amd64 `wf-common` tag.
