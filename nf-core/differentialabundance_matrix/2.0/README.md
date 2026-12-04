# Differential Abundance Analysis - Feature Matrix

Tests one feature matrix between two groups of samples with
[nf-core/differentialabundance](https://nf-co.re/differentialabundance/2.0.0/) 2.0.0. The matrix can
hold counts or log-scale values from any assay: genes, proteins, metabolites, taxa or methylation
sites.

## Input

**Feature Matrix**: a CSV or TSV table with a row per feature. The first column holds feature IDs,
and each other column is a sample, named by its sample ID.

```
feature_id,S1,S2,S3,S4
ENSG00000141510,512,488,130,97
ENSG00000012048,40,52,61,45
```

**Sample Metadata**: a CSV or TSV table with a row per sample. The first column holds the sample
IDs used in the matrix, and each other column is a variable.

```
sample_id,subject_id,diagnosis,age,batch
S1,P1,control,34,A
S2,P2,control,51,B
S3,P3,case,47,A
S4,P4,case,29,B
```

Only samples in both tables are tested, and a sample missing a value in any column the model uses
is left out. A variable can't be named `sample`, which the pipeline keeps for sample IDs.

A combined dataset from the Cirro Multi-omics app has this layout: pick `<modality>/raw.csv` (raw
counts) or `<modality>/prepared.csv` (log-scale values) as the matrix and `samples.csv` as the
sample metadata.

## Study design

- **Variable Column**, **Reference Value** and **Target Value** name the comparison. Features
  higher in the target have positive fold changes.
- **Categorical Covariates** are fitted as groups (such as batch or sex), and **Numeric Covariates**
  as numbers (such as age).
- **Repeated Measures** names the column that identifies a unit sampled more than once, such as a
  subject. The model then gets a random intercept for each unit.

## Method

| Values | Without repeated measures | With repeated measures |
| --- | --- | --- |
| Raw counts | DESeq2 (nf-core's `rnaseq` profile) | dream with voom (`rnaseq_dream`) |
| Log-scale abundance | limma (`generic_matrix`) | dream (`generic_matrix_dream`) |

A count matrix with fewer than 1,000 features is stabilised with rlog rather than vst for the
exploratory plots. Log-scale values are not filtered by abundance.

## Output

nf-core/differentialabundance's outputs: the results table (`*.results.tsv` under
`tables/differential/`), plots, and an HTML report. The contrast is named
`<variable>_<target>_vs_<reference>`.
