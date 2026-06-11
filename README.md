# Citrus NTv3 Variant Prioritization

This repository provides a reproducible workflow for prioritizing candidate functional variants from citrus metabolite GWAS using the pretrained Nucleotide Transformer v3 (NTv3) genomic foundation model.

## Overview

The workflow integrates three layers of evidence:

```text
Metabolite GWAS
        ↓
Significant SNPs
        ↓
HapMap allele matching
        ↓
Reference / alternate allele sequence construction
        ↓
NTv3 pretrained embedding extraction
        ↓
REF-vs-ALT embedding shift scoring
        ↓
Candidate functional variant prioritization
```

## Biological rationale

GWAS identifies SNPs statistically associated with metabolite variation, but association alone does not indicate whether a variant is functionally disruptive. NTv3 provides a sequence-level representation of DNA context. By comparing embeddings generated from reference and alternate allele sequences, this pipeline estimates how strongly a SNP perturbs local genomic sequence representation.

Variants with larger REF-vs-ALT embedding shifts are prioritized as candidate functional variants for downstream gene annotation, fine-mapping integration, and biological interpretation.

## Repository structure

```text
citrus-ntv3-variant-prioritization/
├── README.md
├── requirements.txt
├── .gitignore
├── config/
│   └── paths.example.sh
├── scripts/
│   ├── 01_check_citrus_fasta.py
│   ├── 02_prepare_citrus_gwas_hapmap_for_ntv3.py
│   ├── 03_run_ntv3_citrus_variant_scoring.py
│   ├── 04_summarize_ntv3_scores.py
│   └── run_citrus_ntv3_pipeline.sh
├── docs/
│   └── manuscript_methods_results_template.md
├── examples/
│   └── example_gwas_input_format.tsv
└── results/
    └── .gitkeep
```

## Input files

### 1. GWAS significant SNP table

Expected columns:

```text
Trait
SNP
Chromosome
Position
P_value
MinusLog10P
```

### 2. HapMap marker file

Expected columns include:

```text
rs#
alleles
chrom
pos
```

The `alleles` column should contain values such as `A/G`, `C/T`, etc.

### 3. Citrus reference genome FASTA

Example:

```text
Cclementina_182_v1.fa
```

## Installation

Create and activate a conda environment:

```bash
conda create -n ntv3_py310 python=3.10 -y
conda activate ntv3_py310
```

Install dependencies:

```bash
python -m pip install -r requirements.txt
```

Install the NTv3 repository locally:

```bash
git clone https://github.com/instadeepai/nucleotide-transformer.git
cd nucleotide-transformer
python -m pip install -e .
```

You must request Hugging Face access for the gated NTv3 models and authenticate locally:

```bash
huggingface-cli login
```

## Quick start

Edit the paths in:

```bash
config/paths.example.sh
```

Then run:

```bash
bash scripts/run_citrus_ntv3_pipeline.sh config/paths.example.sh
```

## Main outputs

```text
results/citrus_gwas_ntv3_input_with_hapmap.tsv
results/citrus_ntv3_variant_scores_flank2048.tsv
results/citrus_ntv3_summary_top50_variants.tsv
results/citrus_ntv3_summary_per_trait_summary.tsv
```

## Recommended analysis design

Primary analysis:

```bash
--flank 2048
```

Sensitivity analysis:

```bash
--flank 512
--flank 8192
```

A ±2 kb window provides a practical balance between local motif disruption and broader cis-regulatory context. Shorter windows emphasize local SNP effects, while longer windows capture broader sequence context but may dilute single-nucleotide effects.

## Suggested citation text

If this workflow is used in a manuscript, cite NTv3 https://github.com/instadeepai/nucleotide-transformer and describe this repository as the implementation used for citrus variant prioritization.

## Notes

- Citrus is not one of the NTv3 post-trained functional-track species. Therefore, this workflow uses the pretrained NTv3 model rather than post-trained species-specific functional tracks.
- The main score is `NTv3_REF_ALT_Euclidean`, the Euclidean distance between sequence-level embeddings for REF and ALT alleles.
- Larger values indicate stronger predicted perturbation of local DNA sequence representation.
