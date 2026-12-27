# Cancer Variant Annotation Pipeline

## Acute myeloid leukemia · Recurrent alterations and co-occurrence

FLT3 alterations occurred in 52 of 193 specimens represented in the public TCGA AML mutation file. Among 105 exploratory gene pairs, IDH2 and RUNX1 occurred together in seven specimens versus 1.66 expected under independence (adjusted P = 0.0295).

[Study walkthrough and reproduction instructions](medical/README.md) · [Data](medical/data/) · [Results](medical/results/tables/)

![How many specimens carry an alteration?](medical/results/figures/recurrence.png)

---

## Additional teaching material

## How many variants are represented?

This synthetic table contains one annotation row per variant and transcript pair. A variant can have several transcript annotations. The example compares row counts with distinct variant counts.

![How many variants are represented?](results/figures/annotations.png)

**Read the figure.** For missense annotations, five rows represent only three distinct variants. V01 also appears in the synonymous category. Adding the category counts would count V01 twice. Six distinct variants occur across all categories. Nothing in these simulated labels establishes a cancer association.

**Try it.** Find V01 in the table. How many records remain if you retain one row per variant and consequence? Which information disappears?

Run the example with base R 4.5 from the repository root. No network access is required.

```bash
Rscript --vanilla example.R
Rscript --vanilla tests/example.R
```

[Example data](data/example/) · [Result table](results/tables/annotations.tsv) · [Code](example.R) · [Checks](tests/example.R)

The automated checks cover this example only. The original workflow below has separate dependencies and has not been run end to end.

This repository contains an R-based pipeline for annotating cancer genomic variants and analyzing their potential functional impacts. The pipeline integrates various bioinformatics tools and databases to provide comprehensive annotations, including the predicted effects of variants on protein function and their involvement in biological pathways.

## Table of Contents
1. [Introduction](#introduction)
2. [Features](#features)
3. [Installation](#installation)
    - [Prerequisites](#prerequisites)
    - [Installing Required Packages](#installing-required-packages)
4. [Usage](#usage)
    - [Step 1: Prepare Your Data](#step-1-prepare-your-data)
    - [Step 2: Run the Annotation Script](#step-2-run-the-annotation-script)
    - [Step 3: View Results](#step-3-view-results)
5. [Pipeline Workflow and Biological Explanation](#pipeline-workflow-and-biological-explanation)
6. [Project Structure](#project-structure)
7. [Contributing](#contributing)
8. [License](#license)
9. [Contact](#contact)

---

## Introduction
Understanding the functional implications of genomic variants is crucial in cancer research. Variants can affect gene function, protein structure, and biological pathways, contributing to cancer development and progression. This pipeline provides a systematic approach to annotate and analyze cancer variants, aiding researchers in identifying potential biomarkers and therapeutic targets.

## Features
- **Variant Annotation**: Annotates genomic variants using Ensembl's Variant Effect Predictor (VEP) via the `biomaRt` package.
- **Functional Impact Prediction**: Predicts the impact of variants on protein function using SIFT and PolyPhen scores.
- **Pathway Enrichment Analysis**: Identifies biological pathways affected by the variants through Reactome pathway analysis.
- **Visualization**: Generates informative plots to visualize variant consequences and enriched pathways.
- **Documentation**: Comprehensive explanations for each step, enhancing reproducibility and understanding.

---

## Installation

### Prerequisites
- **R (version ≥ 4.0)**.
- **Bioconductor packages**.
- **Internet Connection**: Required for accessing online databases and resources.

### Installing Required Packages

To install all necessary packages, open R or RStudio and run the following script:

```r
# Install BiocManager if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install required Bioconductor packages
BiocManager::install(c(
  "VariantAnnotation",
  "biomaRt",
  "GenomicFeatures",
  "org.Hs.eg.db",
  "AnnotationDbi",
  "EnsDb.Hsapiens.v86",
  "ReactomePA",
  "clusterProfiler"
))

# Install additional CRAN packages
install.packages(c("tidyverse", "ggplot2"))
```

---

## Usage

### Step 1: Prepare Your Data
1. Place your **Variant Call Format (VCF)** file in the `data/` directory.
2. The VCF file should contain genomic variants obtained from cancer sequencing data.
3. Ensure that the VCF file is indexed if it is large.

**Biological Explanation**:  
Variant Call Format (VCF) files are used to store information about genomic variants, such as single nucleotide polymorphisms (SNPs), insertions, deletions, and other mutations. These variants can significantly impact gene function and contribute to cancer development and progression. Preparing the data involves placing the VCF file in the appropriate directory and ensuring it is indexed for efficient processing.

### Step 2: Review the original scripts

The numbered scripts and [full_code.R](full_code.R) are at the repository root. These are illustrative starting points. The original external annotation and enrichment steps have not been validated with a tumor cohort.

### Step 3: View results

The only checked results here are the simulated transcript counts linked above. They cannot classify the clinical significance of a variant.

---

## Pipeline Workflow and Biological Explanation

### 1. Reading Variant Data
Load and preprocess the variant data from a VCF file. VCF files contain detailed information about each genomic variant, such as position, reference allele, and alternative allele.

**Biological Explanation**:  
VCF files are a standard format for representing genetic variations. These files contain information on each variant's position, type, and effect on the genome. Reading these files into R allows us to manipulate and analyze the data computationally.

### 2. Annotating Variants
Utilize Ensembl's Variant Effect Predictor (VEP) through the `biomaRt` package to annotate each variant. Annotation adds biological information, such as gene name, protein consequences, and predicted functional impacts, providing insight into how these variants might affect gene function and contribute to cancer development.

**Biological Explanation**:  
Annotations provide context to the raw variant data, linking mutations to specific genes and predicting their potential impact. This step can reveal whether a variant disrupts protein function, is likely benign, or is involved in critical biological pathways.

### 3. Predicting Functional Impact
Use SIFT and PolyPhen scores to predict whether variants will impact protein function. SIFT scores indicate the probability of a variant being deleterious, while PolyPhen scores reflect the likely impact on protein structure and function.

**Biological Explanation**:  
Certain mutations can alter protein function, affecting cellular processes. Predictive tools like SIFT and PolyPhen assess the likelihood of these alterations being harmful or neutral, helping to prioritize variants for further research.

### 4. Pathway Enrichment Analysis
Perform pathway enrichment analysis using the `ReactomePA` package to identify biological pathways affected by the variants. This helps to understand the broader biological implications of the identified variants.

**Biological Explanation**:  
Pathway enrichment analysis identifies which biological pathways are disproportionately affected by the observed variants. This step can reveal critical processes that are disrupted in cancer, such as cell cycle regulation or DNA repair mechanisms.

### 5. Visualization
Generate visualizations to summarize the distribution of variant types and highlight significantly enriched pathways, facilitating interpretation of the results.

**Biological Explanation**:  
Visualizations provide a clear, graphical representation of complex data, making it easier to identify trends and patterns. By visualizing the distribution of variants and enriched pathways, researchers can quickly grasp the overall impact of mutations and focus on the most critical findings.

---

## Project Structure

```
├── 1_read_variant_data.R            # Step 1: Read variant data from VCF file
├── 2_annotate_variants.R            # Step 2: Annotate variants using Ensembl VEP
├── 3_predict_functional_impact.R    # Step 3: Predict functional impact of variants
├── 4_pathway_enrichment.R           # Step 4: Perform pathway enrichment analysis
├── 5_visualization.R                # Step 5: Visualize the results
├── example.R                        # Offline counting demonstration
├── data/example/                    # Synthetic records and provenance
├── results/                         # Generated table and plot
├── tests/                           # Checks for the example
├── LICENSE                          # License file
├── README.md                        # Project documentation (this file)
└── full_code.R                      # Single script for running the entire pipeline
```

---

## Contributing

Contributions are welcome! Please feel free to submit a pull request or open an issue for suggestions and improvements.

---

## License

This project is licensed under the MIT License. See the `LICENSE` file for more details.

---

## Contact

For more information or questions, please contact KNIDIRI MEHDI at m.knidiri70@gmail.com .
