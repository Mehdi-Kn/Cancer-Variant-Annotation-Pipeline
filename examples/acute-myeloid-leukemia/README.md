# Acute myeloid leukemia · Recurrent alterations and co-occurrence

FLT3 alterations occurred in 52 of 193 specimens represented in the public TCGA AML mutation file. Among 105 exploratory gene pairs, IDH2 and RUNX1 occurred together in seven specimens versus 1.66 expected under independence (adjusted P = 0.0295).

[TCGA Research Network, NEJM](https://doi.org/10.1056/NEJMoa1301689) · [maftools](https://bioconductor.org/packages/maftools/) · [TCGA](https://www.cancer.gov/tcga)

## Reproduce the study

From the repository root on macOS or Linux, run the following in a shell with Python 3.12 available.

```bash
cd examples/acute-myeloid-leukemia
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

The verifier checks SHA-256 digests, rebuilds in a temporary directory without downloads, compares every result table with numeric tolerance and checks that PNG and SVG files render. To regenerate the working files in this directory, run `python run.py`.

## Inputs and provenance

[Data](data/) · [Input digests](inputs.json) · [Sources and usage terms](sources.json)

Build 37. Aggregate distinct specimens and pairs for the 15 most recurrent genes across seven selected annotation classes. No sample barcodes distributed. To repeat the extraction, save each download under the key listed in sources.json in a separate cache. Check each SHA-256 against that manifest and run `python prepare.py /path/to/cache /path/to/new-folder`. Compare with the frozen data before updating. Source annotations can change.

## 1. How many specimens carry an alteration?

The build 37 mutation annotation file contains 2,207 records. Keep 1,732 records across missense, nonsense, splice-site, frameshift insertion or deletion and in-frame insertion or deletion annotations. Count distinct specimen barcodes per gene and rank the first 15. DNMT3A has 54 events in 48 specimens. Counting every event as a person inflates recurrence.

The denominator includes all 193 specimens represented in this file before filtering. A specimen without a recorded call may lack coverage. Frequency here depends on ascertainment and annotation. It cannot establish pathogenicity or population prevalence.

![How many specimens carry an alteration?](results/figures/recurrence.png)

[Open scalable figure](results/figures/recurrence.svg)

## 2. Do alterations cluster in the same samples?

For each pair, count both, first alone, second alone and neither. IDH2 and RUNX1 give 7, 13, 9 and 164. Under independence the expected overlap is 20 × 16 / 193. The phi coefficient (+0.329) summarizes direction and strength. Use two-sided Fisher exact tests and Benjamini–Hochberg adjustment over the 105 pairs.

Only one pair crosses 0.05. FLT3 with NPM1 is close at 0.0510. The genes were selected in this cohort. Shared leukemia subtypes or differences in mutation burden could explain co-occurrence. Joint detection in a specimen also cannot place both changes in the same cell. A useful next comparison would stratify an independent cohort by subtype.

![Do alterations cluster in the same samples?](results/figures/associations.png)

[Open scalable figure](results/figures/associations.svg)

## Result tables

[pair tests](results/tables/pair_tests.tsv) · [recurrence](results/tables/recurrence.tsv)

This educational reanalysis addresses a specific question using public data. It is separate from the original authors’ full analyses and is unsuitable for clinical decisions.
