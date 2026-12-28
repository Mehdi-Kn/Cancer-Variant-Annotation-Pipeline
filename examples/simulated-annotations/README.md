# Variant counting

## How many variants are represented?

This synthetic table contains one annotation row per variant and transcript pair. A variant can have several transcript annotations. The example compares row counts with distinct variant counts.

![How many variants are represented?](results/figures/annotations.png)

**Read the figure.** For missense annotations, five rows represent only three distinct variants. V01 also appears in the synonymous category. Adding the category counts would count V01 twice. Six distinct variants occur across all categories. Nothing in these simulated labels establishes a cancer association.

**Try it.** Find V01 in the table. How many records remain if you retain one row per variant and consequence? Which information disappears?

Run the example with base R 4.5 from the repository root. No network access is required.

```bash
cd examples/simulated-annotations
Rscript --vanilla example.R
Rscript --vanilla tests/example.R
```

[Example data](data/) · [Result table](results/tables/annotations.tsv) · [Code](example.R) · [Checks](tests/example.R)
