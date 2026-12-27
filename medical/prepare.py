"""Keep cohort summaries only. No individual barcodes, loci or genotypes are exported."""

import gzip, csv, sys
from collections import Counter, defaultdict
from pathlib import Path


def prepare(cache, dest):
    with gzip.open(cache / "laml.gz", "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    individuals = {r["Tumor_Sample_Barcode"] for r in rows}
    assert len(individuals) == 193 and set(r["NCBI_Build"] for r in rows) == {"37"}
    assert len(
        {
            tuple(
                r[x]
                for x in (
                    "Tumor_Sample_Barcode",
                    "Chromosome",
                    "Start_Position",
                    "End_position",
                    "Reference_Allele",
                    "Tumor_Seq_Allele2",
                )
            )
            for r in rows
        }
    ) == len(rows)
    classes = Counter(r["Variant_Classification"] for r in rows)
    include = {
        "Frame_Shift_Del",
        "Frame_Shift_Ins",
        "In_Frame_Del",
        "In_Frame_Ins",
        "Missense_Mutation",
        "Nonsense_Mutation",
        "Splice_Site",
    }
    carriers = defaultdict(set)
    counts = Counter()
    for row in rows:
        if row["Variant_Classification"] in include:
            carriers[row["Hugo_Symbol"]].add(row["Tumor_Sample_Barcode"])
            counts[row["Hugo_Symbol"]] += 1
    genes = sorted(carriers, key=lambda g: (-len(carriers[g]), g))[:15]
    pairs = [
        [a, b, len(carriers[a] & carriers[b])]
        for i, a in enumerate(genes)
        for b in genes[i + 1 :]
    ]
    dest.mkdir(exist_ok=True, parents=True)
    for name, fields, body in [
        (
            "classes",
            "class records included",
            [(k, v, int(k in include)) for k, v in sorted(classes.items())],
        ),
        (
            "genes",
            "symbol specimens events denominator",
            [(g, len(carriers[g]), counts[g], len(individuals)) for g in genes],
        ),
        ("pairs", "a b both", pairs),
    ]:
        with (dest / (name + ".tsv")).open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(body)


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), Path(sys.argv[2]))
