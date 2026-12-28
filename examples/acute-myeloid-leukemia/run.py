"""Descriptive mutation recurrence and exploratory two-sided association tests."""

from charts import (
    DATA,
    figure,
    finish,
    read,
    save,
    verify,
    INK,
    TEAL,
    RUST,
    GRAY,
    BLUE,
    DIV,
    np,
    pd,
)
from scipy.stats import fisher_exact, false_discovery_control

verify()
g = read(DATA / "genes.tsv")
pairs = read(DATA / "pairs.tsv")
classes = read(DATA / "classes.tsv")
assert (
    len(g) == 15
    and g.symbol.is_unique
    and len(pairs) == 105
    and classes.records.sum() == 2207
)
assert g.denominator.eq(193).all() and (g.events >= g.specimens).all()
g["pct"] = g.specimens / 193 * 100
g["additional_events"] = g.events - g.specimens
save(g, "recurrence")
names = g.symbol.tolist()
assert set(zip(pairs.a, pairs.b)) == {
    (a, b) for i, a in enumerate(names) for b in names[i + 1 :]
}
freq = g.set_index("symbol").specimens
tests = []
matrix = np.full((15, 15), np.nan)
for a, b, both in pairs.itertuples(index=False):
    x, y = freq[a], freq[b]
    cells = [[both, x - both], [y - both, 193 - x - y + both]]
    assert np.min(cells) >= 0 and np.sum(cells) == 193
    p = fisher_exact(cells, alternative="two-sided").pvalue
    phi = (193 * both - x * y) / np.sqrt(float(x * (193 - x) * y * (193 - y)))
    matrix[names.index(a), names.index(b)] = matrix[names.index(b), names.index(a)] = (
        phi
    )
    tests.append(
        [a, b, both, x - both, y - both, 193 - x - y + both, x * y / 193, phi, p]
    )
out = pd.DataFrame(
    tests,
    columns=[
        "a",
        "b",
        "both",
        "a_only",
        "b_only",
        "neither",
        "expected_independent",
        "phi",
        "p",
    ],
)
out["FDR"] = false_discovery_control(out.p)
out = out.sort_values(["FDR", "p"])
save(out, "pair_tests")
assert np.isclose(g.iloc[0].pct, 100 * 52 / 193)
source = "TCGA LAML   /   maftools build 37 example MAF   •   counts limited to the 193 represented specimens"
fig = figure(
    "Recurrent alterations in acute myeloid leukemia",
    "One specimen can carry several events in the same gene. The denominator is fixed at 193.",
    10,
    7.7,
)
ax = fig.add_axes([0.16, 0.14, 0.73, 0.72])
y = np.arange(len(g))
ax.barh(y, g.specimens, color=TEAL, label="Distinct specimens")
ax.barh(
    y, g.additional_events, left=g.specimens, color="#dda24f", label="Additional events"
)
for i, r in enumerate(g.itertuples()):
    ax.text(r.events + 0.7, i, f"{r.pct:.1f}%", va="center", fontsize=9)
ax.set_yticks(y, names)
ax.set(xlim=(0, 62), xlabel="Number of records  ·  labels show percent of specimens")
ax.invert_yaxis()
ax.legend(frameon=False, loc="lower right")
finish(fig, "recurrence", source)
fig = figure(
    "Which gene pairs appear together more often?",
    "Phi correlation for binary specimen-level calls. Dots indicate BH FDR < 0.05 across 105 two-sided Fisher tests.",
    10,
    8.6,
)
ax = fig.add_axes([0.14, 0.17, 0.68, 0.68])
lim = max(0.3, np.nanmax(abs(matrix)))
im = ax.imshow(matrix, cmap=DIV, vmin=-lim, vmax=lim)
ax.set_xticks(range(15), names, rotation=60, ha="right", fontsize=9)
ax.set_yticks(range(15), names, fontsize=9)
for r in out[out.FDR < 0.05].itertuples():
    i, j = names.index(r.a), names.index(r.b)
    ax.scatter([i, j], [j, i], s=26, c=INK, edgecolor="white")
fig.colorbar(
    im,
    cax=fig.add_axes([0.85, 0.31, 0.025, 0.4]),
    label="Phi  ·  positive means more co-occurrence",
)
finish(fig, "associations", source)
print(
    out.head().to_string(index=False),
    sum(out.FDR < 0.05),
    classes.loc[classes.included == 1, "records"].sum(),
)
