"""Compara NJ propio, DistanceTreeConstructor.nj (Biopython) y UPGMA con las mismas distancias.

Codigo propio. Uso: uv run python comparar.py
"""
from pathlib import Path

from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

from neighbor_joining import neighbor_joining, read_matrix

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "resultados"
OUT.mkdir(exist_ok=True)


def splits(tree, taxa):
    """Biparticiones no triviales, normalizadas al lado que no contiene el primer taxon."""
    result = set()
    for clade in tree.find_clades():
        leaves = frozenset(t.name for t in clade.get_terminals())
        if 1 < len(leaves) < len(taxa) - 1:
            side = leaves if taxa[0] not in leaves else frozenset(taxa) - leaves
            result.add(side)
    return result


def parse(text):
    import io
    return Phylo.read(io.StringIO(text), "newick")


names, d = read_matrix(ROOT / "material_partida" / "distancias.csv")
taxa = [n.replace(" ", "_") for n in names]

own_newick, _ = neighbor_joining(names, d)
own = parse(own_newick)

lower = [[float(d[i, j]) for j in range(i + 1)] for i in range(len(names))]
ref = DistanceTreeConstructor().nj(DistanceMatrix(taxa, lower))
upgma = Phylo.read(ROOT / "material_partida" / "arbol-upgma.nwk", "newick")

lines = ["# Comparacion de arboles (generado por comparar.py)", ""]

# 1. NJ propio vs referencia de Biopython
same_splits = splits(own, taxa) == splits(ref, taxa)
max_diff = max(abs(own.distance(a, b) - ref.distance(a, b))
               for i, a in enumerate(taxa) for b in taxa[i + 1:])
lines += ["## NJ propio vs `DistanceTreeConstructor.nj`", "",
          f"- Mismas biparticiones (topologia no enraizada): **{same_splits}**",
          f"- Maxima diferencia en distancias entre hojas (patristicas): **{max_diff:.2e}**", ""]

# 2. Longitud total de rama
total = lambda t: sum(c.branch_length or 0 for c in t.find_clades())
lines += ["## Longitud total del arbol", "",
          f"- NJ propio: {total(own):.6f}", f"- NJ Biopython: {total(ref):.6f}",
          f"- UPGMA: {total(upgma):.6f}", ""]

# 3. UPGMA vs NJ
up_sp, nj_sp = splits(upgma, taxa), splits(own, taxa)
fmt = lambda s: ", ".join("{" + ",".join(sorted(x)) + "}" for x in sorted(s, key=sorted))
lines += ["## UPGMA vs NJ", "",
          f"- Agrupaciones (biparticiones) UPGMA: {fmt(up_sp)}",
          f"- Agrupaciones (biparticiones) NJ: {fmt(nj_sp)}",
          f"- Compartidas: {fmt(up_sp & nj_sp)}", ""]

lines += ["## Distancias entre hojas (patristicas) frente a la matriz p", "",
          "| Pareja | p observada | UPGMA | NJ |", "| --- | --- | --- | --- |"]
for i, a in enumerate(taxa):
    for j in range(i + 1, len(taxa)):
        b = taxa[j]
        lines.append(f"| {a} - {b} | {d[i, j]:.5f} | {upgma.distance(a, b):.5f} "
                     f"| {own.distance(a, b):.5f} |")

def err(t):
    return sum(abs(t.distance(a, b) - d[i, j]) for i, a in enumerate(taxa)
               for j, b in enumerate(taxa) if i < j)

lines += ["", f"Error absoluto total frente a la matriz: UPGMA {err(upgma):.6f}, NJ {err(own):.6f}", ""]
(OUT / "comparacion.md").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
