"""Neighbor-Joining propio (codigo propio, sin usar DistanceTreeConstructor).

Uso:
    uv run python neighbor_joining.py [distancias.csv] [directorio_salida]

Entrada: CSV con la matriz de distancias (primera columna y primera fila con nombres).
Salida: arbol-nj.nwk, iteraciones-nj.json, iteraciones-nj.csv y arbol-nj.png.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

TOL = 1e-9


def read_matrix(path):
    """Lee un CSV de matriz de distancias y devuelve (nombres, matriz numpy)."""
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    header = rows[0][1:]
    names = [row[0] for row in rows[1:]]
    if names != header:
        raise ValueError("Los nombres de filas y columnas no coinciden")
    matrix = np.array([[float(x) for x in row[1:]] for row in rows[1:]])
    return names, matrix


def validate_matrix(names, d, tol=TOL):
    """Comprueba que la matriz es cuadrada, simetrica, de diagonal nula y no negativa."""
    if d.ndim != 2 or d.shape[0] != d.shape[1]:
        raise ValueError(f"La matriz no es cuadrada: {d.shape}")
    if d.shape[0] != len(names):
        raise ValueError("El numero de nombres no coincide con el tamano de la matriz")
    if len(set(names)) != len(names):
        raise ValueError("Hay nombres duplicados")
    if d.shape[0] < 3:
        raise ValueError("NJ necesita al menos 3 taxones")
    if not np.all(np.isfinite(d)):
        raise ValueError("La matriz contiene valores no finitos")
    if not np.allclose(d, d.T, atol=tol):
        raise ValueError("La matriz no es simetrica")
    if not np.allclose(np.diag(d), 0, atol=tol):
        raise ValueError("La diagonal no es nula")
    if (d < -tol).any():
        raise ValueError("Hay distancias negativas")


def neighbor_joining(names, d):
    """Neighbor-Joining (Saitou y Nei, 1987).

    Devuelve (newick, iteraciones). El arbol no esta enraizado: la ultima union
    de tres nodos produce un nodo central con tres ramas.
    """
    validate_matrix(names, d)
    nodes = list(names)
    newick = {n: n.replace(" ", "_") for n in names}
    d = np.array(d, dtype=float)
    log = []
    counter = 0

    while len(nodes) > 3:
        n = len(nodes)
        r = d.sum(axis=1)
        q = (n - 2) * d - r[:, None] - r[None, :]
        np.fill_diagonal(q, np.inf)
        # argmin devuelve la primera aparicion: desempate determinista por orden
        i, j = divmod(int(np.argmin(q)), n)
        if i > j:
            i, j = j, i
        dij = d[i, j]
        bi = dij / 2 + (r[i] - r[j]) / (2 * (n - 2))
        bj = dij - bi
        counter += 1
        new = f"U{counter}"
        keep = [k for k in range(n) if k not in (i, j)]
        du = np.array([(d[i, k] + d[j, k] - dij) / 2 for k in keep])
        log.append({
            "iteracion": counter,
            "nodos": list(nodes),
            "matriz": d.tolist(),
            "r": r.tolist(),
            "Q": np.where(np.isinf(q), None, q).tolist(),
            "par": [nodes[i], nodes[j]],
            "Q_min": float(q[i, j]),
            "rama_a": float(bi),
            "rama_b": float(bj),
            "nuevo_nodo": new,
            "distancias_nuevo_nodo": {nodes[k]: float(v) for k, v in zip(keep, du)},
        })
        newick[new] = f"({newick[nodes[i]]}:{bi:.9f},{newick[nodes[j]]}:{bj:.9f})"
        d2 = np.zeros((len(keep) + 1, len(keep) + 1))
        d2[: len(keep), : len(keep)] = d[np.ix_(keep, keep)]
        d2[len(keep), : len(keep)] = du
        d2[: len(keep), len(keep)] = du
        nodes = [nodes[k] for k in keep] + [new]
        d = d2

    # Union final de tres nodos en un nodo central
    a, b, c = nodes
    dab, dac, dbc = d[0, 1], d[0, 2], d[1, 2]
    la = (dab + dac - dbc) / 2
    lb = (dab + dbc - dac) / 2
    lc = (dac + dbc - dab) / 2
    log.append({
        "iteracion": counter + 1,
        "nodos": list(nodes),
        "matriz": d.tolist(),
        "union_final": {a: float(la), b: float(lb), c: float(lc)},
    })
    tree = f"({newick[a]}:{la:.9f},{newick[b]}:{lb:.9f},{newick[c]}:{lc:.9f});"
    return tree, log


def write_log(log, out_dir):
    out_dir = Path(out_dir)
    (out_dir / "iteraciones-nj.json").write_text(
        json.dumps(log, ensure_ascii=False, indent=2), encoding="utf-8")
    with open(out_dir / "iteraciones-nj.csv", "w", newline="", encoding="utf-8") as h:
        w = csv.writer(h)
        w.writerow(["iteracion", "nodo_a", "nodo_b", "Q_min", "rama_a", "rama_b",
                    "nuevo_nodo", "distancias_nuevo_nodo"])
        for s in log:
            if "par" in s:
                w.writerow([s["iteracion"], *s["par"], f"{s['Q_min']:.9f}",
                            f"{s['rama_a']:.9f}", f"{s['rama_b']:.9f}", s["nuevo_nodo"],
                            json.dumps(s["distancias_nuevo_nodo"], ensure_ascii=False)])
            else:
                w.writerow([s["iteracion"], "union_final", "", "", "", "", "",
                            json.dumps(s["union_final"], ensure_ascii=False)])


def draw_tree(newick, path):
    import io

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from Bio import Phylo

    tree = Phylo.read(io.StringIO(newick), "newick")
    fig, ax = plt.subplots(figsize=(8, 5))
    Phylo.draw(tree, axes=ax, do_show=False, show_confidence=False,
               label_func=lambda c: c.name.replace("_", " ") if c.is_terminal() else None)
    ax.set_xlabel("Distancia p (longitud de rama)")
    ax.set_title("Arbol Neighbor-Joining (no enraizado, dibujado con raiz arbitraria)")
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)


def main(argv):
    src = Path(argv[1]) if len(argv) > 1 else Path("material_partida/distancias.csv")
    out = Path(argv[2]) if len(argv) > 2 else Path("resultados")
    out.mkdir(parents=True, exist_ok=True)
    names, d = read_matrix(src)
    newick, log = neighbor_joining(names, d)
    (out / "arbol-nj.nwk").write_text(newick + "\n", encoding="utf-8")
    write_log(log, out)
    draw_tree(newick, out / "arbol-nj.png")
    print(newick)


if __name__ == "__main__":
    main(sys.argv)
