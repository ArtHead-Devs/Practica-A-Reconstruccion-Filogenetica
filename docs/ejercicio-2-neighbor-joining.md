# Ejercicio 2: implementación de Neighbor-Joining

Código propio: `neighbor_joining.py`. No se usa ninguna función de biblioteca que implemente NJ. Bibliotecas empleadas: `numpy` (matrices), `csv`/`json`/`pathlib` (entrada y salida), y `matplotlib` y `Bio.Phylo` solo para leer el Newick y dibujarlo.

## Uso

```bash
uv run python neighbor_joining.py [material_partida/distancias.csv] [resultados]
```

Genera en `resultados/`: `arbol-nj.nwk`, `arbol-nj.png`, `iteraciones-nj.json` (matriz, `r`, `Q`, par elegido, ramas y distancias nuevas de cada iteración) e `iteraciones-nj.csv` (resumen).

## Algoritmo

1. Validación: matriz cuadrada, simétrica, con diagonal nula, sin valores negativos ni no finitos (tolerancia `1e-9`), nombres únicos y al menos 3 taxones.
2. Mientras queden más de 3 nodos: `r_i = Σ_j d_ij`; `Q_ij = (n-2)·d_ij - r_i - r_j`; se une el par con `Q` mínimo (desempate por orden de nodos).
3. Ramas: `b_i = d_ij/2 + (r_i - r_j)/(2(n-2))` y `b_j = d_ij - b_i`. Distancia del nuevo nodo `u`: `d_uk = (d_ik + d_jk - d_ij)/2`.
4. Con 3 nodos restantes se unen en un nodo central con ramas `(d_ab + d_ac - d_bc)/2` y análogas.
5. El resultado es un árbol **no enraizado**, exportado a Newick con una trifurcación en la base.

## Resultado con COX1

```
(Homo_sapiens:0.044990272,Pan_troglodytes:0.041909858,(Gorilla_gorilla:0.052285992,(Pongo_pygmaeus:0.074902724,Hylobates_lar:0.078145266):0.019049935):0.008998054);
```

Sin enraizar, la topología coincide con la de UPGMA (ver ejercicio 3); cambian las longitudes de rama y el enraizamiento.
