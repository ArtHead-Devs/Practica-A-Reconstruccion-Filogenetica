# Comparacion de arboles (generado por comparar.py)

## NJ propio vs `DistanceTreeConstructor.nj`

- Mismas biparticiones (topologia no enraizada): **True**
- Maxima diferencia en distancias entre hojas (patristicas): **8.75e-10**

## Longitud total del arbol

- NJ propio: 0.320282
- NJ Biopython: 0.320282
- UPGMA: 0.319444

## UPGMA vs NJ

- Agrupaciones (biparticiones) UPGMA: {Gorilla_gorilla,Hylobates_lar,Pongo_pygmaeus}, {Hylobates_lar,Pongo_pygmaeus}
- Agrupaciones (biparticiones) NJ: {Gorilla_gorilla,Hylobates_lar,Pongo_pygmaeus}, {Hylobates_lar,Pongo_pygmaeus}
- Compartidas: {Gorilla_gorilla,Hylobates_lar,Pongo_pygmaeus}, {Hylobates_lar,Pongo_pygmaeus}

## Distancias entre hojas (patristicas) frente a la matriz p

| Pareja | p observada | UPGMA | NJ |
| --- | --- | --- | --- |
| Homo_sapiens - Pan_troglodytes | 0.08690 | 0.08690 | 0.08690 |
| Homo_sapiens - Gorilla_gorilla | 0.10895 | 0.10473 | 0.10627 |
| Homo_sapiens - Pongo_pygmaeus | 0.14462 | 0.14635 | 0.14794 |
| Homo_sapiens - Hylobates_lar | 0.14916 | 0.15045 | 0.15118 |
| Pan_troglodytes - Gorilla_gorilla | 0.10052 | 0.10473 | 0.10319 |
| Pan_troglodytes - Pongo_pygmaeus | 0.14332 | 0.14635 | 0.14486 |
| Pan_troglodytes - Hylobates_lar | 0.15499 | 0.15045 | 0.14810 |
| Gorilla_gorilla - Pongo_pygmaeus | 0.15110 | 0.14635 | 0.14624 |
| Gorilla_gorilla - Hylobates_lar | 0.14462 | 0.15045 | 0.14948 |
| Pongo_pygmaeus - Hylobates_lar | 0.15305 | 0.15045 | 0.15305 |

Error absoluto total frente a la matriz: UPGMA 0.032209, NJ 0.028859
