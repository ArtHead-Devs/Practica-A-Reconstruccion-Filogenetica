# Ejercicio 1: revisión y ejecución del código proporcionado

Todo el código de esta sección es **código proporcionado** (`material_partida/`), no código propio.

## Entradas, salidas y dependencias

| Script | Entradas | Salidas | Bibliotecas |
| --- | --- | --- | --- |
| `procesar_datos.py` | `genbank/sequence_<acc>.gb` (5 registros) | `validacion-cox1.csv`, `secuencias-cox1.fasta`, `alineamiento-cox1.fasta`, `distancias.csv`, `diferencias.csv`, `iteraciones-upgma.csv`, `arbol-upgma.nwk`, `resultados.json` | Biopython (`SeqIO`, `Align`, `Seq`, `Phylo`), módulos estándar `csv`, `io`, `json`, `pathlib` |
| `generar_animacion.py` | `resultados.json`, `arbol-upgma.nwk` | `imagenes/arbol-upgma.png`, `imagenes/construccion-upgma.gif` | numpy, matplotlib, Pillow, Biopython (`Phylo`) |

Ejecución (desde `material_partida/`): `uv run python procesar_datos.py` y después `uv run python generar_animacion.py`. Ambos scripts terminan sin errores. Los ficheros regenerados coinciden con los proporcionados (solo cambian los finales de línea). Resultado: alineamiento de 1560 columnas y árbol UPGMA `((((Homo_sapiens:0.043450065,Pan_troglodytes:0.043450065):0.008916991,Gorilla_gorilla:0.052367056):0.020806312,Pongo_pygmaeus:0.073173368):0.002053610,Hylobates_lar:0.075226978);`.

## Etapas

1. **Extracción y validación de COX1.** Lee cada registro GenBank, comprueba accesión y organismo, exige una única CDS anotada como COX1/COI/MT-CO1 y la extrae con `f.extract` (respeta la hebra anotada). Comprueba que solo hay A/C/G/T, que la longitud es múltiplo de 3 y que la traducción con la tabla 2 (mitocondrial de vertebrados) no tiene paradas internas. Así se garantiza que se comparan regiones homólogas y bien formadas.
2. **Alineamiento.** Alineamiento global progresivo anclado al humano con `PairwiseAligner` (match 2, mismatch -1, apertura -6, extensión -0.5). Cada secuencia se alinea contra la referencia y las inserciones se fusionan en columnas comunes. Es necesario porque las CDS tienen longitudes distintas (1542 y 1551 nt) y las distancias se calculan columna a columna.
3. **Distancia p.** Para cada pareja, proporción de columnas distintas entre las columnas comparables (ambas con A/C/G/T; los huecos se excluyen). Es una distancia sin corrección por sustituciones múltiples, por lo que subestima la divergencia real a distancias grandes.
4. **UPGMA.** Agrupamiento jerárquico que une siempre el par más cercano y promedia las distancias ponderando por tamaño de grupo. Asume reloj molecular y devuelve un árbol enraizado y ultramétrico.
5. **Visualización.** Dibuja las secuencias, las matrices de cada iteración, los pasos de UPGMA y el árbol final, y monta el GIF.

## Bucle principal de UPGMA (`procesar_datos.py`, líneas 63-71)

- **Selección del par (línea 66).** `key=min(dists,key=lambda k:(dists[k],tuple(sorted(k))))` toma la pareja de grupos con menor distancia. El segundo elemento de la clave desempata de forma determinista por nombre.
- **Recálculo de distancias (línea 67).** Para cada grupo `z` restante: `d(A∪B,z) = (|A|·d(A,z) + |B|·d(B,z)) / (|A|+|B|)`, con `|·|` el número de miembros. Es la media aritmética no ponderada entre secuencias (UPGMA). Después se eliminan las distancias de `A` y `B` y se insertan las del nuevo grupo.
- **Longitudes de rama (líneas 66 y 69).** La altura del nodo nuevo es `h = d/2`. Cada rama vale `h` menos la altura del grupo hijo (`h-cx['height']`, `h-cy['height']`). Las hojas tienen altura 0, y por eso todas quedan a la misma distancia de la raíz.
- **Nuevo grupo (línea 71).** Se guarda con sus miembros, su altura y su cadena Newick anidada. La última cadena es el árbol final.

## Observaciones

- El script comprueba (`assert`) que todas las hojas están a la misma profundidad, lo cual se cumple por construcción en UPGMA y no demuestra que los datos cumplan el reloj molecular.
- Los comentarios del código están en inglés y el código está comprimido en pocas líneas, lo que dificulta su lectura. No se ha modificado.
