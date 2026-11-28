# Ejercicio 3: verificación y comparación

Código propio: `tests/test_nj.py` y `comparar.py`. Resultados completos en `resultados/comparacion.md`. Bibliotecas: `numpy`, `Biopython` (`Phylo`, y `DistanceTreeConstructor.nj` solo como referencia), `unittest`.

## 1. Verificación con una matriz pequeña

`tests/test_nj.py` usa el ejemplo clásico de 5 taxones (a-e) con árbol conocido (a-u 2, b-u 3, u-v 3, c-v 4, v-w 2, d-w 2, e-w 1). Se comprueba que la primera unión es (a, b) con ramas 2 y 3, que las distancias entre hojas del árbol coinciden con la matriz (es aditiva, NJ debe recuperarla exactamente), que se rechazan matrices no cuadradas, asimétricas, con diagonal no nula o con valores negativos, y el caso de 3 taxones. Ejecución: `uv run python -m unittest discover -s tests -v` (4 pruebas, todas correctas).

## 2. Contraste con la implementación de referencia

NJ propio frente a `DistanceTreeConstructor.nj` con las distancias de COX1: **mismas biparticiones** y diferencia máxima de **8,75·10⁻¹⁰** en las distancias entre hojas. La longitud total es 0,320282 en ambos. Los Newick pueden escribirse distinto (orden de hijos, nodo raíz bifurcado o trifurcado) y describir el mismo árbol no enraizado, por eso se comparan biparticiones y distancias entre hojas, no cadenas.

## 3. UPGMA frente a NJ (mismas distancias)

| Aspecto | UPGMA | NJ |
| --- | --- | --- |
| Agrupaciones | (Humano, Chimpancé), luego Gorila, luego Orangután, luego Gibón | Igual sin enraizar: (Humano, Chimpancé), Gorila y (Orangután, Gibón) |
| Topología sin enraizar | Coincide con NJ | Coincide con UPGMA |
| Enraizamiento | Enraizado; la raíz queda entre Gibón y el resto | No enraizado (nodo central con tres ramas); la raíz de la figura es arbitraria |
| Ramas | Humano y Chimpancé 0,04345 cada una (ultramétrico) | Humano 0,04499, Chimpancé 0,04191, Gibón 0,07815 frente a Orangután 0,07490 |
| Error absoluto total frente a la matriz p | 0,032209 | 0,028859 |

Las ramas de UPGMA son iguales para hermanos por construcción. NJ permite tasas distintas por rama y reproduce algo mejor las distancias observadas.

## 4. Reloj molecular

UPGMA supone un reloj molecular estricto: todos los linajes acumulan cambios a la misma velocidad, de modo que las distancias son proporcionales al tiempo y el árbol es ultramétrico (hojas equidistantes de la raíz). NJ no impone esa restricción: minimiza la longitud total del árbol con el criterio de `Q`, que corrige por la divergencia media de cada nodo (`r_i`), y es consistente para matrices aditivas aunque las tasas varíen. Las topologías pueden diferir cuando hay tasas muy desiguales entre linajes: UPGMA puede agrupar por error linajes de evolución lenta (atracción de ramas cortas) y separar los de evolución rápida, mientras NJ suele recuperar la topología correcta. También pueden diferir con matrices no aditivas (ruido, saturación) o con empates en la distancia mínima o en `Q`.

## 5. Limitaciones

- Un único gen mitocondrial refleja la historia del ADNmt, no necesariamente la de las especies (herencia uniparental, sin recombinación, posibles diferencias con los genes nucleares).
- La distancia p no corrige sustituciones múltiples, subestima la divergencia a distancias grandes y asume la misma tasa en todas las posiciones (la tercera posición del codón evoluciona más rápido).
- Con cinco especies y sin soporte estadístico (bootstrap) no se puede cuantificar la confianza de cada agrupación. En particular, la posición del gorila frente a humano y chimpancé depende de diferencias pequeñas entre distancias (0,1090 y 0,1005).
- El alineamiento es propio y progresivo anclado al humano, no un alineamiento múltiple con consideración de codones.
- Un árbol de distancias no distingue entre caracteres informativos, y la longitud de rama está en unidades de distancia p, no en tiempo.
