# Práctica A: Reconstrucción filogenética

Resolución de la Práctica A de la asignatura **Bioinformática**. A partir del gen mitocondrial COX1 de cinco primates se revisa el código proporcionado (UPGMA), se implementa un método propio de **Neighbor-Joining (NJ)** y se comparan ambos. Todo el trabajo está en un único cuaderno de Jupyter, `ejercicios.ipynb`.

## Autores

- Pablo Cabeza Lantigua
- Fabio Nesta Arteaga Cabrera

## Contenido de los ejercicios

| Ejercicio | Tema | Qué hace |
| --- | --- | --- |
| 1 | Revisión del código proporcionado | Ejecuta `procesar_datos.py` y `generar_animacion.py`, comprueba que reproducen los resultados, explica cada etapa y analiza el bucle de UPGMA |
| 2 | Neighbor-Joining propio | Lee y valida `distancias.csv`, construye el árbol NJ registrando cada iteración, lo exporta en Newick y lo dibuja |
| 3 | Verificación y comparación | Prueba NJ con matrices de resultado conocido, lo contrasta con Biopython y compara UPGMA frente a NJ |

## Estructura del repositorio

```
.
├── ejercicios.ipynb                    Cuaderno con los tres ejercicios (código propio)
├── material_partida/                   Código y datos proporcionados (no es código propio)
│   ├── procesar_datos.py               Validación, alineamiento, distancias p y UPGMA
│   ├── generar_animacion.py            Figuras y animación de UPGMA
│   ├── genbank/                        Cinco registros GenBank de entrada
│   └── *.csv, *.fasta, *.json, *.nwk   Resultados generados por los scripts
├── resultados/                         Árbol NJ (arbol-nj.nwk) e iteraciones (iteraciones-nj.csv)
├── figuras/                            Árboles UPGMA y NJ dibujados por el cuaderno
├── informe/informe.tex                 Informe en LaTeX
├── A_ReconstrucciónFilogenética.pdf    Enunciado de la práctica
├── .gitignore
├── .python-version                     Versión de Python
├── LICENSE
├── README.md
├── pyproject.toml                      Dependencias del proyecto
└── uv.lock                             Versiones fijadas de las dependencias
```

## Requisitos

- Python 3.12 o superior.
- [uv](https://docs.astral.sh/uv/) como gestor de entornos y dependencias.
- Dependencias, definidas en `pyproject.toml`: `biopython`, `matplotlib`, `numpy` y `pillow`. Para el cuaderno también se usan `ipykernel`, `nbconvert` y `nbformat`, incluidos en el grupo de desarrollo.

## Instalación y ejecución

1. Clona el repositorio y entra en la carpeta del proyecto.
2. Instala las dependencias:

   ```bash
   uv sync
   ```

3. Abre `ejercicios.ipynb` en VS Code o en Jupyter, selecciona el kernel del entorno `.venv` y ejecuta las celdas en orden. También puede ejecutarse entero desde la terminal:

   ```bash
   uv run jupyter nbconvert --to notebook --execute --inplace ejercicios.ipynb
   ```

4. Informe: compila `informe/informe.tex` con `pdflatex` (dos veces) desde la carpeta `informe/`.

## Decisiones y notas por ejercicio

### Ejercicio 1

- **Ejecución sin modificar el material.** Los scripts se ejecutan sobre una copia temporal de `material_partida/`, y se comprueba que `distancias.csv`, `alineamiento-cox1.fasta`, `arbol-upgma.nwk` y `resultados.json` son idénticos a los proporcionados.
- **Bucle de UPGMA.** Está en las líneas 63-72 de `procesar_datos.py`. Se une el par de grupos con menor distancia (línea 66), las distancias se recalculan con la media ponderada por el tamaño de cada grupo (línea 67) y cada rama es la altura del nodo (`d/2`) menos la del hijo (líneas 66 y 69).

### Ejercicio 2

- **Entrada.** Se usa directamente `material_partida/distancias.csv`, como permite el enunciado.
- **Validación.** La matriz debe ser cuadrada, simétrica, con diagonal nula y sin negativos, con una tolerancia de `1e-9`. También se exigen al menos tres especies.
- **Algoritmo propio.** Se usa NumPy solo para las operaciones con matrices; no se llama a ninguna función que implemente NJ. Fórmulas:
  - `Q_ij = (n-2)·d_ij - r_i - r_j`
  - `rama_i = d_ij/2 + (r_i - r_j)/(2(n-2))`
  - `d_uk = (d_ik + d_jk - d_ij)/2`
  - Con tres nodos restantes se hace la unión final en un nodo central.
- **Salidas.** `resultados/arbol-nj.nwk` (árbol en Newick), `resultados/iteraciones-nj.csv` (par unido, Q mínimo, ramas y distancias al nuevo nodo en cada iteración) y `figuras/arbol-nj.png`. El cuaderno también muestra la matriz Q completa de cada iteración.
- **Resultado.** Se unen primero Orangután y Gibón, después Gorila, y por último Humano, Chimpancé y el resto en el nodo central.

### Ejercicio 3

- **Matrices de prueba.**
  - Ejemplo clásico de cinco taxones con árbol conocido: NJ une primero `a` y `b` con ramas 2 y 3 y recupera exactamente todas las distancias.
  - Caso de tres taxones: ramas 1, 2 y 3.
  - Se comprueba que se rechazan cuatro matrices incorrectas.
- **Comparación con Biopython.** Se usa `DistanceTreeConstructor.nj` solo como referencia. Como un mismo árbol no enraizado admite varios Newick distintos, se comparan las biparticiones y las distancias entre especies, no el texto. Resultado: misma topología y diferencias menores de `1e-9`.
- **UPGMA frente a NJ.** Sin raíz recuperan la misma topología. UPGMA es enraizado y ultramétrico; NJ es no enraizado, con ramas distintas por linaje, y se ajusta algo mejor a las distancias p.

## Licencia

Consulta el fichero [LICENSE](LICENSE).
