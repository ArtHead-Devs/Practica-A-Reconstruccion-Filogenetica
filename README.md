# Práctica A: Reconstrucción filogenética

Resolución de la Práctica A de la asignatura **Bioinformática**: análisis del código proporcionado, implementación propia de Neighbor-Joining (NJ) y comparación con UPGMA, usando el gen mitocondrial COX1 de cinco primates.

## Autores

- Pablo Cabeza Lantigua
- Fabio Nesta Arteaga Cabrera

## Estructura del repositorio

```
.
├── practica-adn-a-arbol-filogenetico.ipynb   Cuaderno con los tres ejercicios (código propio)
├── material_partida/                     Código y datos proporcionados (no es código propio)
│   ├── procesar_datos.py                 Validación, alineamiento, distancias p y UPGMA
│   ├── generar_animacion.py              Figuras y animación de UPGMA
│   ├── genbank/                          Cinco registros GenBank de entrada
│   └── *.csv, *.fasta, *.json, *.nwk     Resultados generados por los scripts
├── figuras/                              Figuras generadas por el cuaderno
├── informe/informe.tex                   Informe en LaTeX
├── A_ReconstrucciónFilogenética.pdf      Enunciado de la práctica
├── .gitignore
├── .python-version                       Versión de Python
├── LICENSE
├── README.md
├── pyproject.toml                        Dependencias del proyecto
└── uv.lock                               Versiones fijadas de las dependencias
```

## Flujo de ramas

- `main`: enunciado y material de partida.
- `develop`: integración de todo el trabajo.
- `notebook-ejercicio-1`, `notebook-ejercicio-2`, `notebook-ejercicio-3`: cada ejercicio del cuaderno, mergeado en `develop` antes de crear la siguiente.
- `latex-informe`: informe en LaTeX y README.
- `ejercicio-1`, `ejercicio-2`, `ejercicio-3` e `informe-latex`: primera versión con scripts (histórico).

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

3. Abre `practica-adn-a-arbol-filogenetico.ipynb` en VS Code o en Jupyter, selecciona el kernel del entorno `.venv` y ejecuta las celdas en orden. El cuaderno ejecuta los scripts proporcionados sobre una copia temporal y guarda las figuras en `figuras/`.
4. Informe: compila `informe/informe.tex` con `pdflatex` (dos veces) desde la carpeta `informe/`.
