# Práctica A: Reconstrucción filogenética

Resolución de la Práctica A de la asignatura **Bioinformática**: análisis del código proporcionado, implementación propia de Neighbor-Joining (NJ) y comparación con UPGMA, usando el gen mitocondrial COX1 de cinco primates.

## Autores

- Pablo Cabeza Lantigua
- Fabio Nesta Arteaga Cabrera

## Estructura del repositorio

```
.
├── material_partida/                     Código y datos proporcionados (no es código propio)
│   ├── procesar_datos.py                 Validación, alineamiento, distancias p y UPGMA
│   ├── generar_animacion.py              Figuras y animación de UPGMA
│   ├── genbank/                          Cinco registros GenBank de entrada
│   └── *.csv, *.fasta, *.json, *.nwk     Resultados generados por los scripts
├── A_ReconstrucciónFilogenética.pdf      Enunciado de la práctica
├── .gitignore
├── .python-version                       Versión de Python
├── LICENSE
├── README.md
└── pyproject.toml                        Dependencias del proyecto
```

## Flujo de ramas

- `main`: enunciado y material de partida.
- `develop`: integración de los ejercicios.
- `ejercicio-1`: revisión y ejecución del código proporcionado.
- `ejercicio-2`: implementación propia de Neighbor-Joining.
- `ejercicio-3`: verificación y comparación con UPGMA.

## Requisitos

- Python 3.12 o superior.
- [uv](https://docs.astral.sh/uv/) como gestor de entornos y dependencias.
- Dependencias, definidas en `pyproject.toml`: `biopython`, `matplotlib`, `numpy` y `pillow`.

## Instalación y ejecución

1. Clona el repositorio y entra en la carpeta del proyecto.
2. Instala las dependencias:

   ```bash
   uv sync
   ```

3. Ejecuta los scripts proporcionados desde `material_partida/`:

   ```bash
   cd material_partida
   uv run python procesar_datos.py
   uv run python generar_animacion.py
   ```
