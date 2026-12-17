# Cascarón esférico con fluido

Abre [main.ipynb](main.ipynb) para ver los resultados y ejecutar la reproducción. Las instrucciones, los datos y los registros están en [reproduction_results/README.md](reproduction_results/README.md).

<details>
<summary>README original del proyecto</summary>

# Cascaron esferico hiperelastico: version intento de incluir el fluido

El proyecto conserva dos formulaciones independientes para el mismo problema:

- `main.py`: cascaron esferico completo con restricciones integrales para eliminar traslaciones y rotaciones rigidas.
- `main_gajo.py`: gajo azimutal con simetria impuesta en las dos caras meridionales y un grado de libertad fijado para eliminar la traslacion axial.

## Estructura

```text
cascaron_refactor/
├── main.py
├── main_gajo.py
├── config.py
├── mechanics.py
├── simulation.py
├── utils.py
├── plotting.py
└── formulations/
    ├── __init__.py
    ├── full_shell.py
    └── sector.py
```

- `config.py`: parametros y opciones PETSc comunes.
- `mechanics.py`: cinematica, ley neo-Hookeana, presiones seguidoras, restriccion de incomprensibilidad y construccion del problema no lineal.
- `formulations/full_shell.py`: espacios mixtos y restricciones integrales del cascaron completo.
- `formulations/sector.py`: transformacion del desplazamiento, condiciones de simetria y recentrado del campo exportado.
- `simulation.py`: continuacion en presion, calculo de metricas, exportacion XDMF y llamadas a los graficos.
- `utils.py`: generacion de mallas Gmsh e integracion global MPI.
- `plotting.py`: graficos basicos de diagnostico y presion-volumen.

## Ejecucion

Desde este directorio, en un entorno que tenga DOLFINx 0.11+, Gmsh, Basix, UFL, mpi4py, petsc4py, MUMPS, NumPy y Matplotlib:

```bash
python main.py
python main_gajo.py
python main_gajo_fluido.py
```

Para ejecutar con MPI, por ejemplo:

```bash
mpirun -n 4 python main.py
mpirun -n 4 python main_gajo.py
```

Los resultados se guardan por defecto en `resultados/`. Los parametros se modifican en las instancias de `SimulationConfig` y `SectorConfig` de cada punto de entrada.

`main_gajo_fluido.py` ejecuta el gajo con una fraccion inicial de liquido, presion homogenea en la fase liquida y presion impuesta en la fase gaseosa. La interfaz se aproxima como un casquete esferico usando el radio interno efectivo.

## Estado actual

Actualmente (9-12-2026 10:53), el proyecto es una copia de la versión del cascarón vacio con gravedad, donde se agregó Intentos/ con códigos que intentaron incorporar el efecto del fluido.

</details>
