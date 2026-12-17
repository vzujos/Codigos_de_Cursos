# Cascaron esferico hiperelastico: version 2

## Estructura

```text
cascaron_refactor/
├── main.py
├── config.py
├── mechanics.py
├── simulation.py
├── utils.py
├── plotting.py
└── sector.py
```

- `main.py`: gajo azimutal con simetria impuesta en las dos caras meridionales y un grado de libertad fijado para eliminar la traslacion axial.
- `config.py`: parametros y opciones PETSc comunes.
- `mechanics.py`: cinematica, ley neo-Hookeana, presiones seguidoras, restriccion de incomprensibilidad y construccion del problema no lineal.
- `sector.py`: espacios mixtos, transformacion del desplazamiento, condiciones de simetria y recentrado del campo exportado.
- `simulation.py`: continuacion en presion, calculo de metricas, exportacion XDMF y llamadas a los graficos.
- `utils.py`: generacion de mallas Gmsh e integracion global MPI.
- `plotting.py`: graficos basicos de diagnostico y presion-volumen.

## Ejecucion

Desde este directorio, en un entorno que tenga DOLFINx 0.11+, Gmsh, Basix, UFL, mpi4py, petsc4py, MUMPS, NumPy y Matplotlib:

```bash
python main.py
```

Para ejecutar con MPI, por ejemplo:

```bash
mpirun -n 4 python main.py
```

Los resultados se guardan por defecto en `resultados/`. Los parametros se modifican en las instancias de `SimulationConfig` de cada punto de entrada.
