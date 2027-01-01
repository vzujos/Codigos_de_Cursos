# Cascarones esféricos

Abre **03-cascaron_fluido_gravedad/main.ipynb** en Jupyter. Puedes leer el notebook y reproducir las figuras y animaciones publicadas a partir de los datos incluidos. Las corridas nuevas están desactivadas por defecto.

## Reproducir desde la carpeta

Selecciona la carpeta como directorio de trabajo. Desde el notebook puedes activar los controles en la última celda. También puedes ejecutar los siguientes comandos. Cambia /usr/bin/python3 por el intérprete que tenga DOLFINx y MUMPS.

~~~bash
python -m reproduction.workflow sweep --python /usr/bin/python3 --output new_runs
python -m reproduction.workflow render --runs new_runs --output new_figures
~~~

El barrido lanza en paralelo el caso seco y los casos de con fluido. Los casos de alto porcentaje de fluido se inicializan a la presión alta y continúan hacia abajo. Se conservan el último punto aceptado y el registro si la continuación falla. Un código de salida distinto de cero en esos casos es un resultado del estudio. Los archivos de un barrido completo incluyen la geometría y los campos desplazados en XDMF/HDF5.

Cada trabajo guarda un registro con diagnóstico propio. El programa protege esos registros de la sobrescritura. Usa otro directorio para una repetición. Puedes correr un subconjunto con sweep --cases dry fill10. Las opciones --start y --stop seleccionan índices de la rampa definida en config.py.

Para ensayar otra fracción con el mismo sector:

~~~bash
/usr/bin/python3 -m reproduction.solve_case new_runs/fill60 --fill .60 --start 3 --descending --startup fraction --balanced
~~~

### Volver a dibujar con los resultados incluidos

~~~bash
python -m reproduction.workflow render --output new_figures
~~~
