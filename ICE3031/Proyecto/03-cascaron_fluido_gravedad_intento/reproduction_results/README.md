# Cascarones esféricos

Abre **03-cascaron_vacio_gravedad_intento_fluido/main.ipynb** en Jupyter. Puedes leer el notebook y reproducir las figuras y animaciones publicadas a partir de los datos incluidos. Las corridas nuevas están desactivadas por defecto. La carpeta 02 conserva el modelo y los resultados originales. Los notebooks en 03/Intentos quedan como antecedentes.

## Reproducir desde la carpeta 03

Selecciona la carpeta 03 como directorio de trabajo. Desde el notebook puedes activar los controles en la última celda. También puedes ejecutar los siguientes comandos. Cambia /usr/bin/python3 por el intérprete que tenga DOLFINx y MUMPS.

~~~bash
python -m reproduction.workflow sweep --python /usr/bin/python3 --output new_runs
python -m reproduction.workflow audit --python /usr/bin/python3 --output new_runs
python -m reproduction.workflow render --runs new_runs --output new_figures
~~~

El barrido lanza en paralelo el caso seco y los casos de 10%, 25%, 35%, 50%, 75% y 85%. El caso seco usa 0–23 cmH₂O. Los casos con líquido usan los siete puntos de 7.67–23 cmH₂O. Los casos de 50%, 75% y 85% se inicializan a la presión alta y continúan hacia abajo. Se conservan el último punto aceptado y el registro si la continuación falla. Un código de salida distinto de cero en esos casos es un resultado del estudio. Los archivos de un barrido completo incluyen la geometría y los campos desplazados en XDMF/HDF5.

La auditoría adimensional, por defecto, usa los estados iniciales incluidos en reproduction_results/runs. Para generar esos estados desde cero, ejecuta primero:

~~~bash
python -m reproduction.workflow seeds --python /usr/bin/python3 --output new_runs
python -m reproduction.workflow audit --python /usr/bin/python3 --output new_runs --seeds new_runs
~~~

Cada trabajo guarda un registro con diagnóstico propio. El programa protege esos registros de la sobrescritura. Usa otro directorio para una repetición. Puedes correr un subconjunto con sweep --cases dry fill10, o un punto de la auditoría con audit --points 9 --coarse-only. Las opciones --start y --stop seleccionan índices de la rampa definida en config.py.

Para ensayar otra fracción con el mismo sector:

~~~bash
/usr/bin/python3 -m reproduction.solve_case new_runs/fill60 --fill .60 --start 3 --descending --startup fraction --balanced
~~~

El archivo load.csv de esa corrida contiene el volumen de cavidad para agregar el caso al gráfico. Los puntos válidos se dibujan con \(C=(V/V_0)^{1/3}\) en el eje X y \((p_i-p_{\mathrm{ext}})/98.066\) en el eje Y.

### Volver a dibujar con los resultados incluidos

~~~bash
python -m reproduction.workflow render --output new_figures
~~~

La opción --kind sweep regenera el gráfico presión–estiramiento y las animaciones. La opción --kind audit regenera las curvas adimensionales. El estiramiento equivalente es \(C=(V/V_0)^{1/3}\). Las animaciones usan estados discretos en la grilla de presión y muestran por separado los puntos sin convergencia.

## Qué se verificó

- Los resultados publicados del barrido comparan la solución analítica y los FEM sobre la malla sectorial de 292 tetraedros. Los estados guardados, registros y figuras están en reproduction_results/runs y reproduction_results/figures.
- El gráfico principal sigue las unidades y los ejes de curva_P_Vint_gajo.png. La presión interior de los casos con líquido corresponde al gas impuesto. El porcentaje de líquido se define respecto de \(V_0\), no del volumen deformado.
- El notebook distingue la normal exterior del sólido de las normales exteriores del líquido y del gas. El código de tracción emplea la normal exterior de la cavidad para expresar la tracción aplicada al sólido.
- La auditoría adimensional conserva la ley de tracción y las restricciones del modelo. La rama muestreada en la malla de 292 tetraedros gira cerca de 74.4% de llenado a 23 cmH₂O. En el ensayo de 748 tetraedros, con el mismo ancho físico de transición de 9 µm, la auditoría se detiene al detectar un \(J\) de cuadratura negativo a 55.4% nominal. Los estados intermedios de continuación no se cuentan como estados de 75% u 85%.
- El archivo inflation-run-audit.csv conserva el registro de los intentos y su concurrencia. El flujo reproducible incluye los métodos que generaron las curvas publicadas y las pruebas adimensionales. Los otros intentos exploratorios están resumidos en el registro.
