# Parámetros de simulación: cascarón esférico elastocapilar v2

Documento extraído de `cascaron_esferico_elastocapilar_v2.ipynb`. Distingue parámetros de entrada, valores derivados y resultados de la última ejecución guardada.

## Parámetros físicos

| Parámetro | Valor | Descripción |
| --- | ---: | --- |
| `R_i` | 1.0 mm | Radio interno de referencia |
| `R_e` | 1.35 mm | Radio externo de referencia |
| `mu_val` | 25 kPa | Módulo de corte del sólido |
| `kappa_stab` | 250 MPa | Parámetro de estabilización de la incompresibilidad del sólido (`1e4 * mu_val`) |
| `kappa_liq` | 125 MPa | Penalización volumétrica del líquido cuando la cavidad alcanza saturación total (`5e3 * mu_val`) |
| `gamma_free` | 0.072 N/m | Tensión superficial líquido-gas |
| `gamma_fs` | 0.025 N/m | Energía interfacial líquido-sólido |
| `gamma_sg` | 0.068 N/m | Energía interfacial sólido-gas |
| `Phi_f0` | 0.85 | Saturación lagrangiana inicial del líquido (85 %) |

| Parámetro | Valor |
| --- | ---: |
| Presión inicial, `p_ext_min` | 2 kPa |
| Presión final, `p_ext_max` | 4 kPa |

| Parámetro | Valor aproximado |
| --- | ---: |

| Ángulo de contacto, `theta_Y` | 53.33° |
