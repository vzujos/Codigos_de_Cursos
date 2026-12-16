# Proyecto ICM3818 — Flujo de aire en un bronquiolo con cavidad alveolar

Código MATLAB (también corre en GNU Octave) para Navier–Stokes 2D incompresible con
el método de proyección de Chorin, diferencias finitas en malla escalonada (MAC),
paredes rígidas.

## Cómo correr

```matlab
main_bronquiolo   % un caso (Re = 10 por defecto, malla 120x120): ~5 s
estudios          % convergencia de malla (60/120/240) + barrido Re = 1, 10, 50, 100: ~2-3 min
Re_max = 10; respiracion                                      % ciclo respiratorio (T = 4 s): ~2 min
animacion_respiracion('figs_respiracion/respiracion_Re10.mat') % video mosaico + figura de instantes
videos_campos('figs_respiracion/respiracion_Re10.mat')         % un video por campo (p, psi, omega)
elastico                                                       % paredes elasticas: estacionario + ciclo (~15 min)
graficar_elastico                                              % figuras rigido vs elastico y deformacion
videos_campos('figs_elastico/elastico_respiracion_Re100.mat')  % videos del ciclo con paredes elasticas
```
Las figuras y los `.mat` quedan en `figs/`.

## Archivos

| Archivo | Qué hace |
|---|---|
| `geometria_bronquiolo.m` | Malla y máscaras de celdas (traducción de `generar_geometria` de `diagrama.ipynb`) |
| `resolver_chorin.m` | Integración temporal hasta el estado estacionario |
| `postproceso.m` | Velocidades en centros, ψ, ω, divergencia, caudales |
| `graficar_resultados.m` | Figuras: geometría, p+(u,v), ψ, ω, detalle del alvéolo, validación |
| `metricas.m` | Δp, intensidad y centro del vórtice alveolar |
| `main_bronquiolo.m`, `estudios.m` | Scripts principales (estado estacionario) |
| `respiracion.m` | Ciclo respiratorio: entrada u(0,y,t) = Vmax·sin(2πt/T), T = 4 s; guarda 120 snapshots |
| `animacion_respiracion.m` | Video mosaico del ciclo (presión+velocidad, ψ, ω, V0(t)) y figura de ψ en 6 instantes |
| `videos_campos.m` | Un video separado por campo (presión+velocidad, ψ, ω), con V0(t) abajo; sirve para paredes rígidas y elásticas |
| `geometria_elastica.m` | Máscara de fluido con paredes desplazadas η(x) y radio alveolar r |
| `resolver_elastico.m` | Chorin + paredes elásticas (acople fluido-estructura particionado) |
| `elastico.m`, `graficar_elastico.m` | Casos con paredes elásticas y sus figuras |

## Decisiones numéricas (para el informe)

**Malla MAC.** p en centros de celda; u en caras verticales; v en caras horizontales.
Cada celda se clasifica como fluido/sólido por su centro (igual que el notebook).
Una cara de velocidad es activa solo si las dos celdas que separa son fluido; las
demás valen 0.

**Paso de Chorin.**
1. Predictor explícito: u* = uⁿ + Δt(−(u·∇)u + ν∇²u). Advección con el esquema
   donor-cell de Griebel et al. (mezcla central/upwind con peso γ = 1,2·CFL).
2. Poisson: ∇²p = (ρ/Δt)∇·u*, **solo sobre celdas fluido**. La matriz es constante:
   se factoriza una vez con Cholesky (`chol`) y en cada paso solo se hacen dos
   sustituciones.
3. Corrección: uⁿ⁺¹ = u* − (Δt/ρ)∇p.

**Condiciones de borde.**
- Entrada (x = 0): u = V₀ uniforme, v = 0, ∂p/∂n = 0.
- Salida (x = Lx): p = 0 en la cara (fantasma p_g = −p), ∂u/∂x = ∂v/∂x = 0.
- Paredes sólidas: no deslizamiento con celdas fantasma (u_fantasma = −u), ∂p/∂n = 0.
  "Presión nula en el sólido" se implementó **sacando esas celdas del sistema**,
  no imponiendo p = 0 como Dirichlet (eso forzaría p = 0 en las paredes y
  falsearía el campo de presión del canal). En los gráficos el sólido aparece en gris.

**Paso de tiempo** (estabilidad del esquema explícito, condición combinada):
Δt = 0,8 / (|u|max/dx + |v|max/dy + 2ν(1/dx² + 1/dy²)).
Nota: limitar advección y difusión por separado no basta. Con Re = 100 eso producía
una oscilación de período 2 en la salida y el caso no convergía.

**Estado estacionario:** max|∂u/∂t|·T_ref/V₀ < 10⁻⁶, con T_ref = 2R/V₀.

**Post-proceso.** ψ en nodos: ψ(i,j+1) = ψ(i,j) + u(i,j)·dy (exacto porque el campo
discreto tiene divergencia nula). ω = ∂v/∂x − ∂u/∂y en nodos, con fantasmas en
las paredes.

## Parámetros

Geometría del notebook: Lx = Ly = 12 mm, 2R = 1,8 mm, r = 1,75 mm, solapamiento 0,25r.
Aire a 37 °C: ρ = 1,14 kg/m³, ν = 1,65·10⁻⁵ m²/s. Re = V₀·2R/ν.

## Resultados de verificación (al correr `estudios.m`)

- max|∇·u| ≈ 10⁻¹², caudal de entrada = salida (error ~10⁻¹⁵).
- Perfil de u aguas abajo de la cavidad coincide con Poiseuille (u_max = 1,5V₀).
- Convergencia de malla (Re = 10):

| N | dx [mm] | Δp(x=2mm→salida) [Pa] | Poiseuille [Pa] | (ψ_max−Q)/Q |
|---|---|---|---|---|
| 60 | 0,20 | 0,05867 | 0,06450 | 4,32·10⁻² |
| 120 | 0,10 | 0,05925 | 0,06418 | 4,89·10⁻² |
| 240 | 0,05 | 0,05933 | 0,06402 | 5,12·10⁻² |

- Barrido de Reynolds (N = 120):

| Re | V₀ [m/s] | Δp [Pa] | Poiseuille [Pa] | (ψ_max−Q)/Q | centro vórtice [mm] |
|---|---|---|---|---|---|
| 1 | 0,0092 | 0,00588 | 0,00642 | 3,27·10⁻² | (6,00; 8,10) |
| 10 | 0,0917 | 0,05925 | 0,06418 | 4,89·10⁻² | (5,90; 7,90) |
| 50 | 0,458 | 0,3183 | 0,3209 | 7,39·10⁻² | (6,20; 7,70) |
| 100 | 0,917 | 0,7199 | 0,6418 | 7,15·10⁻² | (6,40; 7,70) |

## Paredes elásticas (extensión)

**Modelo de pared.**
- Canal: τ·dη/dt + η = φ(x)·(p̄(x) − p_ext)/k_c, con φ(x) = sin(πx/Lx), que empotra las paredes en la entrada y en la salida. η es el desplazamiento normal hacia afuera y p̄(x) la presión media de la sección.
- Alvéolo: τ·dr/dt + (r − r₀) = (p̄_alv − p_ext)/k_a. Es una membrana que se expande radialmente y va unida a la pared superior.
- Parámetros: k_c = k_a = 2000 Pa/m, τ = 0,05 s, p_ext = 0. Las rigideces se eligieron para que la deformación sea visible en la malla 120×120 (algunas celdas). **No están calibradas** con propiedades del tejido.

**Acople** (particionado y explícito), en cada paso:
1. Las paredes avanzan con la presión filtrada del fluido (τ_p = 10 ms). El filtro descarta los picos de presión de un solo paso del método de Chorin.
2. Se reclasifican las celdas en fluido/sólido. Si la máscara cambia, se rearma y factoriza la matriz de Poisson.
3. En las caras fluido–sólido se impone la **velocidad de la pared** (condición cinemática). Así, una pared que se expande aspira aire.

El caso estacionario arranca con una rampa suave de V₀ (0,05 s) para evitar el arranque impulsivo.

**Resultados (Re = 100, flujo constante):**

| | Rígido | Elástico |
|---|---|---|
| Δp (x = 2 mm → salida) | 0,720 Pa | 0,606 Pa (−16%) |
| (ψ_max − Q)/Q | 7,2·10⁻² | 5,2·10⁻² |
| Centro del vórtice | (6,40; 7,70) mm | (6,30; 8,00) mm |
| Deformación | — | η_max = 0,29 mm (32% de R); r: +16,9% |

En ambos casos max|∇·u| ≈ 10⁻¹¹.

**Ciclo respiratorio (Re_max = 100, T = 4 s) con dos rigideces:**

| | k = 2000 Pa/m (blanda) | k = 6000 Pa/m (rígida) |
|---|---|---|
| Inspiración: η(x_c) máx | +0,29 mm | +0,09 mm |
| Inspiración: Δr/r₀ máx | +17% | +5% |
| Espiración | Colapso: llega al límite del modelo (η = −0,5R, Δr/r₀ = −40%) | −0,065 mm, −3% |

- **Inspiración** (p > 0): la pared se expande, el canal resiste menos y la deformación se estabiliza. Hay retroalimentación negativa.
- **Espiración** (p < 0): la pared se contrae, el canal resiste más, la presión baja aún más y la pared se cierra más. Es una retroalimentación positiva. Con la pared blanda se vuelve inestable y la amplitud la fija la saturación del modelo, no una ley del tejido. El efecto se parece cualitativamente a la compresión dinámica de la vía aérea en la espiración forzada.

Archivos: `deformacion_ciclo.png` / `deformacion_ciclo_k6000.png`, `elastico_instantes_psi*.png` y los videos `elastico_respiracion_Re100*_{presion,corriente,vorticidad}`.

Para correr el caso rígido: `k_pared = 6000; casos = {'respiracion'}; elastico`, y después `graficar_elastico('_k6000')`.

**Limitaciones:**
- La pared es un modelo de resortes independientes (Winkler): sin tensión ni flexión.
- El borde de la pared es escalonado, con resolución de una celda.
- El acople es explícito y débil.
- El desplazamiento de equilibrio se satura en 0,5R (canal) y 0,4r₀ (alvéolo).
