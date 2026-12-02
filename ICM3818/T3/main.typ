  // Initial template config
#import "config/template.typ" as template
#show: doc => template.config(doc, darkmode: false)

// Useful packages for maths, presentations and diagrams
#import "@preview/subpar:0.2.2"
#import "@preview/lilaq:0.6.0" as lq
#import "@preview/physica:0.9.8": grad, div, curl, laplacian, vb, vu, dv, pdv


#show ref: it => {
  let eq = math.equation
  let el = it.element
  // Skip all other references.
  if el == none or el.func() != eq { return it }
  // Override equation references.
  link(el.location(), numbering(
    el.numbering,
    ..counter(eq).at(el.location())
  ))
}
  
#show: body => context {
  let labels = query(math.equation.where(block: true))
    .filter(eq => eq.has("label"))
    .map(eq => eq.label)
    .dedup()
  if labels.len() == 0 {
    return body
  }
  show selector.or(..labels): set math.equation(numbering: "(1)")
  body
}


#include "content/portada_tarea.typ"


+ Dado el siguiente dominio en 2D formado por 36 celdas cuadradas de igual dimensión que alberga un sistema bi-fásico (fluido de referencia y fluido original). En cada celda se indica la fracción de la fase de referencia $C_(i j)$. (1 = 100% fase de referencia y 0.0 = 100% fase original). La densidad de la fase original es igual a $rho_0 = 1.0$ y la densidad de la fase de referencia $rho_R = 2.0$. La viscosidad de la fase original es de $mu_0 = 0.01$ y la viscosidad de la fase de referencia es $mu_R = 0.02$. La tensión superficial entre ambas fases es $sigma = 10$.

  #figure(
    image("assets/canvas.png", width:50%),
  )

  #colbreak()
  + *Sobre el dominio 2D, y en las celdas que corresponda, grafique el segmento rectilíneo según el método PLIC. Entregue la ecuación (pendiente $m_x$, $m_y$ e intercepto $alpha$) para cada segmento rectilíneo con respecto del origen indicado (extremo inferior izquierdo). (20 pts)*

    #figure(
      image("assets/canvas2.png", width:50%),
    )

    *Respuesta*

    Se agregan celdas fantasmas alrededor del dominio con condición de gradiente normal nulo, de modo que
    $
      C_(0,j) = C_(1,j), quad C_(N_x+1,j) = C_(N,j) \ C_(i,0) = C_(i,1), quad C_(i,N_y+1) = C_(i,N_y)
    $
    El vector normal $vb(m) = - grad C$ se obtiene a partir de las normales en las 4 esquinas de una celda como
    $
      m_(x,i+1/2, j+1/2) &= -1/(2h) (C_(i+1, j+1) + C_(i+1,j) - C_(i, j+1) - C_(i, j)) \
      m_(y, i+1/2, j+1/2) &= -1/(2h) (C_(i+1, j+1) - C_(i+1,j) + C_(i, j+1) - C_(i, j))
    $ 
    luego se promedian para el centro de la celda y se normaliza
    $
      vb(m)_(i,j) = 1/4 ( vb(m)_(i+1/2, j+1/2) + vb(m)_(i+1/2, j-1/2) + vb(m)_(i-1/2, j+1/2) + vb(m)_(i-1/2, j-1/2) )\
      m_x = (m_x) / (|m_x|+|m_y|), quad m_y = (m_y) / (|m_x|+|m_y|)
    $
    y se calcula el intercepto local $tilde(alpha)$ como
    $
    m_1 = min(|m_x|, |m_y|), quad m_2 = max(|m_x|, |m_y|) \
    A = min(C_(i,j), 1-C_(i,j)) \
    tilde(alpha) = cases(
      sqrt(2m_1m_2A)"," & quad A < m_1/(2m_2), 
      A m_2 + 1/2 m_1"," & quad A >= m_1/(2m_2)
    ) \
    alpha = cases(
      tilde(alpha) & quad C_(i,j) <= 0.5, 
      1-tilde(alpha) & quad C_(i,j) > 0.5
   
    )
    $

    Con esto, se calculan las pendientes $m_x$, $m_y$ e intercepto global $alpha$ a partir de la ecuación de la recta $m_x x + m_y y = alpha$.

    Para $N_x=N_y=6$, $Delta x = Delta y = h = 0.1$, los valores de $m_x$, $m_y$ y $alpha$ para cada celda medido desde el origen se muestran en la @tab:1:
    #figure(
      table(
      columns: 6,
      align: center,
      inset: 5pt,
      stroke: 0.5pt,
      table.header(
        [*Celda $(i,j)$*],
        [*$C_(i,j)$*],
        [*$m_x$*],
        [*$m_y$*],
        [*$alpha$*],
        [*$m_x x+m_y y=alpha$*]
      ),
      [$ (1,5) $],
      [$0.80$],
      [$0.048$],
      [$0.952$],
      [$0.460$],
      [$0.048 x + 0.952 y = 0.460$],

      [$ (2,5) $],
      [$0.70$],
      [$0.275$],
      [$0.725$],
      [$0.382$],
      [$0.275 x + 0.725 y = 0.382$],

      [$ (3,5) $],
      [$0.25$],
      [$0.438$],
      [$0.562$],
      [$0.348$],
      [$0.438 x + 0.562 y = 0.348$],

      [$ (3,4) $],
      [$0.70$],
      [$0.510$],
      [$0.490$],
      [$0.310$],
      [$0.510 x + 0.490 y = 0.310$],

      [$ (4,4) $],
      [$0.30$],
      [$0.533$],
      [$0.467$],
      [$0.339$],
      [$0.533 x + 0.467 y = 0.339$],

      [$ (4,3) $],
      [$0.60$],
      [$0.540$],
      [$0.460$],
      [$0.309$],
      [$0.540 x + 0.460 y = 0.309$],

      [$ (5,3) $],
      [$0.20$],
      [$0.568$],
      [$0.432$],
      [$0.345$],
      [$0.568 x + 0.432 y = 0.345$],

      [$ (5,2) $],
      [$0.60$],
      [$0.720$],
      [$0.280$],
      [$0.373$],
      [$0.720 x + 0.280 y = 0.373$],

      [$ (5,1) $],
      [$0.70$],
      [$0.952$],
      [$0.048$],
      [$0.450$],
      [$0.952 x + 0.048 y = 0.450$],
    ),
    caption: [Valores de $m_x$, $m_y$ y $alpha$ para cada celda mixta.]
    )<tab:1>

    A partir de estos valores que generan ecuaciones de recta $m_x x + m_y y = alpha$, se grafican los segmentos rectilíneos en cada celda mixta como se aprecia en la @fig:1.

    #figure(
      image("assets/fig_a.png", width:66%),
      caption: [Segmentos rectilíneos en cada celda mixta según método PLIC.],
    )<fig:1>

    #v(2em)

  + *A partir del mismo dominio 2D y las velocidades especificadas en el lado Oeste y Sur. Calcule el campo de velocidad $u$ y $v$ (malla escalonada) y la presión $P$ (malla colocada). Utilice el método de la corrección de la velocidad con la presión (proyección de presión de Chorin), considerando un promedio aritmético de la densidad y un promedio armónico para la viscosidad en las celdas mixtas. Realice este cálculo para un solo paso de $Delta t = 0.01$ (20 pts)*

    #figure(
      image("assets/canvas3.png", width:50%),
    )

    *Respuesta*

    La densidad y viscosidad dinámica se calculan como el promedio aritmético y armónico respectivamente, como

    $
    rho_(i j) = C_(i j) rho_R + (1 - C_(i j)) rho_0 \
    mu_(i j) = ( C_(i j) / mu_R + (1 - C_(i j)) / mu_0 )^(-1)
    $

    $
    rho_(i+1/2, j) = 1/2 ( rho_(i+1, j) + rho_(i, j) ) \
    rho_(i, j+1/2) = 1/2 ( rho_(i, j+1) + rho_(i, j) ) \
    mu_(i+1/2, j+1/2) = 4 ( 1/mu_(i+1, j) + 1/mu_(i, j+1) + 1/mu_(i+1, j+1) + 1/mu_(i, j) )^(-1) \
    $

    Para calcular la velocidad intermedia $(u^*,v^*)$ que no cumplen incompresibilidad, se calcula:

    $
    u^*_(i+1/2,j) = u^n_(i+1/2,j) + Delta t (-A^n_(x, i+1/2,j) + D^n_(x,i+1/2,j)(rho_(i+1/2,j))^(-1) ) \
    v^*_(i,j+1/2) = v^n_(i,j+1/2) + Delta t (-A^n_(y, i,j+1/2) + D^n_(y,i,j+1/2)(rho_(i,j+1/2))^(-1) )
    $
    donde $D^n_x$, $D^n_y$ se calculan con el tensor de tensiones viscosas $vb(T)^v$ como

    $
    D^n_(x, i+1/2,j) = 1/(Delta x ) (T^(v,x x)_(i+1,j) - T^(v,x x)_(i,j)) + 1/(Delta y) ( T^(v, x y)_(i+1/2,j+1/2) - T^(v, x y)_(i+1/2,j-1/2)) \
    D^n_(y, i,j+1/2) = 1/(Delta y ) (T^(v,y y)_(i,j+1) - T^(v,y y)_(i,j)) + 1/(Delta x) ( T^(v, x y)_(i+1/2,j+1/2) - T^(v, x y)_(i-1/2,j+1/2)) \
    $
    donde a su vez, el tensor de tensiones viscosas se obtiene para un fluido Newtoniano que depende de la viscosidad y linealmente de la velocidad como

    $
    T^(v,x x)_(i,j) = 2 mu^n_(i,j) pdv(u,x)_(i,j) = 2 mu^n_(i,j) (u^n_(i+1/2,j)-u^n_(i-1/2,j))/(Delta x) \
    T^(v,y y)_(i,j) = 2 mu^n_(i,j) pdv(v,y)_(i,j) = 2 mu^n_(i,j) (v^n_(i,j+1/2)-v^n_(i,j-1/2))/(Delta y) \
    T^(v,x y)_(i+1/2,j+1/2) = [mu^n (pdv(u,y)+pdv(v,x))]_(i+1/2,j+1/2) = mu^n_(i+1/2,j+1/2) ( (u^n_(i+1/2,j+1)-u^n_(i+1/2,j))/(Delta y) + (v^n_(i+1,j+1/2)-v^n_(i,j+1/2))/(Delta x) )
    $

    Para la presión, se resuelve la ecuación de Poisson discretizada mediante SOR con $beta=1.2$.

    $
    (2 Delta t)/(Delta x^2) (
      (P_(i+1,j) - P_(i,j)) / (rho_(i+1,j)^n + rho_(i,j)^n)
      - (P_(i,j) - P_(i-1,j)) / (rho_(i,j)^n + rho_(i-1,j)^n)
    )
    + (2 Delta t)/(Delta y^2) (
      (P_(i,j+1) - P_(i,j)) / (rho_(i,j+1)^n + rho_(i,j)^n)
      - (P_(i,j) - P_(i,j-1)) / (rho_(i,j)^n + rho_(i,j-1)^n)
    )
    = (
      (u_(i+1/2,j)^* - u_(i-1/2,j)^*)/(Delta x)
      + (v_(i,j+1/2)^* - v_(i,j-1/2)^*)/(Delta y)
    )
    $
    Finalmente, se corrige la velocidad $vb(u)^*$ con la presión para obtener la velocidad corregida $vb(u)^(n+1)$ que si cumple incompresibilidad:

    $
    u^(n+1)_(i+1/2,j) = u^*_(i+1/2,j) - (Delta t)/(rho_(i+1/2,j)^n) (P_(i+1,j) - P_(i,j)) / (Delta x ) \
    v^(n+1)_(i,j+1/2) = v^*_(i,j+1/2) - (Delta t)/(rho_(i,j+1/2)^n) (P_(i,j+1) - P_(i,j)) / (Delta y)
    $

    Para las condiciones iniciales, se inicializan las velocidades $u^0_(i,j), v^0_(i,j)$ y presión $P^0_(i,j)$ en 0, y como condición de borde impuesta, se considera presión nula en las salidas. Las condiciones de borde en la malla escalonada para la velocidad y presión son:
    $
    lr(pdv(v,x) |)_(x=0) = lr(pdv(u,y) |)_(y=0) = 0 \
    lr(pdv(u^*,x) |)_(x=0.6) = lr(pdv(v^*,y) |)_(y=0.6) = 0 \
    lr(pdv(P,x) |)_(x=0) = lr(pdv(P,y) |)_(y=0) = 0 \
    $

    $
    u_(i+1/2,0) = u_(i+1/2,1), & quad i in [1,6] \
    v_(0,j+1/2) = v_(1,j+1/2), & quad j in [1,6] \

    v_(i,1/2) = v^(n+1)_(i,1/2) = {0.3, 0.3, 0.2, 0.2, 0.1, 0.1}, & quad i in [1,6] \
    u_(1/2,j) = u^(n+1)_(1/2,j) = {0.3, 0.3, 0.2, 0.2, 0.1, 0.1}, & quad j in [1,6] \

    u^*_(i+1/2,7) = u^*_(i+1/2,6), quad v^*_(i,6+1/2) = v^*_(i,5+1/2), quad u^(n+1)_(i+1/2,7) = u^(n+1)_(i+1/2,6), & quad i in [1,6] \
    u^*_(6+1/2,j) = u^*_(5+1/2,j), quad v^*_(7,j+1/2) = v^*_(6,j+1/2), quad v^(n+1)_(7,j+1/2) = v^(n+1)_(6,j+1/2), & quad j in [1,6] \
    
    P_(i,0) = P_(i,1), quad P_(i,7) = 0, & quad i in [1,6] \
    P_(0,j) = P_(1,j), quad P_(7,j) = 0, & quad j in [1,6] \
    $

    Con todo esto, para los valores de $rho_0=1.0$, $rho_R=2.0$, $mu_0=0.01$, $mu_R=0.02$, y $Delta t = 0.01$ se calculan los campos de velocidad y presión que se muestran en la @fig:2:

    #figure(
      image("assets/fig_b.png", width:66%),
      caption: [Campo de velocidades $u$ (azul), $v$ (rojo) y presión $P$ para $Delta t= 0.01$.],
    )<fig:2>


    Para asegurar que la implementación tenga sentido físico, se comprueba conservación de flujo en los bordes, y se comprueba que la divergencia de la velocidad sea nula. Se obtuvo que el flujo es $Q_"in" = Q_"out" = 0.24$ y que la divergencia más grande es $|div vb(u)_(i,j)| = 1.38 dot 10^(-8)$.
    $
    Q_"in" &= sum_(j=1)^(N_y) u_(1/2, j) Delta y + sum_(i=1)^(N_x) v_(i, 1/2) Delta x quad = quad  Q_"out" &= sum_(j=1)^(N_y) u_(N_x + 1/2, j) Delta y + sum_(i=1)^(N_x) v_(i, N_y + 1/2) Delta x \
    $

    // Condición discreta de divergencia nula por celda
    $
    div vb(u)_(i,j) = (u^(n+1)_(i+1/2, j) - u^(n+1)_(i-1/2, j)) / (Delta x) + (v^(n+1)_(i, j+1/2) - v^(n+1)_(i, j-1/2)) / (Delta y) = 0
    $



    #v(200em)

  + *A partir del resultado en b) proceda con la advección del frente (PLIC) que separa la fase original de la fase de referencia. Para lo cual, calcule las nuevas fracciones de volumen $C_(i j)$ en las celdas (considere que solo puede haber transferencia de masa desde una celda completamente llena con una de las 2 fases hacia las celdas vecinas que son mixtas). Con estos valores vuelva a calcular los segmentos rectilíneos en cada celda mixta y grafíquelos para ilustrar la advección del frente entre las 2 fases. (20 pts)*

    #figure(
      image("assets/canvas4.png", width:50%),
    )

    $
      C_(i j)^(t+1) = C_(i j)^(t) - Delta t ( u_(i j) (C_(i+1, j)^(t) - C_(i-1, j)^(t)) / (2 Delta x) + v_(i j) (C_(i, j+1)^(t) - C_(i, j-1)^(t)) / (2 Delta y))
    $<eq:1>

    *Respuesta*

    Para calcular el color en el siguiente paso $C_(i j)^(t+1)$ se obtienen las velocidades en el centro de la celda como
    $
    u_(i j) = 1/2 ( u^(t+1)_(i+1/2, j) + u^(t+1)_(i-1/2, j) ) \
    v_(i j) = 1/2 ( v^(t+1)_(i, j+1/2) + v^(t+1)_(i, j-1/2) )
    $
    Luego, se aplica la Ecuación @eq:1 para calcular el nuevo color en todas las celdas, pero considerando solo transferencia entre celdas llenas hacia mixtas vecinas, e imponiendo gradiente normal nulo en los bordes. Con esto, se vuelve a calcular los segmentos rectilíneos en cada celda mixta según el método PLIC. 
    En la @fig:3 se muestran los nuevos segmentos rectilíneos en cada celda mixta para $t+Delta t$ en azul, y en rojo se muestran los segmentos originales, y en la @tab:2 se muestran los nuevos valores de $C_(i,j)$.

    #figure(
      table(
        columns: 6,
        align: center,
        inset: 5pt,
        stroke: 0.5pt,
        table.header(
          [*Celda $(i,j)$*],
          [*$C_(i,j)$*],
          [*$m_x$*],
          [*$m_y$*],
          [*$alpha$*],
          [*$m_x x + m_y y = alpha$*]
        ),

        [$ (1,6) $],
        [$0.01$],
        [$0.036$],
        [$0.964$],
        [$0.485$],
        [$0.036 x + 0.964 y = 0.485$],

        [$ (2,6) $],
        [$0.01$],
        [$0.195$],
        [$0.805$],
        [$0.428$],
        [$0.195 x + 0.805 y = 0.428$],

        [$ (3,6) $],
        [$0.00$],
        [$0.379$],
        [$0.621$],
        [$0.390$],
        [$0.379 x + 0.621 y = 0.390$],

        [$ (1,5) $],
        [$0.82$],
        [$0.051$],
        [$0.949$],
        [$0.460$],
        [$0.051 x + 0.949 y = 0.460$],

        [$ (2,5) $],
        [$0.71$],
        [$0.280$],
        [$0.720$],
        [$0.381$],
        [$0.280 x + 0.720 y = 0.381$],

        [$ (3,5) $],
        [$0.25$],
        [$0.440$],
        [$0.560$],
        [$0.347$],
        [$0.440 x + 0.560 y = 0.347$],

        [$ (4,5) $],
        [$0.00$],
        [$0.479$],
        [$0.521$],
        [$0.357$],
        [$0.479 x + 0.521 y = 0.357$],

        [$ (3,4) $],
        [$0.71$],
        [$0.511$],
        [$0.489$],
        [$0.311$],
        [$0.511 x + 0.489 y = 0.311$],

        [$ (4,4) $],
        [$0.31$],
        [$0.532$],
        [$0.468$],
        [$0.339$],
        [$0.532 x + 0.468 y = 0.339$],

        [$ (5,4) $],
        [$0.00$],
        [$0.546$],
        [$0.454$],
        [$0.359$],
        [$0.546 x + 0.454 y = 0.359$],

        [$ (4,3) $],
        [$0.61$],
        [$0.539$],
        [$0.461$],
        [$0.310$],
        [$0.539 x + 0.461 y = 0.310$],

        [$ (5,3) $],
        [$0.20$],
        [$0.566$],
        [$0.434$],
        [$0.345$],
        [$0.566 x + 0.434 y = 0.345$],

        [$ (6,3) $],
        [$0.00$],
        [$0.615$],
        [$0.385$],
        [$0.388$],
        [$0.615 x + 0.385 y = 0.388$],

        [$ (5,2) $],
        [$0.61$],
        [$0.715$],
        [$0.285$],
        [$0.372$],
        [$0.715 x + 0.285 y = 0.372$],

        [$ (6,2) $],
        [$0.01$],
        [$0.796$],
        [$0.204$],
        [$0.423$],
        [$0.796 x + 0.204 y = 0.423$],

        [$ (5,1) $],
        [$0.72$],
        [$0.949$],
        [$0.051$],
        [$0.450$],
        [$0.949 x + 0.051 y = 0.450$],

        [$ (6,1) $],
        [$0.01$],
        [$0.959$],
        [$0.041$],
        [$0.483$],
        [$0.959 x + 0.041 y = 0.483$],
      ),
      caption: [Valores de $C_(i,j)$, $m_x$, $m_y$ y $alpha$ para las celdas consideradas.]
    )<tab:2>

    #figure(
      image("assets/fig_c.png", width:66%),
      caption: [Nuevos segmentos rectilíneos en cada celda mixta (PLIC) para $t+Delta t$.],
    )<fig:3>

    #v(200em)

  + *A partir del resultado en a). Considere los puntos medios de cada segmento rectilíneo y genere un arreglo con las coordenadas $x$ e $y$ de cada punto. Luego interpole entre todos estos puntos un polinomio de Legendre de orden 3 (ver transparencias). Grafique esta función sobre el dominio 2D. (15 pts)*

    #import "@preview/subpar:0.2.2"

    #subpar.grid(
      figure(image("assets/canvas5.png", width:100%)), <a>,
      figure(image("assets/canvas6.png", width:100%),), <b>,
      columns: (1fr, 1fr)
    )

    #v(2em)

    *Respuesta*

    Primero se busca el punto medio de cada segmento rectilíneo en cada celda mixta a través de las coordenadas de cada segmento (obtenidos con las ecuaciones de recta en @tab:1). En la @tab:3 se muestran las coordenadas de cada punto medio de cada segmento, así como las coordenadas de los extremos.

    #figure(
      table(
      columns: 5,
      align: center,
      inset: 5pt,
      stroke: 0.5pt,
      table.header(
        [*Celda $(i,j)$*],
        [*$k$*],
        [*$(x_m^((k)), y_m^((k)))$*],
        [*$(x_1^((k)), y_1^((k)))$*],
        [*$(x_2^((k)), y_2^((k)))$*],
      ),
      [$ (1,5) $],
      [$1$],
      [$(0.050, 0.480)$],
      [$(0.000,0.482)$],
      [$(0.100,0.478)$],

      [$ (2,5) $],
      [$2$],
      [$(0.150,0.470)$],
      [$(0.100,0.489)$],
      [$(0.200,0.451)$],

      [$ (3,5) $],
      [$3$],
      [$(0.240,0.431)$],
      [$(0.200,0.462)$],
      [$(0.280,0.400)$],

      [$ (3,4) $],
      [$4$],
      [$(0.262,0.360)$],
      [$(0.300,0.321)$],
      [$(0.224,0.400)$],

      [$ (4,4) $],
      [$5$],
      [$(0.336,0.341)$],
      [$(0.300,0.383)$],
      [$(0.373,0.300)$],

      [$ (4,3) $],
      [$6$],
      [$(0.359,0.252)$],
      [$(0.400,0.203)$],
      [$(0.317,0.300)$],

      [$ (5,3) $],
      [$7$],
      [$(0.428,0.236)$],
      [$(0.400,0.273)$],
      [$(0.455,0.200)$],

      [$ (5,2) $],
      [$8$],
      [$(0.460,0.150)$],
      [$(0.479,0.100)$],
      [$(0.441,0.200)$],

      [$ (5,1) $],
      [$9$],
      [$(0.470,0.050)$],
      [$(0.472,0.000)$],
      [$(0.467,0.100)$],
      ),
    caption: [Coordenadas de los puntos medios de cada segmento rectilíneo $(x_m^((k)), y_m^((k)))$ y sus extremos $(x_1^((k)), y_1^((k)))$ y $(x_2^((k)), y_2^((k)))$ de cada celda mixta $k$.]
    )<tab:3>
    
    donde se calcula el punto medio como
    $
    (x_m^((k)), y_m^((k))) = ((x_1^((k)) + x_2^((k)))/2, (y_1^((k)) + y_2^((k)))/2), quad forall k >= 1
    $

    En base a esto, se interpola un polinomio de Legendre de orden 3 entre cada 4 puntos medios de la forma
    $
    vb(x)^((3))(u) &= -1/6(u-1)(u-2)(u-3) vb(x)_0 + 1/2 u(u-2)(u-3) vb(x)_1 - 1/2 u(u-1)(u-3) vb(x)_2 + 1/6 u(u-1)(u-2) vb(x)_3 \
    $
    donde $vb(x)_i equiv (x_m^((i)), y_m^((i)))$ son los puntos medios de cada segmento rectilíneo y $u in [0,3]$ es un parámetro de interpolación. 
    
    Para interpolar entre todos los puntos, se repite este proceso para cada 4 puntos consecutivos ${vb(x)_m^((k-1)), vb(x)_m^((k)), vb(x)_m^((k+1)), vb(x)_m^((k+2))}$, donde los tramos intermedios $k in [2,7]$ se 
    parametrizan con $u in [1,2]$, y los extremos $k=1$ y $k=8$ se parametrizan con los primeros y útlimos 4 puntos con $u in [0,1]$ y $u in [2,3]$ , respectivamente. 
    
    En la @fig:4 se muestran los tramos de polinomios de Legendre de orden 3 sobre los puntos medios de cada segmento rectilíneo original.
    
        
    
    #figure(
      image("assets/fig_d.png", width:66%),
      caption: [Tramos de polinomios de Legendre de orden 3 sobre los puntos medios de cada segmento rectilíneo original.],
    )<fig:4>

    #v(2em)

  + *Agregue 2 puntos entre cada punto medio, ampliando el arreglo con las nuevas coordenadas $x$ e $y$. Advecte cada punto del arreglo según el campo de velocidad obtenido en b) integrando según el paso de tiempo $Delta t$. Genere el nuevo arreglo de puntos $x$ e $y$ graficándolos sobre el dominio 2D. (15 pts)*

    #subpar.grid(
      figure(image("assets/canvas7.png", width:100%)), <a>,
      figure(image("assets/canvas8.png", width:100%),), <b>,
      columns: (1fr, 1fr)
    )

    #v(2em)

    *Respuesta*

    Para agregar 2 puntos entre cada punto medio, se evalua cada polinomio de Legendre en tercios del intervalos de $u$ usado ($u = {4/3, 5/3}$ para tramos intermedios, $u = {1/3, 2/3}$, $u={7/3, 8/3}$ para los extremos).

    Junto con los puntos nuevos, se advecta cada punto medio a través de las velocidades en dichos puntos, las que se interpolan con las velocidades de la malla escalonada usando una ponderación por área:

    $
    w^((k))_(i,j) (vb(x)^((k))) = d(r_x) d(r_y), quad r_x = (x^((k))-x_i)/(Delta x), quad r_y = (y^((k))-y_j)/(Delta y) \

    d(r) = cases(1-r & quad 0<=r<1, 1+r & quad -1<r<0, 0 & quad |r|>= 1) \

    vb(u)^((k)) (vb(x)^((k))) = sum_(i,j) vb(u)_(i,j) w^((k))_(i,j) \
    $

    Luego, la posición de cada punto del frente en $t+1$ será
    $
    vb(x)^((k), t+1) = vb(x)^((k), t) + vb(u)^((k))  Delta t \
    $

    En la @fig:5 se muestran los puntos originales más los puntos agregados del frente (rojo), y los puntos advectados (azul) para $Delta t= 0.01$.

    #figure(
      image("assets/fig_e.png", width:66%),
      caption: [Polinomio con 2 puntos nuevos entre cada punto medio en la configuración original (rojo) y advectado (azul) para $Delta t= 0.01$.],
    )<fig:5>

    #v(200em)

  + *Sobre este arreglo de puntos efectúe un balance de fuerzas por unidad de área entre la presión y la tensión superficial a lo largo de los ejes x e y en cada celda mixta de manera de encontrar las nuevas coordenadas de los puntos anteriormente añadidos. Grafíquelos una vez más. (10 pts)*

    #figure(
      image("assets/canvas9.png", width:25%),
    )

    Hint: puede encontrar la tangente al polinomio de Legendre simplemente derivándolo con respecto del parámetro u y evaluándolo en el punto de interés.

    *Respuesta*

    Primero se calcula la tangente a cada polinomio de Legendre a partir de su derivada respecto al parámetro $u$

    $
    dv(x^((3)), u)(u) = -1/6(3u^2-12u+11) vb(x)_0 + 1/2(3u^2-10u+6) vb(x)_1 - 1/2(3u^2-8u+3) vb(x)_2 + 1/6(3u^2-6u+2) vb(x)_3 \
    $

    *Respuesta*

    Para determinar el efecto combinado de la presión y la tensión superficial sobre los marcadores advectados $vb(x)^((k), t+1)$, primero se identifica la celda mixta $(i,j)$ que contiene a cada marcador mediante

    $ i = floor(x_f^((l),"adv") / (Delta x)) + 1, quad j = floor(y_f^((l),"adv") / (Delta y)) + 1 $

    En cada celda mixta $(i,j)$, la fuerza neta de presión por unidad de área (equivalente a fuerza por unidad de volumen en 2D de profundidad unitaria) se obtiene a partir del campo de presión calculado en el inciso b) mediante diferencias finitas centradas de segundo orden:

    $ vb(f)_P = -nabla P_(i,j) = -( (P_(i+1,j) - P_(i-1,j)) / (2 Delta x), (P_(i,j+1) - P_(i,j-1)) / (2 Delta y)) $

    Por otro lado, la fuerza de tensión superficial por unidad de longitud de arco se relaciona con la curvatura $kappa$ y la normal unitaria $vu(n)$ mediante las fórmulas de Frenet-Serret, de modo que para un coeficiente de tensión superficial constante se cumple

    $ sigma kappa vu(n) = sigma (dif vb(t)) / (dif s) $

    Integrando a lo largo del sub-segmento de interfaz $[s_1, s_2]$ asociado a cada punto marcador (de ancho $Delta u = 1/3$, delimitado por $u_1 = u - 1/6$ y $u_2 = u + 1/6$ en el parámetro de interpolación) y distribuyendo dicha fuerza sobre el área de la celda $Delta x Delta y$, la fuerza de tensión superficial por unidad de área resulta:

    $ vb(f)_sigma = 1 / (Delta x Delta y) integral_(s_1)^(s_2) sigma kappa vu(n) dif s = (sigma (vb(t)_2 - vb(t)_1)) / (Delta x Delta y) $

    donde los vectores tangentes unitarios $vb(t)_1 = vb(t)(u_1)$ y $vb(t)_2 = vb(t)(u_2)$ se obtienen normalizando la derivada del polinomio interpolador de Legendre de orden 3 respecto del parámetro $u$:

    $ (dif vb(x)^((3))) / (dif u)(u) = -1/6 (3u^2 - 12u + 11) vb(x)_0 + 1/2 (3u^2 - 10u + 6) vb(x)_1 - 1/2 (3u^2 - 8u + 3) vb(x)_2 + 1/6 (3u^2 - 6u + 2) vb(x)_3 $

    $ vb(t)(u) = (dif vb(x)^((3)) \/ dif u) / norm(dif vb(x)^((3)) \/ dif u) $

    En los puntos medios originales interiores ($u = u_"fin"$), $vb(t)_1$ se evalúa en $u_"fin" - 1/6$ del tramo actual y $bold(t)_2$ en $u_"ini" + 1/6$ del tramo adyacente, mientras que en los extremos globales del frente se utiliza medio sub-segmento.

    Aplicando el balance de fuerzas por unidad de área a lo largo de los ejes $x$ e $y$ en cada celda mixta:

    $ sum vb(f) = vb(f)_P + vb(f)_sigma = rho_"mix" vb(a) $

    con $rho_"mix" = rho_R C_(i,j)^(t + Delta t) + rho_0 (1 - C_(i,j)^(t + Delta t))$, se integra la aceleración resultante en el paso de tiempo $Delta t = 0.01$ para obtener las coordenadas corregidas de los puntos del frente:

    $ x_f^((l),"bal") = x_f^((l),"adv") + (Delta t^2) / rho_"mix" (f_(P,x) + f_(sigma,x)) $

    $ y_f^((l),"bal") = y_f^((l),"adv") + (Delta t^2) / rho_"mix" (f_(P,y) + f_(sigma,y)) $

    #figure(
      image("assets/fig_f.png", width: 66%),
      caption: [Frente advectado (azul) y el nuevo frente (verde) con balance de presión y tensión superficial para $Delta t = 0.01$.],
    ) <fig6>

    En la @fig6 se observa que el gradiente de presión interno ($bold(f)_P$, dirigido hacia el exterior de la fase de referencia) tiende a expandir el frente, mientras que la tensión superficial ($bold(f)_sigma$, dirigida hacia el centro de curvatura) se opone a dicho desplazamiento. En las zonas de mayor curvatura local a lo largo de la diagonal mixta, la componente capilar supera al gradiente de presión y desplaza los marcadores levemente hacia el interior de la fase de referencia, suavizando las ondulaciones introducidas por la interpolación cúbica; en cambio, en los extremos superior izquierdo e inferior derecho, donde la interfaz es casi plana ($bold(t)_2 approx bold(t)_1$), la fuerza capilar es despreciable y ambas curvas prácticamente coinciden.


#pagebreak()

//#bibliography("bibliography.yml", style:"ieee")

#v(2em)
#set heading(numbering: none)
#show raw: set text(size: 8pt)

= Anexo<anexo>

== Código MATLAB

#columns(2)[
*main_T3.m:*

#raw(read("content/main_T3.m"), lang: "Matlab")
#colbreak()

*graficos_T3.m:*

#raw(read("content/graficos_T3.m"), lang: "Matlab")
]
