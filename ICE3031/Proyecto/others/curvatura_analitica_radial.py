import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import Slider


def resolver_sistema(R: float, Phi: float, theta: float, tol: float = 1e-12):
  """Resuelve k = R_f / R, R_f, alpha y beta dados R, Phi en (0, 1) y theta en (0, pi)."""
  cos_t = np.cos(theta)
  objetivo = 4.0 * Phi
  L_theta = (1.0 + cos_t) ** 2 * (2.0 - cos_t)

  # Caso límite: curvatura nula (cuerda recta horizontal, |R_f| -> infinito)
  if abs(objetivo - L_theta) < 1e-9:
    alpha = np.pi - theta
    return np.inf, np.inf, alpha, 0.0, L_theta

  if objetivo < L_theta:
    sigma, k_positivo = 1.0, True  # R_f > 0 (curvatura hacia abajo)
  else:
    sigma, k_positivo = -1.0, False  # R_f < 0 (curvatura hacia arriba)

  def f(k: float) -> float:
    k2 = k * k
    k3 = k2 * k
    k4 = k2 * k2
    num = (
        k2 * cos_t * cos_t
        + 2.0 * k * (1.0 + k2) * cos_t
        - (2.0 + k2 + 2.0 * k4)
    )
    den = np.sqrt(1.0 + k2 - 2.0 * k * cos_t)
    return 2.0 * (1.0 + k3) + sigma * (num / den) - objetivo

  if k_positivo:
    low, high = 0.0, 1.0
    while f(high) < 0.0:
      low = high
      high *= 2.0
  else:
    low, high = -1.0, 0.0
    while f(low) > 0.0:
      high = low
      low *= 2.0

  for _ in range(120):
    mid = 0.5 * (low + high)
    if high - low <= tol * max(1.0, abs(mid)):
      break
    if f(mid) < 0.0:
      low = mid
    else:
      high = mid

  k_sol = 0.5 * (low + high)
  s = np.sqrt(1.0 + k_sol**2 - 2.0 * k_sol * cos_t)
  cos_alpha = np.clip(sigma * (1.0 - k_sol * cos_t) / s, -1.0, 1.0)
  alpha = float(np.arccos(cos_alpha))
  beta = float(np.pi - theta - alpha)
  return k_sol, k_sol * R, alpha, beta, L_theta


def phi_actual_con_liquido_conservado(Phi_ref: float, deformacion: float) -> float:
  """Fracción líquida actual al conservar el volumen definido por Phi_ref."""
  return Phi_ref / deformacion**3


def puntos_arco_interior(
    R: float, Rf: float, alpha: float, beta: float, n: int = 300
):
  """Genera las coordenadas (x, y) del menisco con ángulo de contacto theta = pi - (alpha + beta).

  - R_f > 0 (beta > 0): curva hacia abajo (V).
  - R_f < 0 (beta < 0): curva hacia arriba (^).
  """
  h = R * np.sin(alpha)
  y0 = R * np.cos(alpha)

  if np.isinf(Rf) or abs(beta) < 1e-8:
    x_arc = np.linspace(h, -h, n)
    y_arc = np.full_like(x_arc, y0)
    return x_arc, y_arc, h, y0

  psi = np.linspace(beta, -beta, n)
  x_arc = Rf * np.sin(psi)
  y_arc = y0 + 2.0 * Rf * np.sin(0.5 * (psi + beta)) * np.sin(
      0.5 * (psi - beta)
  )
  return x_arc, y_arc, h, y0


def crear_grafico_interactivo():
  R_ref = 10.0
  deformacion_init = 1.0
  deformacion_max = 1.5
  theta_deg_init = 60.0
  Phi_init = 0.25
  deformacion_min_init = Phi_init ** (1.0 / 3.0)

  fig, ax = plt.subplots(figsize=(7.6, 8.4))
  plt.subplots_adjust(bottom=0.25)

  t_circ = np.linspace(0.0, 2.0 * np.pi, 400)
  (linea_circulo,) = ax.plot([], [], color="#1f2937", lw=2.0, label="Círculo R")
  (linea_arco,) = ax.plot([], [], color="#2563eb", lw=2.5, label="Menisco R_f")
  (linea_cuerda,) = ax.plot([], [], color="#9ca3af", lw=1.0, ls="--")
  (tangente_pared,) = ax.plot([], [], color="#111827", lw=1.3, ls=":")
  (tangente_arco,) = ax.plot([], [], color="#dc2626", lw=1.3, ls=":")
  (arco_theta,) = ax.plot([], [], color="#dc2626", lw=1.6)
  (puntos_corte,) = ax.plot([], [], "o", color="#dc2626", ms=6, zorder=5)

  parche_superior = ax.fill([], [], color="#93c5fd", alpha=0.18)[0]
  parche_inferior = ax.fill([], [], color="#2563eb", alpha=0.26)[0]

  texto_theta = ax.text(0, 0, "θ", color="#dc2626", fontsize=11, fontweight="bold")
  texto_info = ax.text(
      0.03,
      0.97,
      "",
      transform=ax.transAxes,
      va="top",
      ha="left",
      fontsize=9.5,
      bbox={
          "boxstyle": "round,pad=0.4",
          "facecolor": "white",
          "edgecolor": "#d1d5db"
      },
  )

  ax.set_aspect("equal", adjustable="box")
  ax.grid(True, linestyle=":", alpha=0.5)
  ax.axhline(0, color="#9ca3af", lw=0.6)
  ax.axvline(0, color="#9ca3af", lw=0.6)
  ax.legend(loc="lower right", framealpha=0.9)

  def actualizar(_=None):
    deformacion = slider_deformacion.val
    R = deformacion * R_ref
    theta_deg = slider_theta.val
    Phi_ref = slider_Phi.val
    Phi = phi_actual_con_liquido_conservado(Phi_ref, deformacion)
    theta = np.radians(theta_deg)

    linea_circulo.set_data(R * np.cos(t_circ), R * np.sin(t_circ))

    if Phi >= 1.0 - 1e-12:
      linea_arco.set_data([], [])
      linea_cuerda.set_data([], [])
      tangente_pared.set_data([], [])
      tangente_arco.set_data([], [])
      arco_theta.set_data([], [])
      puntos_corte.set_data([], [])
      parche_superior.set_xy(np.empty((0, 2)))
      parche_inferior.set_xy(np.empty((0, 2)))
      texto_info.set_text(
          f"θ = {theta_deg:.0f}°    Φ_ref = {Phi_ref:.3f}\n"
          f"R = {R:.1f}    λ = {deformacion:.2f}\n"
          f"Φ_actual = {Phi:.3f}\n"
          "El volumen azul llena la cavidad"
      )
      fig.canvas.draw_idle()
      return

    _, Rf, alpha, beta, _ = resolver_sistema(R, Phi, theta)
    x_arc, y_arc, h, y0 = puntos_arco_interior(R, Rf, alpha, beta)

    # Círculo exterior, menisco y cuerda
    linea_arco.set_data(x_arc, y_arc)
    linea_cuerda.set_data([-h, h], [y0, y0])
    puntos_corte.set_data([-h, h], [y0, y0])

    # Relleno superior (fracción Phi) e inferior (fracción 1 - Phi)
    t_sup = np.linspace(0.5 * np.pi + alpha, 0.5 * np.pi - alpha, 200)
    parche_superior.set_xy(
        np.column_stack([
            np.concatenate([R * np.cos(t_sup), x_arc]),
            np.concatenate([R * np.sin(t_sup), y_arc]),
        ])
    )

    t_inf = np.linspace(0.5 * np.pi - alpha, -1.5 * np.pi + alpha, 250)
    parche_inferior.set_xy(
        np.column_stack([
            np.concatenate([R * np.cos(t_inf), x_arc[::-1]]),
            np.concatenate([R * np.sin(t_inf), y_arc[::-1]]),
        ])
    )

    # Tangentes y arco del ángulo de contacto theta en (+h, y0)
    long_t = 0.35 * R
    tx_w, ty_w = np.cos(alpha), -np.sin(alpha)  # Tangente pared inferior
    tx_m, ty_m = -np.cos(beta), -np.sin(beta)  # Tangente interior menisco
    tangente_pared.set_data([h, h + long_t * tx_w], [y0, y0 + long_t * ty_w])
    tangente_arco.set_data([h, h + long_t * tx_m], [y0, y0 + long_t * ty_m])

    ang_w = np.arctan2(ty_w, tx_w)
    ang_m = np.arctan2(ty_m, tx_m)
    ang_m_unwrap = ang_w - theta  # Sentido horario desde pared hacia menisco
    ang_sector = np.linspace(ang_m_unwrap, ang_w, 50)
    r_sector = 0.18 * R
    arco_theta.set_data(
        h + r_sector * np.cos(ang_sector), y0 + r_sector * np.sin(ang_sector)
    )
    ang_mid = 0.5 * (ang_w + ang_m_unwrap)
    texto_theta.set_position(
        (h + 1.35 * r_sector * np.cos(ang_mid), y0 + 1.35 * r_sector * np.sin(ang_mid))
    )

    if np.isinf(Rf):
      color_arco = "#059669"
      estado = "Recta horizontal (|R_f| → ∞)"
      rf_str = "∞"
      curvatura_str = "0"
    elif Rf > 0:
      color_arco = "#2563eb"
      estado = "Curvatura hacia abajo (R_f > 0)"
      rf_str = f"{Rf:.3f}"
      curvatura_str = f"{1.0 / Rf:.5f}"
    else:
      color_arco = "#d97706"
      estado = "Curvatura hacia arriba (R_f < 0)"
      rf_str = f"{Rf:.3f}"
      curvatura_str = f"{1.0 / Rf:.5f}"

    linea_arco.set_color(color_arco)
    parche_inferior.set_facecolor(color_arco)

    texto_info.set_text(
      f"θ = {theta_deg:.0f}°    Φ_ref = {Phi_ref:.3f}\n"
        f"R = {R:.1f}    λ = {deformacion:.2f}\n"
      f"Φ_actual = {Phi:.3f}\n"
        f"R_f = {rf_str}    κ = {curvatura_str}\n"
        f"{estado}"
    )

    margen = 1.22 * deformacion_max * R_ref
    ax.set_xlim(-margen, margen)
    ax.set_ylim(-margen, margen)
    fig.canvas.draw_idle()

  ax_Phi = plt.axes([0.18, 0.13, 0.68, 0.03])
  ax_theta = plt.axes([0.18, 0.08, 0.68, 0.03])
  ax_deformacion = plt.axes([0.18, 0.03, 0.68, 0.03])

  slider_Phi = Slider(ax_Phi, "Φ_ref", 0.01, 0.99, valinit=Phi_init, valstep=0.005)
  slider_theta = Slider(ax_theta, "θ (°)", 15.0, 165.0, valinit=theta_deg_init, valstep=1.0)
  slider_deformacion = Slider(
      ax_deformacion,
      "Deformación radial λ",
      deformacion_min_init,
      deformacion_max,
      valinit=deformacion_init,
      valstep=0.01,
  )

  def ajustar_limite_deformacion(_=None):
    deformacion_min = slider_Phi.val ** (1.0 / 3.0)
    slider_deformacion.valmin = deformacion_min
    slider_deformacion.ax.set_xlim(deformacion_min, slider_deformacion.valmax)
    slider_deformacion.track.set_x(deformacion_min)
    slider_deformacion.track.set_width(slider_deformacion.valmax - deformacion_min)

    if slider_deformacion.val < deformacion_min:
      slider_deformacion.set_val(deformacion_min)
    else:
      actualizar()

  slider_Phi.on_changed(ajustar_limite_deformacion)
  slider_theta.on_changed(actualizar)
  slider_deformacion.on_changed(actualizar)

  actualizar()
  plt.show()


if __name__ == "__main__":
  crear_grafico_interactivo()