"""Configuracion de las simulaciones del cascaron esferico."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class SimulationConfig:
    """Parametros compartidos por las formulaciones completa y sectorial."""

    ri: float = 100e-6
    ro: float = 100e-6 + 20e-6
    mu: float = 1.13e3 # 10.33e3
    beta: float = 7.5
    rho: float = 1.1e3
    p_ext: float = 0.0
    p_g_max: float = (23+7) * 98.066 # La presion maxima esta definida segun el grafico de main.ipynb, asumiendo que se deforma radialmente. hasta ahora funciona
    B: tuple = (0.0, 0.0, -9.81)
    n_load_steps: int = 20
    mesh_size: float = 1e-7 / 200
    output_dir: Path = Path("resultados")
    quadrature_degree: int = 5

    def __post_init__(self) -> None:
        object.__setattr__(self, "output_dir", Path(self.output_dir))

        if not (0.0 < self.ri < self.ro):
            raise ValueError("Se requiere 0 < ri < ro.")
        if self.p_g_max < self.p_ext:
            raise ValueError("p_g_max debe ser mayor o igual que p_ext.")
        if self.n_load_steps < 2:
            raise ValueError("n_load_steps debe ser al menos 2.")
        if self.mesh_size <= 0.0:
            raise ValueError("mesh_size debe ser positivo.")
        if self.quadrature_degree < 1:
            raise ValueError("quadrature_degree debe ser positivo.")

    def petsc_options(self) -> dict[str, object]:
        """Opciones SNES/KSP comunes a las dos formulaciones."""
        return {
            "snes_type": "newtonls",
            "snes_linesearch_type": "bt",
            "snes_rtol": 1.0e-9,
            "snes_atol": 1.0e-11,
            "snes_max_it": 40,
            "snes_error_if_not_converged": True,
            "ksp_type": "preonly",
            "pc_type": "lu",
            "pc_factor_mat_solver_type": "mumps",
            "ksp_error_if_not_converged": True,
        }


@dataclass(frozen=True)
class SectorConfig(SimulationConfig):
    """Configuracion adicional para el modelo de gajo."""

    sector_fraction: float = 1/16
    fluid_fraction: float = 0.0
    gamma_fg: float = 0.072
    gamma_fs: float = 0.025
    gamma_sg: float = 0.068

    def __post_init__(self) -> None:
        super().__post_init__()
        if not (0.0 < self.sector_fraction < 1.0):
            raise ValueError("sector_fraction debe estar entre 0 y 1.")
