"""Punto de entrada: cascaron esferico completo."""

from config import SimulationConfig
from formulations.full_shell import build_full_shell_problem
from simulation import run_pressure_sweep


def main() -> None:
    config = SimulationConfig()
    case = build_full_shell_problem(config)
    run_pressure_sweep(case, config)


if __name__ == "__main__":
    main()
