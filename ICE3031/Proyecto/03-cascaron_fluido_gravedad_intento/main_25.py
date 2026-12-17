"""Punto de entrada: gajo con liquido parcial y gas a presion impuesta."""

from config import SectorConfig
from formulations import sector
from simulation import run_pressure_sweep


def main() -> None:
    config = SectorConfig(fluid_fraction=0.25)
    case = sector.build_sector_problem(config)
    run_pressure_sweep(case, config)


if __name__ == "__main__":
    main()