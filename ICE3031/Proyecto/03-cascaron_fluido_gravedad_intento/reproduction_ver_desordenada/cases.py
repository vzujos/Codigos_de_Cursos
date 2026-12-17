"""Shared liquid-fraction configuration for reproduction sweeps."""

LIQUID_FRACTIONS = (1, 5, 10, 25, 40, 50, 60, 70, 75, 80)


def fraction_name(fraction: int) -> str:
    return f"fill{fraction}"


def fraction_group(fraction: int) -> str:
    if fraction == 25:
        return "fill-sweep"
    if fraction in (40, 50, 60, 70, 75, 80):
        return "fill-fraction-high"
    return "fill-additional"
