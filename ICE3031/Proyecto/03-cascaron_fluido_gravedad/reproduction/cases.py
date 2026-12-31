"""Shared liquid-fraction configuration for reproduction sweeps."""

LIQUID_FRACTIONS = (0.01, 0.05, 0.10, 0.25, 0.40, 0.50, 0.60)


def fraction_group(fraction: float) -> str:
    #if 0.40 <= fraction <= 0.80:
    #if 0.01 <= fraction <= 0.80:
    if True:
        return "fill-fraction-high"
    if fraction == 0.25:
        return "fill-sweep"
    return "fill-additional"


def fraction_options(fraction: float) -> list[str]:
    options = ["--fill", f"{fraction:0.2f}", "--start", "1", "--balanced"]
    if 0.01 <= fraction <= 0.80:
        options += ["--descending", "--startup", "fraction"]
    elif fraction == 0.25:
        options = ["--fill", ".25", "--start", "1"]
    #elif fraction <= 0.10:
    #    options += ["--startup", "fraction"]
    
    return options
