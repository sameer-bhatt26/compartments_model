"""Initial drug loading, before diffusion or erosion begins."""

from math import isfinite


DEFAULT_BOUND_FRACTION = 0.1388
MASS_IN_GRAMS = {
    'pg': 1e-12,
    'ng': 1e-9,
    'ug': 1e-6,
    'mg': 1e-3,
    'g': 1.0,
    'kg': 1e3,
}


def convert_mass(value, input_unit, output_unit):
    """Convert a mass between the units supported by the interface."""
    return value * MASS_IN_GRAMS[input_unit] / MASS_IN_GRAMS[output_unit]


def split_initial_mass(total_mass, bound_fraction=DEFAULT_BOUND_FRACTION):
    """Return (free_mass, bound_mass), both in the total_mass input unit.

    The default bound fraction is the PLA/betamethasone project assumption,
    not a universal property of drug-loaded polymers.
    """
    if not isfinite(total_mass) or total_mass <= 0:
        raise ValueError('Total initial drug mass must be finite and greater than zero.')
    if not isfinite(bound_fraction) or not 0 <= bound_fraction <= 1:
        raise ValueError('Initially bound drug must be between 0 and 100 percent.')
    bound_mass = total_mass * bound_fraction
    return total_mass - bound_mass, bound_mass
