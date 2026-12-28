""" Filename: Solver.py """

from builtins import float as f

from picounits import Q, DynamicLoader, strip_quantity as validate
from picounits import TIME, LENGTH, NULLSET, PRESSURE

_, _ = Q, f

class Solver:
    """ Drives the parametric path while controlling the tension """
    def __init__(self, parameters: DynamicLoader):
        """ Initializes the solver class """
        self._extract_validate(parameters)

    def _extract_validate(self, parameters: DynamicLoader) -> None:
        """ Extracts qualities from attribute tree and validates units """
        # Numerical
        self.step_size = validate(parameters.numerics.time_step, TIME)
        self.line_frequency = validate(parameters.numerics.line_frequency, (1/TIME))

        # Slot
        self.axial_pitch = validate(parameters.slot.axial_pitch, LENGTH)
        self.axial_length = validate(parameters.slot.axial_length, LENGTH)

        self.former_radius = validate(parameters.slot.former_radius, LENGTH)
        self.radial_thickness = validate(parameters.slot.radial_thickness, LENGTH)

        # Slot Material
        self.wire_diameter = validate(parameters.slot.material.wire_diameter, LENGTH)
        self.fill_factor = validate(parameters.slot.material.fill_factor, NULLSET)
        self.tensile_modulus = validate(parameters.slot.material.tensile_modulus, PRESSURE)
