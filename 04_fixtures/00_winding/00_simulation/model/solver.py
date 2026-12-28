""" Filename: Solver.py """

from math import pi
from builtins import float as f

from picounits import Q, DynamicLoader, strip_quantity as validate
from picounits import TIME, LENGTH, NULLSET, PRESSURE

_, _ = Q, f

class Solver:
    """ Drives the parametric path while controlling the tension """
    def __init__(self, parameters: DynamicLoader):
        """ Initializes the solver class """
        self._extract_validate(parameters)

        # Computes derived values from parameters
        self._compute_derived_values()

    def _compute_derived_values(self) -> None:
        """ Compute derived values based on parameters """
        self.spool_circumference = 2 * pi * self.spool_radius
        self.spindle_circumference = 2 * pi * self.spindle_radius

        # Computes the spindle & spool velocities
        self.spindle_velocity = self.spool_circumference * self.spindle_speed

        # self.spool_speed = self.spindle_circumference / self.spool_circumference
        # self.spool_speed *= self.spindle_speed

    def _extract_validate(self, parameters: DynamicLoader) -> None:
        """ Extracts qualities from attribute tree and validates units """
        # Numerical
        self.step_size = validate(parameters.numerics.time_step, TIME)

        # System
        self.axis_length = validate(parameters.system.axis_length, LENGTH)
        self.spindle_radius = validate(parameters.system.spindle_radius, LENGTH)
        self.spindle_speed = validate(parameters.system.spindle_speed, LENGTH)
        self.spool_radius = validate(parameters.system.spool_radius, LENGTH)

        # Slot
        self.axial_pitch = validate(parameters.slot.axial_pitch, LENGTH)
        self.axial_length = validate(parameters.slot.axial_length, LENGTH)
        self.former_radius = validate(parameters.slot.former_radius, LENGTH)
        self.radial_thickness = validate(parameters.slot.radial_thickness, LENGTH)

        # Slot Material
        self.wire_diameter = validate(parameters.slot.material.wire_diameter, LENGTH)
        self.fill_factor = validate(parameters.slot.material.fill_factor, NULLSET)
        self.tensile_modulus = validate(parameters.slot.material.tensile_modulus, PRESSURE)
