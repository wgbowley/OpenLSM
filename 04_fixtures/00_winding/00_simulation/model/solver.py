""" Filename: Solver.py """

from math import floor, pi, cos, sin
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

    def compute_coil(self) -> Q:
        """ Computes the coil structure and returns the tension plot """


    def _compute_derived_values(self) -> f:
        """ Computes derived values based on parameters """
        self.turns = self._compute_turns()
        self.layers = floor(self.radial_thickness / self.wire_diameter)
        self.turns_per_layer = floor(self.turns / self.layers)

    def _compute_turns(self) -> f:
        """ Computes the number of turns while accounting for the insulation & stacking. """
        slot_section = self.axial_pitch * self.radial_thickness
        wire_section = pi * (self.wire_diameter / 2) ** 2

        effective_area = slot_section * self.fill_factor
        return floor(effective_area / wire_section)

    def _extract_validate(self, parameters: DynamicLoader) -> None:
        """ Extracts qualities from attribute tree and validates units """
        # Numerical
        self.step_size = validate(parameters.numerics.time_step, TIME)
        self.sector_step = validate(parameters.numerics.sector_step, NULLSET)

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
