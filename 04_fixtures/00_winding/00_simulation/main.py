""" 
Filename: main.py 

Description:
    Parametric slot winding 
    simulation for tension control.    
"""

from pathlib import Path
from picounits import Parser, resolve_derived

from model.solver import Solver

# Loads unit system, material library & parameters
ROOT_DIR = Path(__file__).resolve().parents[0]

# Materials & Parameter files
resolve_derived()
parameters = Parser.open(ROOT_DIR / "parameters.uiv")

# Parametric tension solver
solver = Solver(parameters)
