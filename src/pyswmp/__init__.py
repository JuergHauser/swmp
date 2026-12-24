"""Python wrapper for SWMP: Surface Wave Multipathing ray tracing.

This package provides a modern Python interface to the SWMP Fortran library
with support for parallel execution and in-memory data handling.

Main classes:
    WaveFrontTracker: High-level solver with pool-based parallelism
    WaveFrontTrackerResult: Result data structure with aggregation support
    LibSWMP: Low-level ctypes wrapper (advanced users)

Legacy classes (from _pyswmp):
    VelocityModelGenerator: Generate synthetic velocity models
    ObservationGenerator: Generate synthetic observations
    Visualisation: Plotting utilities
"""

from .__version__ import __version__
from ._libswmp import LibSWMP, SWMPError

# Legacy classes (for backward compatibility)
from ._pyswmp import (
    ObservationGenerator,
    TravelTimeData,
    VelocityModel,
    VelocityModelGenerator,
)
from .data import (
    Receivers,
    Sources,
    VelocityModel2D,
    add_gaussian_anomaly,
    create_constant_velocity_model,
    create_gradient_velocity_model,
    write_config_file,
    write_receivers_file,
    write_sources_file,
    write_velocity_model_file,
)
from .options import TrackerOptions

# Visualisation (new file-free implementation)
from .plotting import Visualisation
from .results import WaveFrontTrackerResult

# New parallel-capable implementation
from .solvers import WaveFrontTracker

__all__ = [
    # Version
    "__version__",
    # Solver
    "WaveFrontTracker",
    "WaveFrontTrackerResult",
    "LibSWMP",
    "SWMPError",
    "TrackerOptions",
    # Data structures
    "VelocityModel2D",
    "Sources",
    "Receivers",
    "create_constant_velocity_model",
    "create_gradient_velocity_model",
    "add_gaussian_anomaly",
    # Legacy classes (still useful)
    "VelocityModelGenerator",
    "ObservationGenerator",
    "Visualisation",
]
