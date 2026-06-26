"""Pore pressure models for slope stability analysis.

GAMMA_W: unit weight of water [kN/m³].
"""

from collections.abc import Callable

GAMMA_W: float = 9.81  # kN/m³


class Static:
    def __init__(self, phreatic: Callable[[float], float]) -> None:
        """
        Args:
            phreatic: callable(x) returning the phreatic surface elevation at x.
        """
        self.phreatic = phreatic

    def __call__(self, x: float, z: float) -> float:
        """Return pore pressure [kN/m²] at (x, z).

        u = γ_w · max(0, h_phreatic(x) − z)
        """
        return GAMMA_W * max(0.0, self.phreatic(x) - z)


class Zero:
    def __call__(self, x: float, z: float) -> float:
        return 0.0
