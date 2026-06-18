"""Pore pressure models for slope stability analysis.

GAMMA_W: unit weight of water [kN/m³].
"""

GAMMA_W = 9.81  # kN/m^3


class Static:
    def __init__(self, phreatic):
        """
        Args:
            phreatic: callable(x) returning the phreatic surface elevation at x.
        """
        self.phreatic = phreatic

    def __call__(self, x, z):
        """Return pore pressure [kN/m²] at (x, z).

        u = γ_w · max(0, h_phreatic(x) − z)
        """
        return GAMMA_W * max(0.0, self.phreatic(x) - z)
