"""Fluid properties.

Brine: constant properties from the course brief.
Water: either constant (bulk mean 30 C, as used in the report / HTRI v1) or
temperature dependent from IAPWS-95 via CoolProp.
"""
from dataclasses import dataclass

try:
    from CoolProp.CoolProp import PropsSI
except ImportError:  # pragma: no cover
    PropsSI = None


@dataclass(frozen=True)
class Props:
    rho: float  # kg/m3
    cp: float   # J/(kg K)
    mu: float   # Pa s
    k: float    # W/(m K)

    @property
    def Pr(self) -> float:
        return self.cp * self.mu / self.k


def brine(spec) -> Props:
    h = spec["hot"]
    return Props(h["rho_kg_m3"], h["cp_J_kgK"], h["mu_Pa_s"], h["k_W_mK"])


def water_constant(spec) -> Props:
    c = spec["cold"]["props_constant"]
    return Props(c["rho_kg_m3"], c["cp_J_kgK"], c["mu_Pa_s"], c["k_W_mK"])


def water_T(T_C: float, P_Pa: float = 345e3) -> Props:
    """Liquid water at T (IAPWS-95, CoolProp)."""
    if PropsSI is None:
        raise RuntimeError("CoolProp is required for temperature-dependent water properties")
    T = T_C + 273.15
    return Props(
        PropsSI("D", "T", T, "P", P_Pa, "Water"),
        PropsSI("C", "T", T, "P", P_Pa, "Water"),
        PropsSI("V", "T", T, "P", P_Pa, "Water"),
        PropsSI("L", "T", T, "P", P_Pa, "Water"),
    )


def mu_water(T_C: float) -> float:
    return water_T(T_C).mu
