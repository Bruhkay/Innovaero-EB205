"""Air properties from the International Standard Atmosphere (ISA), as in report Table 1.

Outside air at cruise altitude and cabin air at cabin pressure altitude are both computed here,
so density, sound speed and impedance are always consistent with each other.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# ISA definition constants   [LIT] ICAO Doc 7488/3 (1993)
SEA_LEVEL_PRESSURE_PA = 101325.0
SEA_LEVEL_TEMPERATURE_K = 288.15
LAPSE_RATE_K_PER_M = 0.0065
TROPOPAUSE_ALTITUDE_M = 11000.0
GAS_CONSTANT_AIR = 287.053          # J/(kg K)
GRAVITY = 9.80665                   # m/s^2
HEAT_CAPACITY_RATIO = 1.4


@dataclass(frozen=True)
class Air:
    """State of a body of air. All SI units."""
    temperature_k: float
    pressure_pa: float
    density_kg_m3: float
    sound_speed_m_s: float

    @property
    def impedance_rayl(self) -> float:
        """Characteristic impedance Z = rho c  [Pa s/m]."""
        return self.density_kg_m3 * self.sound_speed_m_s


def isa_temperature_pressure(altitude_m: float) -> tuple[float, float]:
    """ISA temperature [K] and pressure [Pa] up to 20 km.   [LIT] ICAO Doc 7488

    Troposphere:  T = T0 - L h,  p = p0 (T/T0)^(g / (R L))
    Above 11 km:  T = 216.65 K,  p = p11 exp(-g (h - 11000) / (R T11))
    """
    exponent = GRAVITY / (GAS_CONSTANT_AIR * LAPSE_RATE_K_PER_M)
    if altitude_m <= TROPOPAUSE_ALTITUDE_M:
        temperature = SEA_LEVEL_TEMPERATURE_K - LAPSE_RATE_K_PER_M * altitude_m
        return temperature, float(SEA_LEVEL_PRESSURE_PA * (temperature / SEA_LEVEL_TEMPERATURE_K) ** exponent)
    temperature = SEA_LEVEL_TEMPERATURE_K - LAPSE_RATE_K_PER_M * TROPOPAUSE_ALTITUDE_M
    pressure_11km = SEA_LEVEL_PRESSURE_PA * (temperature / SEA_LEVEL_TEMPERATURE_K) ** exponent
    return temperature, float(pressure_11km * np.exp(-GRAVITY * (altitude_m - TROPOPAUSE_ALTITUDE_M)
                                                     / (GAS_CONSTANT_AIR * temperature)))


def air_state(temperature_k: float, pressure_pa: float) -> Air:
    """Ideal-gas air:  rho = p / (R T),  c = sqrt(gamma R T).   [LIT]"""
    return Air(temperature_k=float(temperature_k), pressure_pa=float(pressure_pa),
               density_kg_m3=float(pressure_pa / (GAS_CONSTANT_AIR * temperature_k)),
               sound_speed_m_s=float(np.sqrt(HEAT_CAPACITY_RATIO * GAS_CONSTANT_AIR * temperature_k)))


@dataclass(frozen=True)
class FlightCondition:
    """Outside air at cruise, cabin air, and the true airspeed."""
    outside: Air
    cabin: Air
    flight_speed_m_s: float


def flight_condition(flight_cfg: dict) -> FlightCondition:
    """Outside air from the cruise altitude (ISA), cabin air at the cabin altitude's ISA pressure and
    the given cabin temperature (report Table 1). True airspeed U = M c_outside."""
    outside = air_state(*isa_temperature_pressure(flight_cfg["cruise_altitude"]))
    _, cabin_pressure = isa_temperature_pressure(flight_cfg["cabin_altitude"])
    cabin = air_state(flight_cfg["cabin_temperature"], cabin_pressure)
    return FlightCondition(outside=outside, cabin=cabin,
                           flight_speed_m_s=flight_cfg["cruise_mach"] * outside.sound_speed_m_s)
