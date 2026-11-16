# Numbers: MGM 34e8f158, more_generic_models/dynamics/actuators/thruster/power_law/power_law.py:63 (PowerLawPropeller.thrust_of)
import numpy as np

from more_dynamics.models.propulsor.law.power_law import power_law_casadi

PARAMETERS = {
    "advance_speed": 1.0,
    "water_density": 1025.0,
    "power_law_coefficient": 12.0,
    "power_law_exponent": 1.8,
    "astern_thrust_ratio": 0.7,
    "reaction_torque_per_thrust": 0.02,
}


def test_power_law_thrust_matches_mgm_ahead_and_astern():
    law = power_law_casadi()

    ahead = law(drive_output=4.0, **PARAMETERS)
    astern = law(drive_output=-4.0, **PARAMETERS)

    np.testing.assert_allclose(float(ahead["thrust"]), 145.50879038499824, rtol=1e-9)
    np.testing.assert_allclose(float(astern["thrust"]), -101.85615326949876, rtol=1e-9)


def test_power_law_gives_no_thrust_or_torque_when_stopped():
    result = power_law_casadi()(drive_output=0.0, **PARAMETERS)

    np.testing.assert_allclose(float(result["thrust"]), 0.0, atol=1e-12)
    np.testing.assert_allclose(float(result["torque"]), 0.0, atol=1e-12)
