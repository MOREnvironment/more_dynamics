# Numbers: MGM 34e8f158, more_generic_models/dynamics/actuators/thruster/propeller/propeller.py:86,104
# (BSeriesPropeller, linearized_open_water, B-series coefficients of PD=1.0, AEAO=0.65, z=3)
import numpy as np

from more_dynamics.models.propeller.propeller_linearized_open_water import (
    propeller_linearized_open_water,
)

PARAMETERS = {
    "propeller_diameter": 0.14,
    "max_shaft_speed": 1525.0,
    "thrust_deduction": 0.1,
    "wake_fraction": 0.056,
    "pitch_diameter_ratio": 1.0,
    "blade_area_ratio": 0.65,
    "blade_count": 3,
    "max_advance_number": 0.5305854800936767,
    "roll_moment_scale": 0.1,
    "water_density": 1025.0,
    "position": [0.0, 0.0, 0.0],
    "orientation": [0.0, 0.0, 0.0],
    "thrust_torque_coefficients": [
        0.44151958565000005,
        0.06718799560250004,
        0.23949901854324357,
        0.03928467029494977,
    ],
}


def test_linearized_propeller_matches_mgm_thrust_and_reaction_torque():
    model = propeller_linearized_open_water()

    result = model(command=1000.0, nu_r=[1.5, 0.0, 0.0, 0.0, 0.0, 0.0], **PARAMETERS)

    tau = np.asarray(result["tau"]).reshape(-1)
    np.testing.assert_allclose(tau[0], 20.717751303972996, rtol=1e-9)
    np.testing.assert_allclose(tau[3], -0.05401457035032058, rtol=1e-9)
    np.testing.assert_allclose(tau[[1, 2, 4, 5]], np.zeros(4), atol=1e-12)


def test_stopped_propeller_gives_no_wrench():
    model = propeller_linearized_open_water()

    result = model(command=0.0, nu_r=np.zeros(6), **PARAMETERS)

    np.testing.assert_allclose(np.asarray(result["tau"]).reshape(-1), np.zeros(6), atol=1e-12)
