# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/matrices/hydrodynamics.py:242 (cross_flow_drag, cylinder),
# :192 (quadratic_axial_drag), :180 (point_force_body_lift)
import numpy as np

from more_dynamics.models.cross_flow.cross_flow_strip import (
    cross_flow_strip_circular_cylinder_reynolds,
)
from more_dynamics.models.damping.quadratic_loads import quadratic_axial_drag
from more_dynamics.models.lift_drag.body_lift import point_force_body_lift

VELOCITY = [1.5, 0.3, 0.2, 0.0, 0.05, 0.1]


def test_cylinder_cross_flow_matches_mgm():
    model = cross_flow_strip_circular_cylinder_reynolds()

    result = model(
        nu_r=VELOCITY,
        length=1.8,
        draft=0.19,
        beam=0.19,
        water_density=1025.0,
        kinematic_viscosity=1e-6,
    )

    np.testing.assert_allclose(
        np.asarray(result["tau"]).reshape(-1),
        [0.0, -13.24755920285712, -5.812959577100367, 0.0, -0.769829277171638, -2.3094878315149114],
        rtol=1e-9,
        atol=1e-12,
    )


def test_axial_drag_matches_mgm_and_opposes_surge():
    model = quadratic_axial_drag()

    result = model(
        nu_r=VELOCITY,
        span=0.19,
        water_density=1025.0,
        hull_frontal_drag_coefficient=0.3,
    )

    np.testing.assert_allclose(
        np.asarray(result["tau"]).reshape(-1),
        [-9.808322245126, 0.0, 0.0, 0.0, 0.0, 0.0],
        rtol=1e-9,
        atol=1e-12,
    )


def test_body_lift_matches_mgm():
    model = point_force_body_lift()

    result = model(
        nu_r=VELOCITY,
        span=0.19,
        water_density=1025.0,
        body_lift_slope=1.628406365108655,
        pressure_centre=-0.27,
    )

    np.testing.assert_allclose(
        np.asarray(result["tau"]).reshape(-1),
        [0.0, -13.557398968109926, -9.03826597873995, 0.0, -2.4403318142597876, 3.6604977213896817],
        rtol=1e-9,
        atol=1e-12,
    )
