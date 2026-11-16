# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/matrices/hydrodynamics.py:129 (force_lift_drag), called as in
# plant/rigid_body_6dof/submerged_bem/submerged_bem.py:140-148 with alpha = atan2(w, u)
import numpy as np

from more_dynamics.models.damping.hydrodynamic_load_parts import hull_wing_loads


def test_hull_wing_loads_match_mgm_lift_and_drag():
    model = hull_wing_loads()

    result = model(
        nu_r=[1.5, 0.0, 0.4, 0.0, 0.0, 0.0],
        span=0.4,
        planform_area=0.448,
        parasitic_drag_coefficient=0.11780972450961726,
        oswald_efficiency=0.3,
        water_density=1025.0,
    )

    np.testing.assert_allclose(
        np.asarray(result["tau"]).reshape(-1),
        [-75.72606471594835, 0.0, -103.25993219438283, 0.0, 0.0, 0.0],
        rtol=1e-9,
        atol=1e-12,
    )


def test_hull_wing_loads_vanish_at_rest():
    model = hull_wing_loads()

    result = model(
        nu_r=np.zeros(6),
        span=0.4,
        planform_area=0.448,
        parasitic_drag_coefficient=0.11780972450961726,
        oswald_efficiency=0.3,
        water_density=1025.0,
    )

    np.testing.assert_allclose(np.asarray(result["tau"]).reshape(-1), np.zeros(6), atol=1e-12)
