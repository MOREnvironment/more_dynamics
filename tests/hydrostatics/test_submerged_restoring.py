# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/matrices/restoring_forces.py:23 (g_restoring_submerged)
import numpy as np

from more_dynamics.models.restoring.restoring_parts import submerged_restoring


def test_submerged_restoring_matches_mgm_at_a_tilted_pose():
    model = submerged_restoring("given")

    result = model(
        eta=[1.0, 2.0, 3.0, 0.1, -0.2, 0.5],
        mass=50.0,
        gravity=9.81,
        center_of_gravity=[0.01, 0.0, 0.02],
        buoyancy=520.0,
        center_of_buoyancy=[0.0, 0.0, 0.0],
    )

    np.testing.assert_allclose(
        np.asarray(result["g"]).reshape(-1),
        [5.8607452585, 2.8863801527, 28.7675246525, 0.959843705, 2.8342643198, -0.4799218525],
        rtol=1e-9,
    )


def test_neutrally_buoyant_aligned_body_has_no_restoring_load():
    model = submerged_restoring("given")

    result = model(
        eta=np.zeros(6),
        mass=50.0,
        gravity=9.81,
        center_of_gravity=[0.0, 0.0, 0.0],
        buoyancy=490.5,
        center_of_buoyancy=[0.0, 0.0, 0.0],
    )

    np.testing.assert_allclose(np.asarray(result["g"]).reshape(-1), np.zeros(6), atol=1e-9)
