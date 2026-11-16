# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/matrices/restoring_forces.py:169 (G_restoring_surface_vessel)
# through MonohullPlant (plant/rigid_body_6dof/monohull/monohull.py:51) with config/vehicles/ASV_Grethe/plant.yaml
import numpy as np

from more_dynamics.models.restoring.restoring_parts import surface_restoring

PARAMETERS = {
    "mass": 806.0,
    "water_density": 1025.0,
    "gravity": 9.81,
    "length": 5.2,
    "hull_beam": 2.15,
    "hull_waterplane_coefficient": 0.41,
    "hull_block_coefficient": 0.234,
    "longitudinal_inertia_factor": 1.0,
    "longitudinal_center_of_flotation": -0.3,
    "reference_point": [0.0, 0.0, 0.0],
    "center_of_gravity": [0.0, 0.0, 0.025],
}


def test_surface_restoring_stiffness_matches_mgm_monohull():
    result = surface_restoring(1)(eta=np.zeros(6), **PARAMETERS)

    stiffness = np.asarray(result["G"])
    np.testing.assert_allclose(
        stiffness[2:5, 2:5],
        [
            [46091.25495, 0.0, 13827.376485],
            [0.0, 6327.623036978657, 0.0],
            [13827.376485, 0.0, 256812.18731224415],
        ],
        rtol=1e-9,
        atol=1e-9,
    )
    np.testing.assert_allclose(float(result["draft"]), 0.30057545655957457, rtol=1e-9)


def test_floating_hull_has_no_restoring_load_at_rest():
    result = surface_restoring(1)(eta=np.zeros(6), **PARAMETERS)

    np.testing.assert_allclose(np.asarray(result["g"]).reshape(-1), np.zeros(6), atol=1e-9)
