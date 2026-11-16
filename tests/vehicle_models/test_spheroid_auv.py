# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/rigid_body_6dof/spheroid/spheroid.py:89 (SpheroidPlant)
# with config/vehicles/AUV_Remus100/plant.yaml (semi-axes 0.80768 m and 0.095912 m, 31.9005 kg, r44 = 0.3)
import numpy as np

from more_dynamics.models.added_mass.added_mass_parts import lamb_spheroid
from more_dynamics.models.rigid_body.rigid_body_parts import homogeneous_spheroid

SEMI_MAJOR = 0.8076800000000001
SEMI_MINOR = 0.09591200000000001
MASS = 31.900515266356955


def test_spheroid_added_mass_matches_mgm_lamb_coefficients():
    result = lamb_spheroid()(
        semi_major_axis=SEMI_MAJOR,
        semi_minor_axis=SEMI_MINOR,
        water_density=1025.0,
        roll_added_inertia_ratio=0.3,
    )

    np.testing.assert_allclose(
        np.diag(np.asarray(result["M_A"])),
        [0.8624604196867179, 30.264079581280086, 30.264079581280086,
         0.035214768555167475, 3.590353470294292, 3.590353470294292],
        rtol=1e-9,
    )


def test_homogeneous_spheroid_mass_matrix_matches_mgm():
    density = MASS / (4.0 / 3.0 * np.pi * SEMI_MAJOR * SEMI_MINOR**2)

    result = homogeneous_spheroid()(
        nu=np.zeros(6),
        semi_major_axis=SEMI_MAJOR,
        semi_minor_axis=SEMI_MINOR,
        body_density=density,
        body_center_of_gravity=[0.0, 0.0, 0.02],
    )

    mass_matrix = np.asarray(result["M_RB"])
    np.testing.assert_allclose(np.diag(mass_matrix), [MASS, MASS, MASS, 0.13014276795710103,
                                                       4.233492461234441, 4.220732255127898], rtol=1e-9)
    np.testing.assert_allclose(mass_matrix[0, 4], 0.6380103053271391, rtol=1e-9)
