# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/rigid_body_6dof/catamaran/catamaran.py:158 (CatamaranPlant)
# with config/vehicles/ASV_Otter/plant.yaml (55 kg hull, 25 kg payload)
import numpy as np

from more_dynamics.models.rigid_body.rigid_body_parts import hull_with_point_payload


def test_catamaran_rigid_body_mass_matrix_matches_mgm():
    body = hull_with_point_payload()(
        nu=np.zeros(6),
        length=2.0,
        beam=1.08,
        hull_mass=55.0,
        payload_mass=25.0,
        hull_center_of_gravity=[0.2, 0.0, -0.2],
        payload_position=[0.05, 0.0, -0.35],
        radii_of_gyration=[0.4, 0.25, 0.25],
    )

    mass_matrix = np.asarray(body["M_RB"])
    np.testing.assert_allclose(
        mass_matrix,
        [
            [80.0, 0.0, 0.0, 0.0, -19.75, 0.0],
            [0.0, 80.0, 0.0, 19.75, 0.0, 12.25],
            [0.0, 0.0, 80.0, 0.0, -12.25, 0.0],
            [0.0, 19.75, 0.0, 15.52682, 0.0, 2.6375],
            [-19.75, 0.0, -12.25, 0.0, 21.275, 0.0],
            [0.0, 12.25, 0.0, 2.6375, 0.0, 16.0125],
        ],
        rtol=1e-9,
        atol=1e-12,
    )
    np.testing.assert_allclose(mass_matrix, mass_matrix.T, atol=1e-12)
