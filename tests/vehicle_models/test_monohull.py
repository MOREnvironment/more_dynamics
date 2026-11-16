# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/rigid_body_6dof/monohull/monohull.py:51,82 (MonohullPlant)
# with config/vehicles/ASV_Grethe/plant.yaml (rho 1025, g 9.81, 5.2 m x 2.15 m, 806 kg)
import numpy as np

from more_dynamics.models.added_mass.added_mass_parts import scaled_derivatives
from more_dynamics.models.rigid_body.rigid_body_parts import hull_with_point_payload


def test_monohull_mass_and_added_mass_match_mgm():
    body = hull_with_point_payload()(
        nu=np.zeros(6),
        length=5.2,
        beam=2.15,
        hull_mass=806.0,
        payload_mass=0.0,
        hull_center_of_gravity=[0.0, 0.0, 0.025],
        payload_position=[0.0, 0.0, 0.0],
        radii_of_gyration=[0.35, 0.25, 0.25],
    )
    added = scaled_derivatives()(
        hull_mass=806.0,
        length=5.2,
        water_density=1025.0,
        inertia=body["inertia"],
        added_mass_coefficients=[-1.0, -1.5, -1.0, -0.2, -0.8, -1.7],
    )

    np.testing.assert_allclose(
        np.asarray(body["M_RB"]),
        [
            [806.0, 0.0, 0.0, 0.0, 20.150000000000002, 0.0],
            [0.0, 806.0, 0.0, -20.150000000000002, 0.0, 0.0],
            [0.0, 0.0, 806.0, 0.0, 0.0, 0.0],
            [0.0, -20.150000000000002, 0.0, 456.90628749999996, 0.0, 0.0],
            [20.150000000000002, 0.0, 0.0, 0.0, 1362.6437500000002, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 1362.14],
        ],
        rtol=1e-9,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        np.diag(np.asarray(added["M_A"])),
        [68.56454046837908, 1209.0, 806.0, 91.2805075, 1089.7120000000002, 2315.638],
        rtol=1e-9,
    )
