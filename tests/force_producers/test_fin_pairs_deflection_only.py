# Closed form, no MGM counterpart: lift = 0.5 rho A C_L delta U^2 (rudder along -y, stern plane along -z), moment arm x = -0.8 m
import numpy as np

from more_dynamics.models.fin.fin_pairs_deflection_only import (
    fin_pair_positions,
    fin_pairs_deflection_only,
)

PARAMETERS = {
    "rudder_area": 0.0065,
    "stern_plane_area": 0.0065,
    "rudder_lift_coefficient": 3.0,
    "stern_plane_lift_coefficient": 3.0,
    "rudder_position": -0.8,
    "stern_plane_position": -0.8,
    "max_deflection": 0.3,
    "water_density": 1025.0,
}


def test_fin_pairs_lift_and_moments_follow_the_lift_law():
    model = fin_pairs_deflection_only()

    result = model(
        command=[0.1, -0.05], nu_r=[2.0, 0.0, 0.0, 0.0, 0.0, 0.0], **PARAMETERS
    )

    tau = np.asarray(result["tau"]).reshape(-1)
    np.testing.assert_allclose(tau[1], -3.9975, rtol=1e-9)
    np.testing.assert_allclose(tau[2], 1.99875, rtol=1e-9)
    np.testing.assert_allclose(tau[4], 1.599, rtol=1e-9)
    np.testing.assert_allclose(tau[5], 3.198, rtol=1e-9)


def test_fin_pairs_give_no_force_without_flow_or_deflection():
    model = fin_pairs_deflection_only()

    still = model(command=[0.1, 0.1], nu_r=np.zeros(6), **PARAMETERS)
    straight = model(command=[0.0, 0.0], nu_r=[2.0, 0, 0, 0, 0, 0], **PARAMETERS)

    for result in (still, straight):
        np.testing.assert_allclose(
            np.asarray(result["tau"]).reshape(-1), np.zeros(6), atol=1e-12
        )


def test_both_fin_pairs_sit_at_the_tail_of_the_body():
    positions = fin_pair_positions()(semi_major_axis=0.8)

    np.testing.assert_allclose(float(positions["rudder_position"]), -0.8)
    np.testing.assert_allclose(float(positions["stern_plane_position"]), -0.8)
