# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/matrices/frequency_reduction.py:133 (power_based_reduction),
# omega_p 2.7 rad/s, gamma 3.3, diagonal tables at six frequencies
import numpy as np

from more_dynamics.models.frequency_reduction.power_based import power_based_reduction

FREQUENCIES = [0.0, 0.5, 1.0, 2.0, 3.0, 5.0]


def diagonal_tables():
    added_mass = np.zeros((6, 6, 6))
    potential_damping = np.zeros((6, 6, 6))
    for k, w in enumerate(FREQUENCIES):
        added_mass[k] = np.diag([10 + w, 30 + 2 * w, 40 - w, 3 + 0.1 * w, 6 + w, 7 + 0.5 * w])
        potential_damping[k] = np.diag([1.0, 2 * w + 1, 3 / (1 + w), 0.1, 0.2 * w, 0.3])
    return added_mass.reshape(-1), potential_damping.reshape(-1)


def test_power_based_reduction_matches_mgm_equivalent_matrices():
    added_mass, damping = diagonal_tables()

    result = power_based_reduction(FREQUENCIES)(
        added_mass=added_mass, potential_damping=damping, omega_p=2.7, spectrum_gamma=3.3
    )

    np.testing.assert_allclose(
        np.diag(np.asarray(result["added_mass_at_table_reference"])),
        [12.989626411307736, 35.97925282261548, 37.01037358869227,
         3.2989626411307733, 8.989626411307738, 8.494813205653868],
        rtol=1e-9,
    )
    np.testing.assert_allclose(
        np.diag(np.asarray(result["potential_damping_at_table_reference"])),
        [1.0, 6.979252822615474, 0.765715980040352, 0.1, 0.5979252822615475, 0.3],
        rtol=1e-9,
    )


def test_a_table_constant_in_frequency_reduces_to_itself():
    table = np.tile(np.arange(36, dtype=float), len(FREQUENCIES))

    result = power_based_reduction(FREQUENCIES)(
        added_mass=table, potential_damping=table, omega_p=2.7, spectrum_gamma=3.3
    )

    np.testing.assert_allclose(
        np.asarray(result["added_mass_at_table_reference"]).reshape(-1),
        np.arange(36, dtype=float),
        atol=1e-9,
    )
