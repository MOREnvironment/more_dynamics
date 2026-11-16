# Closed form, no MGM counterpart (npsauv.m 166-172): M_A = 1/2 rho L^3 T^-1 (-D) T^-1, T^-1 = diag(1, 1, 1, L, L, L)
import numpy as np

from more_dynamics.models.added_mass.added_mass_parts import (
    GIVEN_DERIVATIVE_ADDED_MASS_NAMES,
    given_derivative_added_mass,
)


def test_given_derivatives_scale_to_the_added_mass_matrix():
    values = {f"nondim_{name}": 0.0 for name in GIVEN_DERIVATIVE_ADDED_MASS_NAMES}
    values.update({"nondim_Xudot": -0.001, "nondim_Yvdot": -0.03, "nondim_Yrdot": 0.002,
                   "nondim_Nvdot": 0.002})

    result = given_derivative_added_mass()(length=1.6, water_density=1025.0, **values)

    mass = np.asarray(result["M_A"])
    np.testing.assert_allclose(mass[0, 0], 2.0992, rtol=1e-9)
    np.testing.assert_allclose(mass[1, 1], 62.976, rtol=1e-9)
    np.testing.assert_allclose(mass[1, 5], -6.71744, rtol=1e-9)
    np.testing.assert_allclose(mass, mass.T, atol=1e-12)
