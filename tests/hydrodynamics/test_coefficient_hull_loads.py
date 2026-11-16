# Closed form, no MGM counterpart (npsauv.m 242-275): Y = 1/2 rho L^2 Y_v' u v with every other coefficient zero
import numpy as np

from more_dynamics.models.coefficient_loads.coefficient_loads import (
    coefficient_hull_loads,
    coefficient_hull_loads_parameters,
)


def hull_loads(velocity, **coefficients):
    declared = {p.name: 0.0 for p in coefficient_hull_loads_parameters()}
    declared.update(coefficients)
    model = coefficient_hull_loads()
    result = model(
        relative_velocity=velocity,
        mass=30.0,
        inertia_diagonal=[0.1, 3.0, 3.0],
        inertia_products=[0.0, 0.0, 0.0],
        center_of_gravity=[0.0, 0.0, 0.0],
        length=1.6,
        water_density=1025.0,
        **declared,
    )
    return np.asarray(result["hydrodynamic_force"]).reshape(-1)


def test_sway_coefficient_gives_the_quadratic_lateral_force():
    force = hull_loads([1.5, 0.3, 0.0, 0.0, 0.0, 0.0], nondim_Yv=-0.5)

    np.testing.assert_allclose(force, [0.0, -295.2, 0.0, 0.0, 0.0, 0.0], atol=1e-9)


def test_no_force_at_rest():
    force = hull_loads(np.zeros(6), nondim_Yv=-0.5)

    np.testing.assert_allclose(force, np.zeros(6), atol=1e-12)
