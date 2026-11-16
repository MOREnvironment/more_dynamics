# Closed form, no MGM counterpart: WGS-84 normal gravity g(45 deg) = 9.8062 m/s^2 (MSS gravity.m 11-12)
import numpy as np

from more_dynamics.models.site.site import site_at_latitude, site_given


def test_site_at_latitude_gives_wgs84_gravity_and_passes_the_water_through():
    result = site_at_latitude()(
        latitude=np.pi / 4, water_density=1025.0, kinematic_viscosity=1e-6
    )

    np.testing.assert_allclose(float(result["gravity"]), 9.8062, atol=1e-4)
    np.testing.assert_allclose(float(result["water_density"]), 1025.0)
    np.testing.assert_allclose(float(result["kinematic_viscosity"]), 1e-6)


def test_given_site_returns_the_given_values():
    result = site_given()(gravity=9.81, water_density=998.0, kinematic_viscosity=1e-6)

    np.testing.assert_allclose(float(result["gravity"]), 9.81)
    np.testing.assert_allclose(float(result["water_density"]), 998.0)
