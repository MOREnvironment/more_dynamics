# Closed form, no MGM counterpart: lift = 1/2 rho S U^2 c_L alpha along the lift axis, drag along -chord (remus100.m 239-246)
import numpy as np

from more_dynamics.models.fin.flow_angle.small_angle import small_angle_casadi
from more_dynamics.models.fin.inflow.rigid_point import rigid_point_casadi
from more_dynamics.models.fin.interference.none import none_casadi
from more_dynamics.models.fin.lifting_fin import lifting_fin_casadi
from more_dynamics.models.fin.section.lift_times_angle import lift_times_angle_casadi
from more_dynamics.models.servo.servo import servo_casadi

PARTS = {
    "servo": servo_casadi(dynamics="none", rate_limit=False, angle_limit="none"),
    "inflow": rigid_point_casadi(),
    "flow_angle": small_angle_casadi(),
    "interference": none_casadi(),
    "section": lift_times_angle_casadi(),
}
GEOMETRY = {
    "fin_position": [-0.5, 0.0, 0.0],
    "chord_axis": [1.0, 0.0, 0.0],
    "lift_axis": [0.0, 0.0, 1.0],
    "fin_area": 0.01,
    "section.lift_slope": 3.0,
}


def test_fin_lift_drag_and_moment_follow_the_lift_law():
    model = lifting_fin_casadi(PARTS)

    result = model(
        command=0.1, state=[], nu_r=[2.0, 0, 0, 0, 0, 0], water_density=1025.0, **GEOMETRY
    )

    np.testing.assert_allclose(float(result["angle_of_attack"]), 0.1)
    np.testing.assert_allclose(
        np.asarray(result["tau"]).reshape(-1),
        [-0.615, 0.0, 6.15, 0.0, 3.075, 0.0],
        rtol=1e-9,
        atol=1e-12,
    )


def test_fin_gives_no_force_at_rest():
    model = lifting_fin_casadi(PARTS)

    result = model(command=0.1, state=[], nu_r=np.zeros(6), water_density=1025.0, **GEOMETRY)

    np.testing.assert_allclose(np.asarray(result["tau"]).reshape(-1), np.zeros(6), atol=1e-12)
