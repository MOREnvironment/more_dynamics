# Closed form, no MGM counterpart: the commanded wrench acts on the vehicle unchanged
import numpy as np

from more_dynamics.models.shared.prescribed_wrench import prescribed_wrench


def test_prescribed_wrench_passes_the_command_through():
    command = np.array([10.0, -4.0, 2.0, 1.0, -3.0, 5.0])

    result = prescribed_wrench()(command=command)

    np.testing.assert_allclose(np.asarray(result["tau"]).reshape(-1), command)
