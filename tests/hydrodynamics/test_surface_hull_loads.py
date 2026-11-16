# Numbers: MGM 34e8f158, more_generic_models/dynamics/plant/matrices/hydrodynamics.py:242 (cross_flow_drag, hoerner, one hull)
import numpy as np

from more_dynamics.models.cross_flow.cross_flow_strip import (
    cross_flow_strip_rectangular_section_hoerner,
)


def test_hoerner_cross_flow_matches_mgm():
    model = cross_flow_strip_rectangular_section_hoerner()

    result = model(
        nu_r=[1.5, 0.3, 0.2, 0.0, 0.05, 0.1],
        length=3.0,
        draft=0.2,
        beam=0.4,
        water_density=1025.0,
    )

    np.testing.assert_allclose(
        np.asarray(result["tau"]).reshape(-1),
        [0.0, -24.755199767496055, -21.265791119112393, 0.0, -7.599403506236528, -11.399105259354789],
        rtol=1e-9,
        atol=1e-12,
    )


def test_cross_flow_vanishes_without_lateral_motion():
    model = cross_flow_strip_rectangular_section_hoerner()

    result = model(
        nu_r=[2.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        length=3.0,
        draft=0.2,
        beam=0.4,
        water_density=1025.0,
    )

    np.testing.assert_allclose(np.asarray(result["tau"]).reshape(-1), np.zeros(6), atol=1e-12)
