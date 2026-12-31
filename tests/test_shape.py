import numpy as np
import pytest
import sympy as sp

from plasmaboundaries import model

CASES = [(0.32, 1.7, 0.33), (0.323, 1.8, 0.45), (0.3, 1.7, 0.0)]


def params(aspect_ratio, elongation, triangularity):
    return {"aspect_ratio": aspect_ratio, "elongation": elongation,
            "triangularity": triangularity, "A": -0.155}


@pytest.mark.parametrize("case", CASES)
def test_curvatures_match_the_model_boundary(case):
    """N_i are the curvatures of x = 1 + eps*cos(t + alpha*sin(t)),
    y = eps*kappa*sin(t) at the outer, inner and high points."""
    eps, kappa, delta = case
    t = sp.symbols("t")
    x = 1 + eps*sp.cos(t + sp.asin(delta)*sp.sin(t))
    y = eps*kappa*sp.sin(t)

    def curvature(u, v, t0):
        slope = sp.diff(u, t)/sp.diff(v, t)
        return float((sp.diff(slope, t)/sp.diff(v, t)).subs(t, t0))

    expected = curvature(x, y, 0), curvature(x, y, sp.pi), \
        curvature(y, x, sp.pi/2)
    assert np.allclose(model.compute_N_i(params(*case)), expected)
