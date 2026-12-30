from __future__ import annotations

import importlib

import numpy as np
import pandas as pd

from src.biology import _format_de


def test_statsmodels_api_imports_with_pinned_scipy():
    assert importlib.import_module("statsmodels.api")


def test_adjusted_p_values_match_statsmodels_0_14_4_exactly():
    p_value = np.array([
        0.205,
        0.001,
        0.039,
        np.nan,
        0.041,
        0.008,
        0.042,
        0.06,
        0.0,
        0.074,
        0.039,
        1e-300,
        1.0,
    ])
    # Generated with statsmodels 0.14.4; SciPy's false_discovery_control differs in the last bit.
    expected = np.array([
        0.24227272727272725,
        0.004333333333333333,
        0.06825,
        1.0,
        0.06825,
        0.026,
        0.06825,
        0.08666666666666667,
        0.0,
        0.0962,
        0.06825,
        6.5e-300,
        1.0,
    ])
    ones = np.ones_like(p_value)
    genes = pd.Index([f"GENE{index}" for index in range(len(p_value))])
    result = _format_de(genes, ones, ones, ones, p_value, "test")
    np.testing.assert_array_equal(result["adjusted_p_value"].to_numpy(), expected)
