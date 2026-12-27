import unittest

import numpy as np

from rfdiffusion.igso3 import d_logf_d_omega


class TestIGSO3(unittest.TestCase):
    def test_float64_log_derivative(self):
        omega = np.array([0.5, 1.0], dtype=np.float64)
        variance = 0.7
        # With two terms the density is 1 + 3 exp(-t) (1 + 2 cos(omega)).
        coeff = 3 * np.exp(-variance)
        expected = -2 * coeff * np.sin(omega) / (1 + coeff * (1 + 2 * np.cos(omega)))
        actual = d_logf_d_omega(omega, variance, L=2)
        np.testing.assert_allclose(actual, expected, rtol=1e-12)
