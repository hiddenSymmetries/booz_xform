#!/usr/bin/env python3

import unittest
import os
import numpy as np
from booz_xform import Booz_xform, omp_max_threads

TEST_DIR = os.path.join(os.path.dirname(__file__), 'test_files')

class MainTest(unittest.TestCase):
    def test_numpy_array_assignment(self):
        b = Booz_xform()
        b.xm = np.array([0.0, 1.0, 2.0])
        np.testing.assert_array_equal(b.xm, [0, 1, 2])

    def test_compute_surfs_edit(self):
        b = Booz_xform()
        b.read_wout(os.path.join(TEST_DIR, 'wout_li383_1.4m.nc'))
        b.compute_surfs = [10, 15]
        np.testing.assert_allclose(b.compute_surfs, [10, 15])

    def test_radial_current_drift(self):
        """Compare with values from an independent code, libneo 88465e6
        (radial_current_drift in equilibrium_consistency.f90), which
        splines the full-grid quantities and samples other surfaces."""
        for name, expected in [('li383_1.4m', 0.1064),
                               ('up_down_asymmetric_tokamak', 0.01746)]:
            b = Booz_xform()
            b.read_wout(os.path.join(TEST_DIR, 'wout_' + name + '.nc'))
            np.testing.assert_allclose(b.radial_current_drift, expected, rtol=0.05)
        b.read_wout(os.path.join(TEST_DIR, 'wout_circular_tokamak.nc'))
        self.assertLess(b.radial_current_drift, 1e-3)

    def test_omp_max_threads(self):
        """The C++ side of the code should always see at least 1 thread."""
        self.assertGreater(omp_max_threads(), 0)

if __name__ == '__main__':
    unittest.main()
