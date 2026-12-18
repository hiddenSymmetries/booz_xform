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

    def test_compute_surfs_out_of_range(self):
        """An index past the last half-grid surface is rejected."""
        b = Booz_xform()
        b.read_wout(os.path.join(TEST_DIR, 'wout_circular_tokamak.nc'))
        b.compute_surfs = [0, b.ns_in]
        with self.assertRaises(RuntimeError):
            b.run()

    def test_omp_max_threads(self):
        """The C++ side of the code should always see at least 1 thread."""
        self.assertGreater(omp_max_threads(), 0)

if __name__ == '__main__':
    unittest.main()
