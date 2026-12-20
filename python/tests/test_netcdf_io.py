import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from common.netcdf_io import (gather_coord, gather_media, gather_metric,
                              gather_snap)


def _create_2d_nc(fname, varnames, nx, nz, data):
    with Dataset(fname, 'w', format='NETCDF4') as ds:
        ds.createDimension('k', nz)
        ds.createDimension('i', nx)
        for v in varnames:
            var = ds.createVariable(v, 'f4', ('k', 'i'))
            var[:, :] = data[v]
        ds.setncattr('count_of_physical_points', np.array([nx, nz], dtype=np.int32))


class TestNetcdfIO(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.out = self.tmp.name
        self.nx, self.nz = 5, 4
        self.x = np.arange(self.nz * self.nx, dtype=float).reshape(self.nz, self.nx)
        self.z = self.x * 2.0
        _create_2d_nc(os.path.join(self.out, 'coord_px0_pz0.nc'),
                      ['x', 'z'], self.nx, self.nz, {'x': self.x, 'z': self.z})
        self.v = np.arange(self.nz * self.nx, dtype=float).reshape(self.nz, self.nx) + 100
        _create_2d_nc(os.path.join(self.out, 'media_px0_pz0.nc'),
                      ['rho', 'mu'], self.nx, self.nz, {'rho': self.v, 'mu': self.v + 1})
        _create_2d_nc(os.path.join(self.out, 'metric_px0_pz0.nc'),
                      ['jac'], self.nx, self.nz, {'jac': self.v + 2})

        ntime = 3
        self.snap = (np.arange(ntime * self.nz * self.nx, dtype=float)
                     .reshape(ntime, self.nz, self.nx))
        with Dataset(os.path.join(self.out, 'volume_vel.nc'), 'w',
                     format='NETCDF4') as ds:
            ds.createDimension('time', ntime)
            ds.createDimension('k', self.nz)
            ds.createDimension('i', self.nx)
            tv = ds.createVariable('time', 'f4', ('time',))
            vv = ds.createVariable('Vx', 'f4', ('time', 'k', 'i'))
            tv[:] = np.array([0.1, 0.2, 0.3], dtype=np.float32)
            vv[:, :, :] = self.snap
        self.config = os.path.join(self.out, 'test.json')
        with open(self.config, 'w') as f:
            json.dump({
                'snapshot': [{
                    'name': 'volume_vel',
                    'grid_index_start': [0, 0],
                    'grid_index_count': [self.nx, self.nz],
                    'grid_index_incre': [1, 1],
                }]
            }, f)

    def tearDown(self):
        self.tmp.cleanup()

    def test_gather_coord_full_and_subset(self):
        x, z = gather_coord(self.out, [1, 1], [-1, -1], [1, 1])
        self.assertTrue(np.allclose(x, self.x))
        self.assertTrue(np.allclose(z, self.z))

        # start=[2,2] (1-based), count=[2,2], stride=[2,2]
        x, z = gather_coord(self.out, [2, 2], [2, 2], [2, 2])
        exp = self.x[1:4:2, 1:4:2]
        self.assertEqual(x.shape, (2, 2))
        self.assertTrue(np.allclose(x, exp))
        self.assertTrue(np.allclose(z, exp * 2.0))

        # count=-1 uses ceil((n-start+1)/stride)
        x, _ = gather_coord(self.out, [2, 2], [-1, -1], [2, 1])
        exp = self.x[1:, 1::2]
        self.assertTrue(np.allclose(x, exp))

    def test_gather_media_metric(self):
        rho = gather_media(self.out, 'rho', [1, 1], [-1, -1], [1, 1])
        mu = gather_media(self.out, 'mu', [1, 1], [-1, -1], [1, 1])
        jac = gather_metric(self.out, 'jac', [1, 1], [-1, -1], [1, 1])
        self.assertTrue(np.allclose(rho, self.v))
        self.assertTrue(np.allclose(mu, self.v + 1))
        self.assertTrue(np.allclose(jac, self.v + 2))
        self.assertTrue(np.allclose(
            gather_media(self.out, 'rho', [2, 1], [3, 2], [2, 2]),
            self.v[0:4:2, 1:6:2]))

    def test_gather_snap(self):
        v, t = gather_snap(self.config, self.out, 2, 'Vx',
                           [1, 1], [-1, -1], [1, 1])
        self.assertTrue(np.allclose(v, self.snap[1]))
        self.assertAlmostEqual(t, 0.2, places=5)

        v, t = gather_snap(self.config, self.out, 3, 'Vx',
                           [2, 2], [2, 2], [2, 1])
        self.assertTrue(np.allclose(v, self.snap[2, 1:3, 1:4:2]))
        self.assertAlmostEqual(t, 0.3, places=5)

        with self.assertRaises(ValueError):
            gather_snap(self.config, self.out, 0, 'Vx', [1, 1], [-1, -1], [1, 1])
        with self.assertRaises(ValueError):
            gather_snap(self.config, self.out, 4, 'Vx', [1, 1], [-1, -1], [1, 1])

    def test_missing_file(self):
        with self.assertRaises(FileNotFoundError):
            gather_coord(os.path.join(self.out, 'nope'), [1, 1], [-1, -1], [1, 1])


if __name__ == '__main__':
    unittest.main()
