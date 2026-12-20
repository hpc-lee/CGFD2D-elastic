import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from netCDF4 import Dataset
from scipy.io import loadmat

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from saclab import bsac, wsac


def _create_2d_nc(fname, varnames, nx, nz, data):
    with Dataset(fname, 'w', format='NETCDF4') as ds:
        ds.createDimension('k', nz)
        ds.createDimension('i', nx)
        for v in varnames:
            var = ds.createVariable(v, 'f4', ('k', 'i'))
            var[:, :] = data[v]
        ds.setncattr('count_of_physical_points', np.array([nx, nz], dtype=np.int32))


class TestPostScripts(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = self.tmp.name
        self.out = os.path.join(self.work, 'output')
        os.makedirs(self.out)
        self.nx, self.nz = 6, 4
        self.x = np.tile(np.arange(self.nx, dtype=float) * 100.0, (self.nz, 1))
        self.z = np.tile((np.arange(self.nz, dtype=float) - 4.0) * 100.0, (self.nx, 1)).T
        _create_2d_nc(os.path.join(self.out, 'coord_px0_pz0.nc'),
                      ['x', 'z'], self.nx, self.nz, {'x': self.x, 'z': self.z})
        base = np.full((self.nz, self.nx), 2.0)
        _create_2d_nc(os.path.join(self.out, 'media_px0_pz0.nc'),
                      ['rho', 'mu', 'lambda', 'kappa'], self.nx, self.nz,
                      {'rho': base * 1000, 'mu': base * 1e9,
                       'lambda': base * 2e9, 'kappa': base * 3e9})
        _create_2d_nc(os.path.join(self.out, 'metric_px0_pz0.nc'),
                      ['jac'], self.nx, self.nz, {'jac': base * 100.0})

        ntime = 3
        snap = np.arange(ntime * self.nz * self.nx, dtype=float).reshape(
            ntime, self.nz, self.nx)
        with Dataset(os.path.join(self.out, 'volume_vel.nc'), 'w',
                     format='NETCDF4') as ds:
            ds.createDimension('time', ntime)
            ds.createDimension('k', self.nz)
            ds.createDimension('i', self.nx)
            tv = ds.createVariable('time', 'f4', ('time',))
            vv = ds.createVariable('Vx', 'f4', ('time', 'k', 'i'))
            tv[:] = np.array([0.1, 0.2, 0.3], dtype=np.float32)
            vv[:, :, :] = snap

        # source, station files and SAC data
        self.src = os.path.join(self.work, 'test_source.src')
        with open(self.src, 'w') as f:
            f.write('# comment\nevent_test\n')
        self.station = os.path.join(self.work, 'station.list')
        with open(self.station, 'w') as f:
            f.write('# stations\n2\nrecv1 1 0 0 -300\nrecv2 1 0 100 -300\n')
        t = np.linspace(0.0, 1.0, 11)
        trace = np.exp(-((t - 0.5) ** 2) / 0.02)
        for rec in ('recv1', 'recv2'):
            wsac(os.path.join(self.out, f'event_test.{rec}.Vx.sac'),
                 bsac(t, trace))
        for no in range(2):
            wsac(os.path.join(self.out, f'event_test.line_x_1.no{no}.Vx.sac'),
                 bsac(t, trace * (no + 1)))

        self.cfg = os.path.join(self.work, 'test.json')
        with open(self.cfg, 'w') as f:
            json.dump({
                'in_source_file': self.src,
                'in_station_file': self.station,
                'receiver_line': [
                    {'name': 'line_x_1', 'grid_index_start': [0, 0],
                     'grid_index_incre': [1, 0], 'grid_index_count': 2}
                ],
                'snapshot': [
                    {'name': 'volume_vel', 'grid_index_start': [0, 0],
                     'grid_index_count': [self.nx, self.nz],
                     'grid_index_incre': [1, 1]}
                ],
            }, f)

        self.cwd = os.getcwd()
        os.chdir(self.work)

    def tearDown(self):
        plt.close('all')
        os.chdir(self.cwd)
        self.tmp.cleanup()

    def test_draw_grid_media_metric(self):
        import post.draw_grid_coord as dgc
        dgc.output_dir = self.out
        dgc.subs = [1, 1]
        dgc.subc = [-1, -1]
        dgc.subt = [1, 1]
        dgc.flag_print = 1
        dgc.flag_km = 0
        dgc.main()
        self.assertTrue(os.path.exists('grid_model4.png'))

        import post.draw_media as dm
        dm.output_dir = self.out
        dm.subs = [1, 1]
        dm.subc = [-1, -1]
        dm.subt = [1, 1]
        dm.flag_print = 1
        dm.flag_km = 0
        dm.media_type = 'el_iso'
        dm.varnm = 'Vp'
        dm.main()
        self.assertTrue(os.path.exists('Vp.png'))
        dm.varnm = 'Vs'
        dm.main()
        self.assertTrue(os.path.exists('Vs.png'))
        dm.varnm = 'rho'
        dm.main()
        self.assertTrue(os.path.exists('rho.png'))

        import post.draw_metric as dmt
        dmt.output_dir = self.out
        dmt.subs = [1, 1]
        dmt.subc = [-1, -1]
        dmt.subt = [1, 1]
        dmt.flag_print = 1
        dmt.flag_km = 0
        dmt.varnm = 'jac'
        dmt.main()
        self.assertTrue(os.path.exists('jac.png'))

    def test_draw_snap(self):
        import post.draw_snap as ds
        ds.parfnm = self.cfg
        ds.output_dir = self.out
        ds.subs = [1, 1]
        ds.subc = [-1, -1]
        ds.subt = [2, 2]
        ds.varnm = 'Vx'
        ds.ns = 1
        ds.ne = 2
        ds.nt = 1
        ds.flag_km = 0
        ds.flag_print = 1
        ds.savegif = 1
        ds.main()
        self.assertTrue(os.path.exists('Vx.gif'))
        self.assertTrue(os.path.exists('Vx_ndim_00001.png'))
        self.assertTrue(os.path.exists('Vx_ndim_00002.png'))

    def test_draw_seismo_line(self):
        import post.draw_seismo_line as dsl
        dsl.parfnm = self.cfg
        dsl.output_dir = self.out
        dsl.lineid = 1
        dsl.recid = 1
        dsl.varnm = 'Vx'
        dsl.flag_print = 1
        dsl.main()
        self.assertTrue(os.path.exists('Vx_line_no1.png'))
        d = loadmat('seismodata1.mat')
        self.assertEqual(d['seismodata1'].shape, (2, 11))
        self.assertTrue(np.allclose(np.max(d['seismodata1'], axis=1), 1.0))
        t = loadmat('seismot1.mat')['seismot1']
        self.assertEqual(t.shape, (2, 11))
        self.assertTrue(np.allclose(t[0], np.linspace(0, 1, 11)))

    def test_draw_seismo_recv(self):
        import post.draw_seismo_recv as dsr
        dsr.parfnm = self.cfg
        dsr.output_dir = self.out
        dsr.varnm = 'Vx'
        dsr.startid = 1
        dsr.endid = 2
        dsr.flag_print = 1
        dsr.main()
        self.assertTrue(os.path.exists('Vx_rec_no1.png'))
        self.assertTrue(os.path.exists('Vx_rec_no2.png'))
        d = loadmat('seismodata1.mat')
        self.assertEqual(d['seismodata1'].shape, (11, 2))
        self.assertTrue(np.allclose(np.max(np.abs(d['seismodata1']), axis=0), 1.0))


if __name__ == '__main__':
    unittest.main()
