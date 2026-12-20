import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from prep_medium.media_io import (
    LAYER_SPECS, GRID_SPECS,
    write_layer_file, read_layer_file,
    write_grid_file, read_grid_file,
)


class TestPrepMediumIO(unittest.TestCase):
    def test_layer_roundtrip_all_types(self):
        rng = np.random.default_rng(0)
        with tempfile.TemporaryDirectory() as d:
            for media_type, props in LAYER_SPECS.items():
                xloc = np.array([0.0, 100.0, 250.0])
                npoint = len(xloc)
                interfaces = []
                for k in range(2):
                    itf = {
                        'xloc': xloc,
                        'elevation': np.array([-100.0, -50.0, 0.0]) - 1000.0 * k,
                    }
                    for p in props:
                        itf[p] = rng.uniform(1e3, 1e6, npoint)
                        itf[p + '_coef'] = rng.uniform(0, 1, npoint)
                        itf[p + '_pow'] = rng.uniform(1, 2, npoint)
                    interfaces.append(itf)
                fn = os.path.join(d, f'{media_type}.md2lay')
                write_layer_file(fn, media_type, interfaces)
                got = read_layer_file(fn)
                self.assertEqual(got['media_type'], media_type)
                self.assertEqual(len(got['interfaces']), 2)
                for k in range(2):
                    for key in interfaces[k]:
                        self.assertTrue(
                            np.allclose(got['interfaces'][k][key], interfaces[k][key],
                                        rtol=1e-8, atol=1e-8),
                            f'{media_type} layer {k} key {key}')

    def test_grid_roundtrip_all_types(self):
        rng = np.random.default_rng(1)
        ngz = [2, 3]
        ni, nx = sum(ngz), 4
        with tempfile.TemporaryDirectory() as d:
            for media_type, props in GRID_SPECS.items():
                elevation = rng.uniform(-5000, 0, (ni, nx))
                pdata = {p: rng.uniform(1e3, 1e6, (ni, nx)) for p in props}
                fn = os.path.join(d, f'{media_type}.md2grd')
                write_grid_file(fn, media_type, ngz, nx, -300.0, 100.0,
                                elevation, pdata)
                got = read_grid_file(fn)
                self.assertEqual(got['media_type'], media_type)
                self.assertTrue(np.array_equal(got['NGz'], ngz))
                self.assertEqual(got['NX'], nx)
                self.assertAlmostEqual(got['MINX'], -300.0)
                self.assertAlmostEqual(got['DX'], 100.0)
                self.assertTrue(np.allclose(got['elevation'], elevation))
                for p in props:
                    self.assertTrue(np.allclose(got[p], pdata[p]))

    def test_invalid_spec(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ValueError):
                write_layer_file(os.path.join(d, 'x'), 'bad_type', [])
            with self.assertRaises(ValueError):
                write_grid_file(os.path.join(d, 'x'), 'bad_type', [1],
                                1, 0, 1, np.zeros((1, 1)), {})


class TestPrepMediumScripts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dir = cls.tmp.name
        env = os.environ.copy()
        env['MPLBACKEND'] = 'Agg'
        scripts = [
            'gen_1cmp_lay.py', 'gen_aciso_lay.py', 'gen_eliso_lay.py',
            'gen_elvti_lay.py', 'gen_eltti_lay.py', 'gen_elaniso_lay.py',
            'gen_eliso_grid.py',
        ]
        for name in scripts:
            script = project_root / 'prep_medium' / name
            subprocess.run([sys.executable, str(script)], cwd=cls.dir,
                           env=env, check=True, capture_output=True, text=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def _path(self, name):
        return os.path.join(self.dir, name)

    def test_eliso_layer(self):
        m = read_layer_file(self._path('basin_el_iso.md2lay'))
        self.assertEqual(m['media_type'], 'elastic_isotropic')
        self.assertEqual(len(m['interfaces']), 4)
        i0 = m['interfaces'][0]
        self.assertAlmostEqual(i0['xloc'][0], -300.0)
        self.assertEqual(len(i0['xloc']), 126)
        self.assertTrue(np.allclose(i0['density'], 1000.0))
        self.assertTrue(np.allclose(i0['Vp'], 1500.0))
        self.assertTrue(np.allclose(i0['Vs'], 1000.0))
        # free surface 0; basin bottom at basin center x1d[49] = -1500
        self.assertTrue(np.allclose(m['interfaces'][0]['elevation'], 0.0))
        self.assertAlmostEqual(m['interfaces'][1]['elevation'][49], -1500.0)
        self.assertAlmostEqual(m['interfaces'][1]['elevation'][0], 0.0)
        self.assertTrue(np.allclose(m['interfaces'][3]['elevation'], -10000.0))

    def test_aciso_layer(self):
        m = read_layer_file(self._path('basin_ac_iso.md2lay'))
        self.assertEqual(m['media_type'], 'acoustic_isotropic')
        self.assertEqual(len(m['interfaces']), 4)
        self.assertTrue(np.allclose(m['interfaces'][0]['elevation'], 1000.0))
        self.assertTrue(np.allclose(m['interfaces'][0]['Vp'], 1500.0))
        self.assertTrue(np.allclose(m['interfaces'][3]['elevation'], -10000.0))

    def test_vti_layer(self):
        m = read_layer_file(self._path('basin_el_vti.md2lay'))
        self.assertEqual(m['media_type'], 'elastic_vti_thomsen')
        itf = m['interfaces'][0]
        self.assertTrue(np.allclose(itf['Vpv'], 1500.0))
        self.assertTrue(np.allclose(itf['Vsv'], 1000.0))
        self.assertTrue(np.allclose(itf['epsilon'], 0.5))
        self.assertTrue(np.allclose(itf['delta'], 0.5))

    def test_tti_layer(self):
        m = read_layer_file(self._path('basin_el_tti.md2lay'))
        self.assertEqual(m['media_type'], 'elastic_tti_thomsen')
        itf = m['interfaces'][0]
        self.assertTrue(np.allclose(itf['Vpv'], 1500.0))
        self.assertTrue(np.allclose(itf['dip'], 45.0))
        self.assertAlmostEqual(m['interfaces'][1]['elevation'][49], -1500.0)

    def test_aniso_layer(self):
        m = read_layer_file(self._path('basin_el_aniso.md2lay'))
        self.assertEqual(m['media_type'], 'elastic_aniso_cij')
        its = m['interfaces']
        self.assertTrue(np.allclose(its[0]['density'], 1000.0))
        self.assertTrue(np.allclose(its[1]['density'], 1500.0))
        self.assertTrue(np.allclose(its[2]['density'], 1200.0))
        self.assertTrue(np.allclose(its[0]['C11'], 25.2e9))
        self.assertTrue(np.allclose(its[1]['C11'], 50.4e9))
        self.assertTrue(np.allclose(its[2]['C11'], 37.8e9))
        self.assertTrue(np.allclose(its[0]['C15'], 0.0))
        self.assertTrue(np.allclose(its[0]['C35'], 0.0))
        self.assertTrue(np.allclose(its[3]['elevation'], -10000.0))

    def test_one_component_layers(self):
        for fname, vals in [
            ('can4_rho.md2lay', [1000.0, 1500.0, 2250.0, 3375.0]),
            ('can4_vp.md2lay', [1500.0, 2250.0, 3375.0, 5062.5]),
            ('can4_vs.md2lay', [1000.0, 1500.0, 2250.0, 3375.0]),
        ]:
            m = read_layer_file(self._path(fname))
            self.assertEqual(m['media_type'], 'one_component')
            self.assertEqual(len(m['interfaces']), 4)
            itf0 = m['interfaces'][0]
            self.assertEqual(len(itf0['xloc']), 101)
            self.assertAlmostEqual(itf0['xloc'][0], -2500.0)
            self.assertAlmostEqual(itf0['xloc'][-1], 47500.0)
            for ni, v in enumerate(vals):
                self.assertTrue(np.allclose(m['interfaces'][ni]['val'], v))
            # dipping interfaces: -519 at x=-2500, zero at x>=10000
            self.assertAlmostEqual(m['interfaces'][1]['elevation'][0], -519.0)
            self.assertTrue(np.allclose(
                m['interfaces'][1]['elevation'][itf0['xloc'] >= 10000.0], 0.0))
            self.assertTrue(np.allclose(m['interfaces'][0]['elevation'], 0.0))

    def test_eliso_grid(self):
        g = read_grid_file(self._path('topolay_el_iso.md2grd'))
        self.assertEqual(g['media_type'], 'elastic_isotropic')
        self.assertTrue(np.array_equal(g['NGz'], [11, 21, 101]))
        self.assertEqual(g['NX'], 126)
        self.assertAlmostEqual(g['MINX'], -300.0)
        self.assertAlmostEqual(g['DX'], 100.0)
        elev = g['elevation']
        self.assertEqual(elev.shape, (133, 126))
        # shared boundary elevations required by checkGridData
        self.assertTrue(np.allclose(elev[10], elev[11]))
        self.assertTrue(np.allclose(elev[31], elev[32]))
        self.assertTrue(np.allclose(elev[0], 0.0))
        self.assertTrue(np.allclose(elev[32], -5000.0))
        self.assertTrue(np.allclose(g['Vp'][0], 1510.0))
        self.assertTrue(np.allclose(g['Vs'][0], 1020.0))
        self.assertTrue(np.allclose(g['density'][0], 1000.0))
        self.assertTrue(np.allclose(g['Vp'][11], 2990.0))
        self.assertTrue(np.allclose(g['Vs'][11], 1490.0))
        self.assertTrue(np.allclose(g['Vp'][32], 5000.0))
        self.assertTrue(np.allclose(g['Vs'][32], 2500.0))
        self.assertTrue(np.allclose(elev[132], -15000.0))


if __name__ == '__main__':
    unittest.main()
