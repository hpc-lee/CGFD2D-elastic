import io
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from saclab import SacFile, rsac, wsac, bsac, ch, lh, p1, p2, rqhd, rqbn


class TestSaclab(unittest.TestCase):
    def test_bsac_ch_lh_wsac_rsac_roundtrip(self):
        x = np.linspace(0.0, 1.0, 11)
        y = np.sin(x)
        s = bsac(x, y)
        self.assertEqual(lh(s, 'NPTS'), 11)
        self.assertAlmostEqual(lh(s, 'DELTA'), 0.1, places=6)
        self.assertAlmostEqual(lh(s, 'B'), 0.0)
        self.assertAlmostEqual(lh(s, 'E'), 1.0)
        self.assertEqual(lh(s, 'KSTNM').strip(), 'matlab')
        self.assertEqual(lh(s, 'KCMPNM').strip(), 'Q')
        self.assertTrue(np.allclose(s.t, x))
        self.assertTrue(np.allclose(s.data, y.astype(np.float32)))

        s2 = ch(s, 'STLA', 1.5, 'EVDP', 10.0, 'KSTNM', 'TEST',
                'O', 0.25, 'KT0', 'P')
        self.assertAlmostEqual(lh(s2, 'STLA'), 1.5)
        self.assertEqual(lh(s2, 'EVDP'), 10)
        self.assertEqual(lh(s2, 'KSTNM').strip(), 'TEST')
        vals = lh(s2, 'STLA', 'KSTNM')
        self.assertEqual(len(vals), 2)
        self.assertAlmostEqual(vals[0], 1.5)
        self.assertEqual(vals[1].strip(), 'TEST')

        # lh() with no field names prints header
        buf = io.StringIO()
        with redirect_stdout(buf):
            lh(s2)
        self.assertIn('NPTS', buf.getvalue())

        with tempfile.TemporaryDirectory() as d:
            fn = os.path.join(d, 'test.sac')
            wsac(fn, s2)
            self.assertEqual(os.path.getsize(fn), 632 + 11 * 4)
            r = rsac(fn)
            self.assertTrue(np.array_equal(r.floats, s2.floats))
            self.assertTrue(np.array_equal(r.ints, s2.ints))
            self.assertTrue(np.array_equal(r.chars, s2.chars))
            self.assertTrue(np.array_equal(r.data, s2.data))
            self.assertTrue(np.allclose(r.t, x, atol=1e-6))

    def test_rsac_bad_nvhdr(self):
        s = bsac(np.arange(5.0), np.arange(5.0))
        with tempfile.TemporaryDirectory() as d:
            for val in (5, 1):
                bad = s.copy()
                bad.set('NVHDR', val)
                fn = os.path.join(d, f'bad{val}.sac')
                wsac(fn, bad)
                with self.assertRaises(ValueError):
                    rsac(fn)

    def test_p1_p2_smoke(self):
        x = np.linspace(0, 1, 21)
        s = bsac(x, np.sin(2 * np.pi * x))
        s = ch(s, 'O', 0.2, 'T0', 0.5, 'KT0', 'P')
        fig = p1(s)
        plt.close(fig)
        fig = p2(s, labels=['trace1'])
        plt.close(fig)

    def test_rqhd_rqbn(self):
        with tempfile.TemporaryDirectory() as d:
            base = os.path.join(d, 'foo')
            with open(base + '.QHD', 'w') as f:
                f.write('HEADER\n')
                f.write('x|L001=3~\n')
                f.write('x|L001=2~\n')
            qbn = np.array([1.0, 2.0, 3.0, 4.0, 5.0], dtype='<f4')
            qbn.tofile(base + '.QBN')
            lengths = rqhd(base, 'L001', 0)
            self.assertTrue(np.array_equal(lengths, np.array([3, 2])))
            self.assertEqual(rqhd(base, 'L001', 2), 2)
            data = rqbn(base)
            self.assertEqual(data.shape, (2, 3))
            self.assertTrue(np.allclose(data[0], [1, 2, 3]))
            self.assertTrue(np.allclose(data[1, :2], [4, 5]))
            self.assertEqual(data[1, 2], 0.0)


if __name__ == '__main__':
    unittest.main()
