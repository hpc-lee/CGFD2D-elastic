import numpy as np
from saclab.rqhd import rqhd


def rqbn(filename: str) -> np.ndarray:
    """Read Seismic Handler (SH) binary traces from <filename>.QBN."""
    lengths = np.atleast_1d(rqhd(filename, 'L001', 0)).astype(int)
    data = np.fromfile(filename + '.QBN', dtype='<f4')
    out = np.zeros((len(lengths), int(np.max(lengths))), dtype=np.float32)
    pos = 0
    for j, n in enumerate(lengths):
        out[j, :n] = data[pos:pos + n]
        pos += n
    return out
