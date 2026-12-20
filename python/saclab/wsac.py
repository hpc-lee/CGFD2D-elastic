import numpy as np
from saclab.core import SacFile


def wsac(*args):
    """Write little-endian SAC binary file(s): wsac(outname, sacfile[, ...])."""
    if len(args) < 2 or len(args) % 2 != 0:
        raise ValueError('Not enough input arguments ...')
    for i in range(0, len(args), 2):
        outname = args[i]
        sac = args[i + 1]
        if not isinstance(sac, SacFile):
            raise TypeError('Specified variable is not in SAC format ...')
        raw = (np.asarray(sac.floats, dtype='<f4').tobytes()
               + np.asarray(sac.ints, dtype='<i4').tobytes()
               + np.asarray(sac.chars, dtype=np.uint8).tobytes()
               + np.asarray(sac.data, dtype='<f4').tobytes())
        with open(outname, 'wb') as f:
            f.write(raw)
