import numpy as np
from saclab.core import SacFile, CHAR_FIELDS
from saclab.ch import ch


def bsac(xinput, yinput) -> SacFile:
    """Create a SAC-file object from x/y arrays."""
    x = np.asarray(xinput, dtype=float).ravel()
    y = np.asarray(yinput, dtype=float).ravel()
    if len(x) != len(y):
        raise ValueError('xinput and yinput must have the same length')

    chars = np.full(192, 32, dtype=np.uint8)
    sac = SacFile(chars=chars, data=y.astype(np.float32))
    for name, (off, length) in CHAR_FIELDS.items():
        sac.set(name, '-12345')

    sac = ch(sac,
             'DELTA', x[1] - x[0],
             'B', x[0],
             'E', x[-1],
             'DEPMIN', np.min(y),
             'DEPMAX', np.max(y),
             'DEPMEN', np.mean(y),
             'NPTS', len(x),
             'IFTYPE', 1,
             'LEVEN', 1,
             'LCALDA', 1,
             'LOVROK', 1,
             'NVHDR', 6,
             'LPSPOL', 0,
             'KCMPNM', 'Q',
             'KSTNM', 'matlab')
    return sac
