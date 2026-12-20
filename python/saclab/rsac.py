import numpy as np
from saclab.core import SacFile, INT_INDEX


def rsac(sacfile: str) -> SacFile:
    """Read a little-endian SAC binary file."""
    with open(sacfile, 'rb') as f:
        raw = f.read()
    if len(raw) < 632:
        raise ValueError(f"rsac: file {sacfile} is too short for a SAC header")

    floats = np.frombuffer(raw[:280], dtype='<f4').copy()
    ints = np.frombuffer(raw[280:440], dtype='<i4').copy()
    chars = np.frombuffer(raw[440:632], dtype=np.uint8).copy()
    data = np.frombuffer(raw[632:], dtype='<f4').copy()
    sac = SacFile(floats, ints, chars, data)

    nvhdr = sac.get('NVHDR')
    if nvhdr in (4, 5):
        raise ValueError(f'NVHDR = 4 or 5. File: "{sacfile}" may be from an old version of SAC.')
    elif nvhdr != 6:
        raise ValueError(f'Current rsac byte order: "little-endian". '
                         f'File: "{sacfile}" may be of opposite byte-order.')
    if sac.get('LEVEN') == 0:
        raise ValueError('LEVEN must = 1; SAC file not evenly spaced')
    return sac
