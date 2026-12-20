import numpy as np

# SAC header layout (little-endian):
#   70 float32 (words 1..70), 40 int32 (words 71..110), 192 bytes char, data

FLOAT_FIELDS = {
    1: 'DELTA', 2: 'DEPMIN', 3: 'DEPMAX', 4: 'SCALE', 5: 'ODELTA',
    6: 'B', 7: 'E', 8: 'O', 9: 'A',
    11: 'T0', 12: 'T1', 13: 'T2', 14: 'T3', 15: 'T4',
    16: 'T5', 17: 'T6', 18: 'T7', 19: 'T8', 20: 'T9',
    21: 'F',
    22: 'RESP0', 23: 'RESP1', 24: 'RESP2', 25: 'RESP3', 26: 'RESP4',
    27: 'RESP5', 28: 'RESP6', 29: 'RESP7', 30: 'RESP8', 31: 'RESP9',
    32: 'STLA', 33: 'STLO', 34: 'STEL', 35: 'STDP',
    36: 'EVLA', 37: 'EVLO', 38: 'EVEL', 39: 'EVDP', 40: 'MAG',
    41: 'USER0', 42: 'USER1', 43: 'USER2', 44: 'USER3', 45: 'USER4',
    46: 'USER5', 47: 'USER6', 48: 'USER7', 49: 'USER8', 50: 'USER9',
    51: 'DIST', 52: 'AZ', 53: 'BAZ', 54: 'GCARC',
    57: 'DEPMEN', 58: 'CMPAZ', 59: 'CMPINC',
    60: 'XMINIMUM', 61: 'XMAXIMUM', 62: 'YMINIMUM', 63: 'YMAXIMUM',
}

INT_FIELDS = {
    71: 'NZYEAR', 72: 'NZJDAY', 73: 'NZHOUR', 74: 'NZMIN',
    75: 'NZSEC', 76: 'NZMSEC', 77: 'NVHDR', 78: 'NORID', 79: 'NEVID',
    80: 'NPTS', 82: 'NWFID', 83: 'NXSIZE', 84: 'NYSIZE',
    86: 'IFTYPE', 87: 'IDEP', 88: 'IZTYPE',
    90: 'IINST', 91: 'ISTREG', 92: 'IEVREG', 93: 'IEVTYP', 94: 'IQUAL',
    95: 'ISYNTH', 96: 'IMAGTYP', 97: 'IMAGSRC',
    106: 'LEVEN', 107: 'LPSPOL', 108: 'LOVROK', 109: 'LCALDA',
}

# name -> (byte offset, length)
CHAR_FIELDS = {
    'KSTNM': (0, 8), 'KEVNM': (8, 16), 'KHOLE': (24, 8), 'KO': (32, 8),
    'KA': (40, 8),
    'KT0': (48, 8), 'KT1': (56, 8), 'KT2': (64, 8), 'KT3': (72, 8),
    'KT4': (80, 8), 'KT5': (88, 8), 'KT6': (96, 8), 'KT7': (104, 8),
    'KT8': (112, 8), 'KT9': (120, 8),
    'KF': (128, 8),
    'KUSER0': (136, 8), 'KUSER1': (144, 8), 'KUSER2': (152, 8),
    'KCMPNM': (160, 8), 'KNETWK': (168, 8), 'KDATRD': (176, 8),
    'KINST': (184, 8),
}

FLOAT_INDEX = {v: k - 1 for k, v in FLOAT_FIELDS.items()}
INT_INDEX = {v: k - 71 for k, v in INT_FIELDS.items()}


class SacFile:
    """In-memory SAC binary file (header + float32 data)."""

    def __init__(self, floats=None, ints=None, chars=None, data=None):
        if floats is None:
            floats = np.full(70, -12345.0, dtype=np.float32)
        if ints is None:
            ints = np.full(40, -12345, dtype=np.int32)
        if chars is None:
            chars = np.full(192, 32, dtype=np.uint8)
        self.floats = np.asarray(floats, dtype=np.float32).copy()
        self.ints = np.asarray(ints, dtype=np.int32).copy()
        self.chars = np.asarray(chars, dtype=np.uint8).copy()
        if data is None:
            data = np.zeros(0, dtype=np.float32)
        self.data = np.asarray(data, dtype=np.float32).copy()

    @property
    def t(self):
        if int(self.ints[INT_INDEX['LEVEN']]) == 0:
            raise ValueError('LEVEN must = 1; SAC file not evenly spaced')
        npts = int(self.ints[INT_INDEX['NPTS']])
        b = float(self.floats[FLOAT_INDEX['B']])
        e = float(self.floats[FLOAT_INDEX['E']])
        return np.linspace(b, e, npts)

    def get(self, name):
        key = name.upper().strip()
        if key in FLOAT_INDEX:
            return float(self.floats[FLOAT_INDEX[key]])
        if key in INT_INDEX:
            return int(self.ints[INT_INDEX[key]])
        if key in CHAR_FIELDS:
            off, length = CHAR_FIELDS[key]
            return self.chars[off:off + length].tobytes().decode(
                'latin-1').rstrip('\x00')
        raise KeyError(f"unknown SAC header field: {name}")

    def set(self, name, value):
        key = name.upper().strip()
        if key in FLOAT_INDEX:
            self.floats[FLOAT_INDEX[key]] = np.float32(value)
        elif key in INT_INDEX:
            self.ints[INT_INDEX[key]] = np.int32(int(round(float(value))))
        elif key in CHAR_FIELDS:
            off, length = CHAR_FIELDS[key]
            if isinstance(value, bytes):
                raw = value
            else:
                raw = str(value).encode('ascii', errors='replace')
            raw = raw[:length].ljust(length, b' ')
            self.chars[off:off + length] = np.frombuffer(raw, dtype=np.uint8)
        else:
            raise KeyError(f"unknown SAC header field: {name}")
        return self

    def copy(self):
        return SacFile(self.floats.copy(), self.ints.copy(),
                       self.chars.copy(), self.data.copy())
