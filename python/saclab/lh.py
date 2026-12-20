from saclab.core import (SacFile, FLOAT_FIELDS, INT_FIELDS, CHAR_FIELDS)


def lh(sac: SacFile, *names):
    """List SAC header or return requested field value(s).

    lh(sac) prints defined fields.
    lh(sac, 'DELTA', 'STLA') returns the requested values.
    """
    if not isinstance(sac, SacFile):
        raise TypeError('Specified variable is not in SAC format ...')

    def _defined(value):
        if isinstance(value, str):
            return value.strip() not in ('', '-12345')
        return value != -12345

    if len(names) == 0:
        for word, name in FLOAT_FIELDS.items():
            val = sac.get(name)
            if _defined(val):
                print(f'{name:<10} = {val:0.8g}')
        for word, name in INT_FIELDS.items():
            val = sac.get(name)
            if _defined(val):
                print(f'{name:<10} = {val:d}')
        for name in CHAR_FIELDS:
            val = sac.get(name)
            if _defined(val):
                print(f'{name:<10} = {val.rstrip()}')
        return None

    vals = []
    for name in names:
        val = sac.get(name)
        if isinstance(val, str):
            val = val.rstrip()
        vals.append(val)
    if len(vals) == 1:
        return vals[0]
    return tuple(vals)
