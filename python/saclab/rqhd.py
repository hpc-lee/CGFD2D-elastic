import numpy as np


def rqhd(headin: str, *args):
    """Read Seismic Handler (SH) header variables from <headin>.QHD.

    Usage mirrors MATLAB rqhd(headin, name1, occurrence1, ...).
    occurrence > 0 returns that single occurrence; 0 returns all occurrences.
    """
    if len(args) < 2 or len(args) % 2 != 0:
        raise ValueError('not enough input arguments ...')
    headfile = headin + '.QHD'
    with open(headfile, 'r') as f:
        lines = f.readlines()

    g = []
    for line in lines[1:]:
        line = line.rstrip('\r\n')
        if '|' in line:
            hh = line[line.index('|') + 1:]
        else:
            hh = line
        if hh:
            g.append(hh)
    g = ''.join(g)

    results = []
    for rec in range(0, len(args), 2):
        header = str(args[rec])
        occurrence = int(args[rec + 1])

        starts = []
        pos = 0
        while True:
            p = g.find(header, pos)
            if p < 0:
                break
            starts.append(p)
            pos = p + 1
        if not starts:
            raise ValueError('header variable not defined ...')

        def _value_at(p):
            tilde = g.find('~', p)
            e2 = tilde if tilde >= 0 else len(g)
            # MATLAB: location + length(header) + 1 : e2 (1-based inclusive)
            seg = g[p + len(header) + 1:e2]
            return seg.strip()

        def _convert(seg, kind):
            if kind == 'R':
                return float(seg)
            if kind in 'LI':
                return int(round(float(seg)))
            if kind in 'CST':
                return seg
            raise ValueError('header name does not exist or is unsupported ...')

        kind = header[0]
        if kind not in 'RLICST':
            raise ValueError('header name does not exist or is unsupported ...')
        if occurrence > 0:
            results.append(_convert(_value_at(starts[occurrence - 1]), kind))
        else:
            vals = [_convert(_value_at(p), kind) for p in starts]
            if kind in 'RLI':
                vals = np.array(vals)
            results.append(vals)

    if len(results) == 1:
        return results[0]
    return tuple(results)
