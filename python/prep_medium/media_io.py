"""Read/write 2D media files compatible with src/media/media_read_file.cpp.

Two ASCII formats are supported:

1. Layer (interface) format, selected by JSON "input_way": "infile_layer":
       media_type
       NI                       # number of interfaces
       npoint                   # for each interface
       xloc elev prop prop_coef prop_pow ...
       ...
   For each property the C reader evaluates
       value = base + grad * (elevation_interface - z)**pow
   below that interface.

2. Grid format, selected by JSON "input_way": "infile_grid":
       media_type
       NL                       # number of layers
       NGz_1 ... NGz_NL         # number of vertical grid points per layer
       NX MINX DX
       elev prop ...            # for each surface (sum(NGz)) and x point
"""
import numpy as np

# Property columns follow the exact fscanf order in media_read_file.cpp.
LAYER_SPECS = {
    'one_component': ['val'],
    'acoustic_isotropic': ['density', 'Vp'],
    'elastic_isotropic': ['density', 'Vp', 'Vs'],
    'elastic_vti_prem': ['density', 'Vph', 'Vpv', 'Vsv', 'eta'],
    'elastic_vti_thomsen': ['density', 'Vpv', 'Vsv', 'epsilon', 'delta'],
    'elastic_vti_cij': ['density', 'C11', 'C33', 'C55', 'C13'],
    'elastic_tti_thomsen': ['density', 'Vpv', 'Vsv', 'epsilon', 'delta', 'dip'],
    'elastic_tti_bond': ['density', 'C11', 'C33', 'C55', 'C13', 'dip'],
    'elastic_aniso_cij': ['density', 'C11', 'C13', 'C15', 'C33', 'C35', 'C55'],
}

GRID_SPECS = {
    'one_component': ['val'],
    'acoustic_isotropic': ['density', 'Vp'],
    'elastic_isotropic': ['density', 'Vp', 'Vs'],
    'elastic_vti_prem': ['density', 'Vph', 'Vpv', 'Vsv', 'eta'],
    'elastic_vti_thomsen': ['density', 'Vpv', 'Vsv', 'epsilon', 'delta'],
    'elastic_vti_cij': ['density', 'C11', 'C33', 'C55', 'C13'],
    'elastic_tti_thomsen': ['density', 'Vpv', 'Vsv', 'epsilon', 'delta', 'dip'],
    'elastic_tti_bond': ['density', 'C11', 'C33', 'C55', 'C13', 'dip'],
    'elastic_aniso_cij': ['density', 'C11', 'C13', 'C15', 'C33', 'C35', 'C55'],
}


def _format_rows(columns, desc):
    """Format a list of 1-D arrays row-wise into ASCII lines."""
    arr = np.column_stack([np.asarray(c, dtype=float) for c in columns])
    if not np.all(np.isfinite(arr)):
        raise ValueError(f'non-finite values in {desc}')
    return '\n'.join(' '.join(f'{v:.10g}' for v in row) for row in arr) + '\n'


def write_layer_file(fname, media_type, interfaces):
    """Write a 2D layer-interface file.

    interfaces: list of dicts ordered shallow -> deep.  Each dict has
    'xloc', 'elevation' and for every property name in LAYER_SPECS:
    '<prop>', '<prop>_coef', '<prop>_pow' arrays of length npoint.
    """
    if media_type not in LAYER_SPECS:
        raise ValueError(f'unsupported media_type: {media_type}')
    props = LAYER_SPECS[media_type]
    with open(fname, 'w') as f:
        f.write(f'{media_type}\n')
        f.write(f'{len(interfaces)}\n')
        for idx, itf in enumerate(interfaces):
            xloc = np.asarray(itf['xloc'], dtype=float).ravel()
            elev = np.asarray(itf['elevation'], dtype=float).ravel()
            npoint = len(xloc)
            if elev.size != npoint:
                raise ValueError(f'interface {idx}: xloc/elevation size mismatch')
            if npoint > 1 and not np.all(np.diff(xloc) > 0):
                raise ValueError(f'interface {idx}: xloc must be strictly increasing')
            cols = [xloc, elev]
            for p in props:
                for suffix in ('', '_coef', '_pow'):
                    key = p + suffix
                    if key not in itf:
                        raise ValueError(f'interface {idx}: missing key {key}')
                    arr = np.asarray(itf[key], dtype=float).ravel()
                    if arr.size != npoint:
                        raise ValueError(
                            f'interface {idx}: {key} size {arr.size} != {npoint}')
                    cols.append(arr)
            f.write(f'{npoint}\n')
            f.write(_format_rows(cols, f'layer interface {idx}'))


def read_layer_file(fname):
    """Read a 2D layer-interface file into a dict."""
    with open(fname, 'r') as f:
        tokens = []
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            tokens.extend(line.split())
    pos = 0
    media_type = tokens[pos]
    pos += 1
    if media_type not in LAYER_SPECS:
        raise ValueError(f'unsupported media_type: {media_type}')
    props = LAYER_SPECS[media_type]
    ncols = 2 + 3 * len(props)
    ni = int(tokens[pos])
    pos += 1
    interfaces = []
    for _ in range(ni):
        npoint = int(tokens[pos])
        pos += 1
        count = npoint * ncols
        vals = np.array(tokens[pos:pos + count], dtype=float)
        if vals.size != count:
            raise ValueError(f'{fname}: unexpected end of file')
        pos += count
        vals = vals.reshape(npoint, ncols)
        itf = {'xloc': vals[:, 0].copy(), 'elevation': vals[:, 1].copy()}
        for i, p in enumerate(props):
            base = 2 + 3 * i
            itf[p] = vals[:, base].copy()
            itf[p + '_coef'] = vals[:, base + 1].copy()
            itf[p + '_pow'] = vals[:, base + 2].copy()
        interfaces.append(itf)
    return {'media_type': media_type, 'interfaces': interfaces}


def write_grid_file(fname, media_type, NGz, NX, MINX, DX,
                    elevation, props):
    """Write a 2D grid-media file.

    NGz: number of vertical grid points in each layer (length NL).
    elevation, props[prop]: arrays of shape (sum(NGz), NX).
    """
    if media_type not in GRID_SPECS:
        raise ValueError(f'unsupported media_type: {media_type}')
    spec = GRID_SPECS[media_type]
    ngz = [int(v) for v in NGz]
    ni = sum(ngz)
    nx = int(NX)
    elev = np.asarray(elevation, dtype=float)
    if elev.shape != (ni, nx):
        raise ValueError(
            f'elevation shape {elev.shape} != expected ({ni}, {nx})')
    cols = [elev.reshape(-1)]
    for p in spec:
        if p not in props:
            raise ValueError(f'missing property {p}')
        arr = np.asarray(props[p], dtype=float)
        if arr.shape != (ni, nx):
            raise ValueError(
                f'{p} shape {arr.shape} != expected ({ni}, {nx})')
        cols.append(arr.reshape(-1))

    with open(fname, 'w') as f:
        f.write(f'{media_type}\n')
        f.write(f'{len(ngz)}\n')
        f.write(''.join(f' {v:6d}' for v in ngz) + '\n')
        f.write(f'{nx:d} {float(MINX):.10g} {float(DX):.10g}\n')
        f.write(_format_rows(cols, 'grid media'))


def read_grid_file(fname):
    """Read a 2D grid-media file into a dict."""
    with open(fname, 'r') as f:
        tokens = []
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            tokens.extend(line.split())
    pos = 0
    media_type = tokens[pos]
    pos += 1
    if media_type not in GRID_SPECS:
        raise ValueError(f'unsupported media_type: {media_type}')
    spec = GRID_SPECS[media_type]
    nl = int(tokens[pos])
    pos += 1
    ngz = [int(tokens[pos + i]) for i in range(nl)]
    pos += nl
    nx = int(tokens[pos])
    minx = float(tokens[pos + 1])
    dx = float(tokens[pos + 2])
    pos += 3
    ni = sum(ngz)
    ncols = 1 + len(spec)
    count = ni * nx * ncols
    vals = np.array(tokens[pos:pos + count], dtype=float)
    if vals.size != count:
        raise ValueError(f'{fname}: unexpected end of file')
    vals = vals.reshape(ni, nx, ncols)
    data = {
        'media_type': media_type,
        'NGz': np.array(ngz, dtype=int),
        'NX': nx,
        'MINX': minx,
        'DX': dx,
        'elevation': vals[:, :, 0].copy(),
    }
    for i, p in enumerate(spec):
        data[p] = vals[:, :, 1 + i].copy()
    return data
