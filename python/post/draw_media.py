import os
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from common.netcdf_io import gather_coord, gather_media

# -------------------------- parameters input -------------------------- %
# file and path name
parfnm = '../project/test.json'
output_dir = '../project/output'

# which grid profile to plot
subs = [1, 1]     # start from index '1'
subc = [-1, -1]   # '-1' to plot all points in this dimension
subt = [1, 1]

# media_type = 'ac_iso';
media_type = 'el_iso'
# figure control parameters
flag_km = 1
flag_emlast = 1
flag_print = 0
flag_clb = 1
flag_title = 1
scl_daspect = [1, 1, 1]
clrmp = 'parula'

# variable to plot
#  'Vp', 'Vs', 'rho', 'lambda', 'mu' etc...
varnm = 'Vs'
scl_caxis = None


def _colormap(name):
    if name == 'parula':
        return 'viridis'
    return name


def main():
    # -- load coord
    x, z = gather_coord(output_dir, subs, subc, subt)

    if varnm == 'Vp':
        rho = gather_media(output_dir, 'rho', subs, subc, subt)
        if media_type == 'ac_iso':
            kappa = gather_media(output_dir, 'kappa', subs, subc, subt)
            v = (kappa / rho) ** 0.5
        elif media_type == 'el_iso':
            mu = gather_media(output_dir, 'mu', subs, subc, subt)
            lam = gather_media(output_dir, 'lambda', subs, subc, subt)
            v = ((lam + 2 * mu) / rho) ** 0.5
        else:
            raise ValueError(f'unsupported media_type for Vp: {media_type}')
        v = v / 1e3
    elif varnm == 'Vs':
        rho = gather_media(output_dir, 'rho', subs, subc, subt)
        mu = gather_media(output_dir, 'mu', subs, subc, subt)
        v = (mu / rho) ** 0.5
        v = v / 1e3
    elif varnm == 'rho':
        v = gather_media(output_dir, varnm, subs, subc, subt)
        v = v / 1e3
    else:
        v = gather_media(output_dir, varnm, subs, subc, subt)

    # - set coord unit
    if flag_km:
        x = x / 1e3
        z = z / 1e3
        str_unit = 'km'
    else:
        str_unit = 'm'

    # -- set figure
    fig, ax = plt.subplots()
    fig.patch.set_facecolor('white')

    if scl_caxis is not None:
        mesh = ax.pcolormesh(x, z, v, shading='auto', cmap=_colormap(clrmp),
                             vmin=scl_caxis[0], vmax=scl_caxis[1])
    else:
        mesh = ax.pcolormesh(x, z, v, shading='auto', cmap=_colormap(clrmp))

    ax.set_xlabel(f'X axis ({str_unit})')
    ax.set_ylabel(f'Z axis ({str_unit})')
    if scl_daspect is not None and scl_daspect[0] == scl_daspect[1]:
        ax.set_aspect('equal', adjustable='box')
    ax.autoscale(enable=True, tight=True)
    if flag_title:
        ax.set_title(varnm)
    if flag_clb:
        fig.colorbar(mesh, ax=ax)

    if flag_print:
        fig.set_size_inches(500 / 72, 500 / 72)
        plt.savefig(f'{varnm}.png', dpi=100)
    plt.show()


if __name__ == '__main__':
    main()
