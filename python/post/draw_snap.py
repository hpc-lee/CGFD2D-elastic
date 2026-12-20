import io
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from PIL import Image

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from common.netcdf_io import gather_coord, gather_snap
from common.utils import load_json_config

# -------------------------- parameters input -------------------------- %
# file and path name
parfnm = '../project/test.json'
output_dir = '../project/output'

# which grid profile to plot
subs = [1, 1]     # start from index '1'
subc = [-1, -1]   # '-1' to plot all points in this dimension
subt = [3, 3]

# which snapshot to plot
id = 1

# variable and time to plot
varnm = 'Vz'
ns = 1
ne = 31
nt = 1

scl_caxis = None  # e.g. [-5.0, 5.0] * 1e-4

# figure control parameters
flag_km = 1
flag_emlast = 1
flag_print = 0
savegif = 1

scl_daspect = [1, 1, 1]
clrmp = 'jet'
taut = 0.5


def main():
    par = load_json_config(parfnm)
    snap = par['snapshot'][0]
    snap_subs = [int(v) for v in snap['grid_index_start']]
    snap_subc = [int(v) for v in snap['grid_index_count']]
    snap_subt = [int(v) for v in snap['grid_index_incre']]

    # Coordinate indices (1-based in full coord file) matching snapshot samples.
    subs1 = [snap_subs[d] + (subs[d] - 1) * snap_subt[d] + 1 for d in range(2)]
    subt1 = [snap_subt[d] * subt[d] for d in range(2)]
    subc1 = [0, 0]
    for d in range(2):
        if subc[d] == -1:
            subc1[d] = int(np.ceil((snap_subc[d] - subs[d] + 1) / subt[d]))
        else:
            subc1[d] = int(subc[d])

    # -- load coord
    x, z = gather_coord(output_dir, subs1, subc1, subt1)

    # coordinate unit
    if flag_km:
        x = x / 1e3
        z = z / 1e3
        str_unit = 'km'
    else:
        str_unit = 'm'

    filename1 = f'{varnm}.gif'
    frames = []
    fig, ax = plt.subplots()
    fig.patch.set_facecolor('white')
    cbar = None

    for nlayer in range(ns, ne + 1, nt):
        v, t = gather_snap(parfnm, output_dir, nlayer, varnm,
                           subs, subc, subt)
        print(f'  draw {nlayer}th time step (t={t})')

        ax.clear()
        if scl_caxis is not None:
            mesh = ax.pcolormesh(x, z, v, shading='gouraud', cmap=clrmp,
                                 vmin=scl_caxis[0], vmax=scl_caxis[1])
        else:
            mesh = ax.pcolormesh(x, z, v, shading='gouraud', cmap=clrmp)
        ax.set_xlabel(f'X axis ({str_unit})')
        ax.set_ylabel(f'Z axis ({str_unit})')
        if scl_daspect is not None and scl_daspect[0] == scl_daspect[1]:
            ax.set_aspect('equal', adjustable='box')
        ax.set_title(f'Snapshot of {varnm} at {t:7.3f}s')

        if cbar is None:
            cbar = fig.colorbar(mesh, ax=ax, fraction=0.046, pad=0.04)
        else:
            cbar.update_normal(mesh)

        fig.canvas.draw()
        if savegif:
            buf = io.BytesIO()
            fig.savefig(buf, format='png')
            buf.seek(0)
            frames.append(Image.open(buf).convert('P', palette=Image.ADAPTIVE))

        if flag_print == 1:
            fnm_out = f'{varnm}_ndim_{nlayer:05d}'
            fig.savefig(f'{fnm_out}.png', dpi=100)

    if savegif and frames:
        frames[0].save(filename1, save_all=True, append_images=frames[1:],
                       duration=int(taut * 1000), loop=0)
    plt.show()


if __name__ == '__main__':
    main()
