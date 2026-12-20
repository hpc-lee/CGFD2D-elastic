"""Generate a 2D low-velocity basin model (elastic isotropic, grid file)."""
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from prep_medium.media_io import write_grid_file

# ----------------------------------------------------------------------
#-- x sampling
# ----------------------------------------------------------------------
nghost = 3
nx = 126
dx = 100.0
x0 = 0.0 - nghost * dx
Lx = nx * dx
x1d = np.arange(nx) * dx + x0

# original 3D model evaluated on y=0 slice (cos(0)=1)
y_slice = 0.0
ny = 106
dy = 100.0
y0 = 0.0 - nghost * dy
Ly = ny * dy

# ----------------------------------------------------------------------
#-- velocity structures
# ----------------------------------------------------------------------
num_of_intfce = 3
num_of_point_per_lay = [11, 21, 101]
dz = 100.0

#-- background 1D structure
dep = [0.0, 2e3, 5e3]
Vp = [1500.0, 3000.0, 5000.0]
Vs = [1000.0, 1500.0, 2500.0]
den = [1000.0, 2000.0, 3000.0]

#-- interface topographies
lay_elev = np.zeros((nx, num_of_intfce))
lay_elev[:, 0] = 0.0
num_circle_x = 3
num_circle_y = 3
lay_elev[:, 1] = (np.cos(num_circle_x * x1d / Lx * 2 * np.pi)
                  * np.cos(num_circle_y * y_slice / Ly * 2 * np.pi)
                  * 5 * dx - dep[1])
lay_elev[:, 2] = -dep[2]

total_pts = int(sum(num_of_point_per_lay))
elevation = np.zeros((total_pts, nx))
rho = np.zeros((total_pts, nx))
vp_arr = np.zeros((total_pts, nx))
vs_arr = np.zeros((total_pts, nx))

#-- 1st layer
k1 = 0
npts = num_of_point_per_lay[0]
for ipt in range(1, npts + 1):
    k = k1 + ipt - 1
    t_frac = (ipt - 1) / (npts - 1)
    elev = lay_elev[:, 0] + (lay_elev[:, 1] - lay_elev[:, 0]) * t_frac
    elevation[k, :] = elev
    vp_arr[k, :] = Vp[0] + ipt * 10
    vs_arr[k, :] = Vs[0] + ipt * 20
    rho[k, :] = den[0]

#-- 2nd layer
k1 = num_of_point_per_lay[0]
npts = num_of_point_per_lay[1]
for ipt in range(1, npts + 1):
    k = k1 + ipt - 1
    t_frac = (ipt - 1) / (npts - 1)
    elev = lay_elev[:, 1] + (lay_elev[:, 2] - lay_elev[:, 1]) * t_frac
    elevation[k, :] = elev
    vp_arr[k, :] = Vp[1] - ipt * 10
    vs_arr[k, :] = Vs[1] - ipt * 10
    rho[k, :] = den[1]

#-- 3rd layer
k1 = num_of_point_per_lay[0] + num_of_point_per_lay[1]
npts = num_of_point_per_lay[2]
for ipt in range(1, npts + 1):
    k = k1 + ipt - 1
    top = lay_elev[:, 2]
    bot = top - (npts - 1) * dz
    t_frac = (ipt - 1) / (npts - 1)
    elevation[k, :] = top + (bot - top) * t_frac
    vp_arr[k, :] = Vp[2]
    vs_arr[k, :] = Vs[2]
    rho[k, :] = den[2]

# ----------------------------------------------------------------------
#-- plot
# ----------------------------------------------------------------------
fig, ax = plt.subplots()
for n in range(num_of_intfce):
    ax.plot(x1d, lay_elev[:, n])
ax.set_xlabel('x')
ax.set_ylabel('elevation')
ax.set_title('The build model')

# ----------------------------------------------------------------------
#-- export grid model
# ----------------------------------------------------------------------
fnm_ou = 'topolay_el_iso.md2grd'
write_grid_file(
    fnm_ou, 'elastic_isotropic',
    num_of_point_per_lay, nx, x0, dx,
    elevation, {'density': rho, 'Vp': vp_arr, 'Vs': vs_arr})

plt.show()
