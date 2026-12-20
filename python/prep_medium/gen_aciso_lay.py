"""Generate a 2D low-velocity basin model (acoustic isotropic, layer file)."""
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from prep_medium.media_io import write_layer_file

# ----------------------------------------------------------------------
#-- x sampling
# ----------------------------------------------------------------------
nghost = 3
nx = 126
dx = 100.0
x0 = 0.0 - nghost * dx
Lx = nx * dx
x1d = np.arange(nx) * dx + x0

ny = 106
dy = 100.0
y0 = 0.0 - nghost * dy
Ly = ny * dy
y1d = np.arange(ny) * dy + y0

basin_x0 = x1d[49]
basin_y0 = y1d[52]
basin_e0 = 0.0
basin_r0 = 15 * dx

# ----------------------------------------------------------------------
#-- velocity structures
# ----------------------------------------------------------------------
num_of_layer = 3
dep = [-1e3, basin_r0, 3e3, 10e3]

Vp = [1500.0, 3000.0, 5000.0, 8000.0]
Vp_grad = [0.2, 0.0, 0.0, 0.0]
Vp_pow = [1.0, 1.0, 1.0, 1.0]

den = [1000.0, 2000.0, 3000.0, 3500.0]
den_grad = [0.2, 0.0, 0.0, 0.0]
den_pow = [1.0, 1.0, 1.0, 1.0]

nif = num_of_layer + 1
lay_elev = np.zeros((nx, nif))
lay_Vp = np.zeros((nx, nif))
lay_den = np.zeros((nx, nif))

#-- 1st: free surface
lay_elev[:, 0] = -dep[0]
for n in range(nif):
    lay_Vp[:, n] = Vp[n]
    lay_den[:, n] = den[n]

#-- 2nd: basin
lay_elev[:, 1] = lay_elev[:, 0]
dxb = x1d - basin_x0
mask = np.abs(dxb) <= basin_r0
lay_elev[mask, 1] = -(np.sqrt(basin_r0 ** 2 - dxb[mask] ** 2) + basin_e0)

# velocity perturbation
num_circle_x = 4
num_circle_y = 3
pert = (np.cos(num_circle_x * x1d / Lx * 2 * np.pi)
        * np.cos(num_circle_y * basin_y0 / Ly * 2 * np.pi)
        * 0.2 + 1.0)
lay_Vp[:, 1] *= pert
lay_den[:, 1] *= pert

#-- 3rd: topo
num_circle_x = 3
num_circle_y = 1
lay_elev[:, 2] = (np.cos(num_circle_x * x1d / Lx * 2 * np.pi)
                  * np.cos(num_circle_y * basin_y0 / Ly * 2 * np.pi)
                  * 5 * dx - dep[2])

#-- 4th: topo
lay_elev[:, 3] = -dep[3]

# ----------------------------------------------------------------------
#-- plot
# ----------------------------------------------------------------------
fig, ax = plt.subplots()
for ilay in range(nif):
    ax.plot(x1d, lay_elev[:, ilay])
ax.set_xlabel('x')
ax.set_ylabel('elevation')
ax.set_title('The build model')

# ----------------------------------------------------------------------
#-- create model structure and export
# ----------------------------------------------------------------------
interfaces = []
for n in range(nif):
    itf = {
        'xloc': x1d,
        'elevation': lay_elev[:, n],
        'density': lay_den[:, n],
        'density_coef': np.full(nx, den_grad[n]),
        'density_pow': np.full(nx, den_pow[n]),
        'Vp': lay_Vp[:, n],
        'Vp_coef': np.full(nx, Vp_grad[n]),
        'Vp_pow': np.full(nx, Vp_pow[n]),
    }
    interfaces.append(itf)

fnm_ou = 'basin_ac_iso.md2lay'
write_layer_file(fnm_ou, 'acoustic_isotropic', interfaces)

plt.show()
