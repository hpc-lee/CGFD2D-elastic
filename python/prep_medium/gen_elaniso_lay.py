"""Generate a 2D low-velocity basin model (elastic anisotropic Cij, layer file)."""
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
dep = [0.0, basin_r0, 3e3, 10e3]
den_grad = [0.0, 0.0, 0.0, 0.0]
den_pow = [0.0, 0.0, 0.0, 0.0]
C_grad = [0.0, 0.0, 0.0, 0.0]
C_pow = [0.0, 0.0, 0.0, 0.0]

nif = num_of_layer + 1
lay_elev = np.zeros((nx, nif))
lay_den = np.zeros((nx, nif))

# base Cij for layer 1 and multipliers for layers 1..4
C11_base, C13_base, C33_base, C55_base = 25.2e9, 10.9620e9, 18.0e9, 5.12e9
mult = [1.0, 2.0, 1.5, 1.0]
den = [1e3, 1.5e3, 1.2e3, 1.0e3]

lay_C11 = np.zeros((nx, nif))
lay_C13 = np.zeros((nx, nif))
lay_C15 = np.zeros((nx, nif))
lay_C33 = np.zeros((nx, nif))
lay_C35 = np.zeros((nx, nif))
lay_C55 = np.zeros((nx, nif))

lay_elev[:, 0] = -dep[0]
for n in range(nif):
    lay_den[:, n] = den[n]
    lay_C11[:, n] = C11_base * mult[n]
    lay_C13[:, n] = C13_base * mult[n]
    lay_C33[:, n] = C33_base * mult[n]
    lay_C55[:, n] = C55_base * mult[n]

#-- 2nd: basin
lay_elev[:, 1] = lay_elev[:, 0]
dxb = x1d - basin_x0
mask = np.abs(dxb) <= basin_r0
lay_elev[mask, 1] = -(np.sqrt(basin_r0 ** 2 - dxb[mask] ** 2) + basin_e0)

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
    }
    for name, arr in [('C11', lay_C11), ('C13', lay_C13), ('C15', lay_C15),
                      ('C33', lay_C33), ('C35', lay_C35), ('C55', lay_C55)]:
        itf[name] = arr[:, n]
        itf[name + '_coef'] = np.full(nx, C_grad[n])
        itf[name + '_pow'] = np.full(nx, C_pow[n])
    interfaces.append(itf)

filename = 'basin_el_aniso.md2lay'
write_layer_file(filename, 'elastic_aniso_cij', interfaces)

plt.show()
