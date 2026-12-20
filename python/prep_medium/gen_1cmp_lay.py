"""Generate a 2D modified Can4 model (one-component layer files)."""
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from prep_medium.media_io import write_layer_file

NI = 4

H = np.array([0.0, -173 * 3, -725 * 3, -1156 * 3])

# media info of the first layer
rho0 = 1000.0
vp0 = 1500.0
vs0 = 1000.0
par_grad = 0.0
par_pow = 1.0

rho = np.zeros(NI)
vp = np.zeros(NI)
vs = np.zeros(NI)
rho[0], vp[0], vs[0] = rho0, vp0, vs0
for ni in range(1, NI):
    rho[ni] = rho[ni - 1] * 1.5
    vp[ni] = vp[ni - 1] * 1.5
    vs[ni] = vs[ni - 1] * 1.5

MINX = -2500.0
DX = 500.0
NX = 101
xvec = np.arange(NX) * DX + MINX

elevation = np.zeros((NI, NX))
Vp2d = np.zeros((NI, NX))
Vs2d = np.zeros((NI, NX))
Dp2d = np.zeros((NI, NX))

# calculate elevation
for ni in range(NI):
    elev = H[ni] * np.minimum(1.0, (10000.0 - xvec) / 5000.0)
    elev[elev > 0] = 0.0
    elevation[ni, :] = elev
    Vp2d[ni, :] = vp[ni]
    Vs2d[ni, :] = vs[ni]
    Dp2d[ni, :] = rho[ni]

# plot
fig, ax = plt.subplots()
for ni in range(NI):
    ax.plot(xvec, elevation[ni, :])
ax.set_xlabel('x')
ax.set_ylabel('elevation')
ax.set_title('The build model')

for filename, data in [('can4_rho.md2lay', Dp2d),
                       ('can4_vp.md2lay', Vp2d),
                       ('can4_vs.md2lay', Vs2d)]:
    interfaces = []
    for ni in range(NI):
        interfaces.append({
            'xloc': xvec,
            'elevation': elevation[ni, :],
            'val': data[ni, :],
            'val_coef': np.full(NX, par_grad),
            'val_pow': np.full(NX, par_pow),
        })
    write_layer_file(filename, 'one_component', interfaces)

plt.show()
