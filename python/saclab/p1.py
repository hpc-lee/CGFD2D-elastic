import numpy as np
import matplotlib.pyplot as plt

from saclab.core import SacFile


def _is_limits(obj):
    if isinstance(obj, SacFile):
        return False
    try:
        arr = np.asarray(obj, dtype=float)
    except (TypeError, ValueError):
        return False
    return arr.size == 2


def _marker_label(sac: SacFile, marker: str) -> str:
    if marker == 'O':
        return 'O'
    label = sac.get('K' + marker).strip()
    if label in ('', '-12345'):
        return marker
    return label


def p1(*args):
    """Plot SAC seismograms in stacked subplots (p1 utility)."""
    args = list(args)
    limits = None
    if len(args) > 1 and _is_limits(args[-1]):
        limits = np.asarray(args.pop(), dtype=float)

    sacs = args
    n = len(sacs)
    fig, axes = plt.subplots(n, 1, squeeze=False)
    axes = axes[:, 0]

    for i, sac in enumerate(sacs):
        if not isinstance(sac, SacFile):
            raise TypeError('p1 expects SacFile objects')
        ax = axes[i]
        ax.plot(sac.t, sac.data)
        ax.grid(True)
        if limits is not None:
            ax.set_xlim(limits[0], limits[1])
        else:
            ax.autoscale(enable=True, tight=True)

        xmin, xmax = ax.get_xlim()
        ymin, ymax = ax.get_ylim()
        xoff = 0.005 * (xmax - xmin)
        yoff = 0.01 * (ymax - ymin)

        for marker in ['O'] + [f'T{k}' for k in range(10)]:
            ot = sac.get(marker)
            if ot != -12345 and xmin <= ot <= xmax:
                ax.axvline(ot, color='r', linewidth=1)
                ax.text(ot + xoff, ymin + yoff, _marker_label(sac, marker),
                        color='r', fontsize=8, va='bottom')

        kstnm = sac.get('KSTNM').strip()
        kcmpnm = sac.get('KCMPNM').strip()
        if kcmpnm in ('', '-12345'):
            tname = kstnm
        else:
            tname = f'{kstnm}.{kcmpnm}'
        ax.text(xmin + xoff, ymax - yoff, tname, color=(0, 0.6, 0.9),
                fontsize=8, va='top')

        if i == n - 1:
            ax.set_xlabel('Time (sec)')

    plt.show()
    return fig
