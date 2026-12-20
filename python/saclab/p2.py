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


def p2(*args, labels=None):
    """Plot SAC seismograms overlaid (p2 utility)."""
    args = list(args)
    limits = None
    if len(args) > 1 and _is_limits(args[-1]):
        limits = np.asarray(args.pop(), dtype=float)

    sacs = args
    fig, ax = plt.subplots()
    ax.grid(True)
    colors = plt.get_cmap('tab10').colors
    ymin, ymax = np.inf, -np.inf
    for i, sac in enumerate(sacs):
        if not isinstance(sac, SacFile):
            raise TypeError('p2 expects SacFile objects')
        c = colors[i % len(colors)]
        ax.plot(sac.t, sac.data, color=c)
    if limits is not None:
        ax.set_xlim(limits[0], limits[1])
    if labels is not None:
        ax.legend(labels)
    ax.set_xlabel('Time (sec)')
    plt.show()
    return fig
