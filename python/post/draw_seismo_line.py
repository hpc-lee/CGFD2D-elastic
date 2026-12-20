import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.io import savemat

project_root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project_root))

from common.utils import load_json_config
from saclab import rsac

# -------------------------- parameters input -------------------------- %
# file and path name
parfnm = '../project/test.json'
output_dir = '../project/output'

# which line to plot (start from index '1')
lineid = 1

# which receiver of the line to plot (start from index '0')
recid = 1

# which variable to plot
varnm = 'Vx'

# figure control parameters
flag_print = 0


def _first_non_comment_line(fname: str) -> str:
    with open(fname, 'r') as f:
        for line in f:
            s = line.rstrip('\r\n')
            if not s.strip() or s.startswith('#'):
                continue
            return s
    raise ValueError(f'no event name found in {fname}')


def main():
    par = load_json_config(parfnm)
    lineprefix = _first_non_comment_line(par['in_source_file'])

    line = par['receiver_line'][lineid - 1]
    linenm = line['name']
    nrec = int(line['grid_index_count'])

    seismodata = np.zeros((nrec, 0), dtype=float)
    seismot = np.zeros((nrec, 0), dtype=float)
    for irec in range(nrec):
        sacnm = f"{output_dir}/{lineprefix}.{linenm}.no{irec}.{varnm}.sac"
        sac = rsac(sacnm)
        y = sac.data.astype(float)
        t = sac.t
        data_row = y / np.max(y)
        if seismodata.shape[1] == 0:
            seismodata = np.zeros((nrec, len(t)), dtype=float)
            seismot = np.zeros((nrec, len(t)), dtype=float)
        seismodata[irec, :] = data_row
        seismot[irec, :] = t

    # plot receiver line
    scl = np.max(np.abs(seismodata))
    ytickincre = 10
    fig, ax = plt.subplots()
    fig.patch.set_facecolor('white')
    for irec in range(nrec):
        ax.plot(seismot[irec, :], seismodata[irec, :] + irec * (2 * scl), 'b')
    ax.set_xlabel('Time (s)')
    ax.set_ylabel('Receiver ID')
    ax.set_title(f'{varnm} at No.{lineid} Receiver Line ({linenm})')
    tick_idx = np.arange(0, nrec, ytickincre)
    ax.set_yticks(tick_idx * (2 * scl))
    ax.set_yticklabels([str(i + 1) for i in tick_idx])
    ax.set_ylim(-2 * (2 * scl), (nrec + 1) * (2 * scl))

    if flag_print:
        fig.set_size_inches(400 / 72, 1200 / 72)
        plt.savefig(f'{varnm}_line_no{lineid}.png', dpi=100)

    savemat('seismodata1.mat', {'seismodata1': seismodata})
    savemat('seismot1.mat', {'seismot1': seismot})
    plt.show()


if __name__ == '__main__':
    main()
