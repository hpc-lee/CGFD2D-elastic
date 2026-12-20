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

# which variable to plot
varnm = 'Vx'
# which station to plot (start from index '1')
startid = 1
endid = 7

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
    recvprefix = _first_non_comment_line(par['in_source_file'])

    # first non-comment line is number of stations; remaining are station rows
    with open(par['in_station_file'], 'r') as f:
        rows = []
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            rows.append(s)
    if len(rows) < endid:
        raise ValueError(
            f'station file has only {len(rows) - 1} stations, need {endid}')

    nrec_plot = endid - startid + 1
    seismodata_list = []
    seismot_list = []
    for irec in range(startid, endid + 1):
        recvinfo = rows[irec].split()
        recvnm = recvinfo[0]
        sacnm = f"{output_dir}/{recvprefix}.{recvnm}.{varnm}.sac"
        sac = rsac(sacnm)
        y = sac.data.astype(float)
        t = sac.t
        seismodata_list.append(y / np.max(np.abs(y)))
        seismot_list.append(t)

    seismodata = np.column_stack(seismodata_list)
    seismot = np.column_stack(seismot_list)

    for iplot, irec in enumerate(range(startid, endid + 1)):
        fig = plt.figure(iplot + 1)
        fig.patch.set_facecolor('white')
        plt.plot(seismot[:, iplot], seismodata[:, iplot], 'b', linewidth=1.0)
        plt.xlabel('Time (s)')
        plt.ylabel('Amplitude')
        plt.title(f'{varnm} recv No.{irec} interpreter yes')
        if flag_print:
            fig.set_size_inches(800 / 72, 400 / 72)
            plt.savefig(f'{varnm}_rec_no{irec}.png', dpi=100)

    savemat('seismodata1.mat', {'seismodata1': seismodata})
    savemat('seismot1.mat', {'seismot1': seismot})
    plt.show()


if __name__ == '__main__':
    main()
