import numpy as np

from saclab.core import SacFile
from saclab.ch import ch
from saclab.lh import lh


def marktimes(infile: SacFile, model: str, phases, varargin2=0):
    """Place travel times of phases into SAC header using TTBox.

    The original MATLAB utility depends on external TTBox functions/data
    (mkreadnd, mkttime and *.nd velocity models) which are not part of this
    repository.  Provide a `ttbox` Python module with compatible
    `mkreadnd`/`mkttime` if this function is needed.
    """
    if not isinstance(infile, SacFile):
        raise TypeError('Specified variable is not in SAC format')
    try:
        import ttbox  # noqa: F401
    except ImportError as exc:
        raise RuntimeError(
            'marktimes requires the external TTBox package/data '
            '(mkreadnd, mkttime, prem/iasp91/ak135/jb .nd models), '
            'which is not included in CGFD2D-elastic') from exc

    dist, depth, o = lh(infile, 'GCARC', 'EVDP', 'O')
    model_l = model.lower()
    if model_l not in ('prem', 'iasp91', 'ak135', 'jb'):
        raise ValueError('Requested model is not supported')
    mod = ttbox.mkreadnd(model_l)

    outfile = infile.copy()
    if isinstance(phases, str):
        phases = [phases]
    times = [float(ttbox.mkttime(p, dist, depth, mod)[0]) for p in phases]
    ttime = [tt + o for tt in times]
    if isinstance(varargin2, int) and varargin2 == 0:
        targets = list(range(len(phases)))
    else:
        targets = list(np.atleast_1d(varargin2))
    for i, phase in enumerate(phases):
        k = targets[i]
        outfile = ch(outfile, f'T{k}', ttime[i], f'KT{k}', phase)
    return outfile
