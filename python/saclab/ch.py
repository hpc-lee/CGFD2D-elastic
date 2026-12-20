from saclab.core import SacFile


def ch(sac: SacFile, *args) -> SacFile:
    """Change SAC header field(s): ch(sac, 'NAME', value, ...)."""
    if not isinstance(sac, SacFile):
        raise TypeError('Specified variable is not in SAC format ...')
    if len(args) <= 1 or len(args) % 2 != 0:
        raise ValueError('Not enough input arguments ...')
    out = sac.copy()
    for i in range(0, len(args), 2):
        out.set(args[i], args[i + 1])
    return out
