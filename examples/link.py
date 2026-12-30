"""Read the bundled link, optionally saving it as a new NumPy request file."""
from pathlib import Path


def link():
    with Path(__file__).with_name('link.lmg').open(encoding='ascii') as f:
        magic, *counts = next(f).split()
        if magic != 'LMG1':
            raise ValueError('expected an LMG1 file')
        nb, nt, np, nc = map(int, counts)

        def rows(n, cast):
            return [tuple(map(cast, next(f).split())) for _ in range(n)]

        b = rows(nb, float)
        t = rows(nt, int)
        ph = rows(np, float)
        c = rows(nc, int)
        return b, t, [v[:3] for v in ph], c, [v[3] for v in ph]


if __name__ == '__main__':
    import argparse
    import numpy as np

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    a = parser.parse_args()
    b, t, p, c, h = link()
    with a.output.open('xb') as out:
        np.savez(out, b=b, t=np.array(t, dtype='i4'), p=p, c=np.array(c, dtype='i4'), h=h)

