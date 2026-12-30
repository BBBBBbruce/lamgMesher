"""Adapt a connecting link twice. Run from a source or installed example directory."""
import argparse
from pathlib import Path
import sys

import numpy as np
from link import link

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from lamg_mesh import Library, __version__


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--cuda', action='store_true')
    args = parser.parse_args()
    lib = Library(args.library)
    b, t, p, c, h = link()
    h = np.array(h)
    opts = dict(threads=args.threads, backend='cuda' if args.cuda else 'cpu')
    with lib.prepare(p, c, threads=args.threads) as seed:
        plan = seed.bind(b, t)
    print(f'lamgMesher v{__version__}, {len(c)} seed tetrahedra')
    with plan:
        for scale in [1.25, 1.0]:
            x, tet, stats = plan.adapt(scale*h, delaunay=True, **opts)
            if not np.array_equal(x[:len(b)], b) or not np.isfinite(x).all():
                raise RuntimeError('Invalid coordinates or changed surface')
            if stats['code'] >= 2:
                raise RuntimeError(stats['stop'])
            print(f"{scale:.2f} h -> {len(x)} vertices, {len(tet)} tetrahedra, "
                  f"{stats['stop']}, {stats['long_interior']} long volume edges")
            r = stats["delaunay"]
            for stage in ("before", "after"):
                n = r[stage + "_interior"]
                v = r[stage + "_violations"]
                print(f"  {stage} flips, {v}/{n} interior faces violate the local test ({v/n:.2%})")


if __name__ == '__main__':
    main()
