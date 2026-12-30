"""Regenerate the synthetic unit cube and its local target edge length field."""
from itertools import permutations, product
from pathlib import Path
import argparse
import math


def cube(n=6):
    ids = {p: i for i, p in enumerate(product(range(n+1), repeat=3))}
    points = [tuple(x/n for x in p) for p in ids]
    # A conforming, oriented Freudenthal subdivision of the Cartesian cells.
    cells = []
    surface = {}
    for root in product(range(n), repeat=3):
        for order in permutations(range(3)):
            step = list(root)
            tet = [ids[root]]
            for axis in order:
                step[axis] += 1
                tet.append(ids[tuple(step)])
            if sum(a > b for j, a in enumerate(order) for b in order[j+1:]) % 2:
                tet[1], tet[2] = tet[2], tet[1]
            cells.append(tet)
            for face in [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]:
                ring = tuple(tet[i] for i in face)
                key = tuple(sorted(ring))
                if key in surface:
                    del surface[key]
                else:
                    surface[key] = ring
    boundary = sorted({v for face in surface for v in face})
    to_surface = {v: j for j, v in enumerate(boundary)}
    b = [points[i] for i in boundary]
    t = [tuple(to_surface[v] for v in face) for face in surface.values()]
    # Request smaller edges near an interior point, in the same units as xyz.
    h = [0.038 + 0.156*min(1.0, math.dist(p, (1/3, .5, .5))/.375)**2 for p in points]
    assert len(cells) == 6*n**3 and len(t) == 12*n**2
    return b, t, points, cells, h


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='New .lmg or .npz file')
    args = parser.parse_args()
    b, t, p, c, h = cube()
    if args.output.suffix == '.npz':
        import numpy as np
        with args.output.open('xb') as f:
            np.savez(f, b=b, t=np.asarray(t, 'i4'), p=p, c=np.asarray(c, 'i4'), h=h)
    elif args.output.suffix == '.lmg':
        with args.output.open('x', encoding='ascii', newline='\n') as f:
            print('LMG1', len(b), len(t), len(p), len(c), file=f)
            for row in b + t:
                print(*row, file=f)
            for xyz, target in zip(p, h):
                print(*xyz, target, file=f)
            for row in c:
                print(*row, file=f)
    else:
        parser.error('Use .lmg or .npz')


if __name__ == '__main__':
    main()
