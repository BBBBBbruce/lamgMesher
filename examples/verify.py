"""Offline package smoke test. Run this file under share/lamgMesher/examples.

The default is CPU only. Pass --gpu for both GPU paths on a supported device.
The native check uses only Python's standard library. --numpy adds the binding.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys


def invoke(cmd):
    return subprocess.run([str(x) for x in cmd], check=True, capture_output=True, timeout=120)


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def read_mesh(payload):
    text = iter(payload.decode('ascii').splitlines())
    require(next(text) == 'MeshVersionFormatted 2', 'invalid mesh header')
    require(next(text) == 'Dimension 3' and next(text) == 'Vertices', 'expected 3D coordinates')
    vertices = [tuple(map(float, next(text).split()[:3])) for _ in range(int(next(text)))]
    require(all(len(v) == 3 and all(map(math.isfinite, v)) for v in vertices), 'non-finite coordinates')
    require(next(text) == 'Triangles', 'missing triangles')
    tri = [tuple(int(n)-1 for n in next(text).split()[:3]) for _ in range(int(next(text)))]
    require(next(text) == 'Tetrahedra', 'missing tetrahedra')
    tet = [tuple(int(n)-1 for n in next(text).split()[:4]) for _ in range(int(next(text)))]
    require(next(text) == 'End' and not list(text), 'invalid trailer')
    return vertices, tri, tet


def det(a, b, c, d):
    x, y, z = [[u-v for u, v in zip(p, a)] for p in (b, c, d)]
    return (x[0]*(y[1]*z[2]-y[2]*z[1]) + x[1]*(y[2]*z[0]-y[0]*z[2])
            + x[2]*(y[0]*z[1]-y[1]*z[0]))


def geometry(verts, shell, cells):
    from link import link
    b, t, points, source, _ = link()
    require(verts[:len(b)] == b and shell == t, 'prescribed boundary changed')
    faces = {}
    volume = []
    for cell in cells:
        require(len(set(cell)) == 4 and 0 <= min(cell) and max(cell) < len(verts), 'invalid cell')
        volume.append(det(*(verts[j] for j in cell)))
        for skip in range(4):
            key = tuple(sorted(cell[:skip] + cell[skip+1:]))
            faces[key] = faces.get(key, 0) + 1
    seed_volume = math.fsum(det(*(points[j] for j in cell)) for cell in source)
    require(min(volume) > 0 and abs(math.fsum(volume) / seed_volume - 1) < 1e-9,
            'invalid tet orientation or volume drift')
    require(max(faces.values()) <= 2 and {s for s,v in faces.items() if v == 1} ==
            {tuple(sorted(s)) for s in t}, 'surface or interior face mismatch')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gpu', action='store_true')
    parser.add_argument('--numpy', action='store_true')
    parser.add_argument('--threads', type=int, default=4)
    args = parser.parse_args()
    example = Path(__file__).resolve().parent
    share = example.parent
    root = share.parent.parent
    tool = root / 'bin/lamg-mesh'
    version = (share / 'VERSION').read_text().strip()
    info = json.loads(invoke([tool, '--features']).stdout)
    require(invoke([tool, '--version']).stdout.decode().strip() == 'lamgMesher v'+version, 'version mismatch')
    require(info['version'] == version and info['abi'] == 1, 'feature mismatch')
    require(1 <= args.threads <= 128, 'threads must be in 1..128')
    modes = ['cpu']
    if args.gpu:
        require(info['cuda_built'], 'choose a CUDA package to run --gpu')
        modes.extend(['cuda', 'cuda-place'])
    threads = args.threads if info['openmp'] else 1
    if args.numpy:
        sys.path.insert(0, str(share))
        from lamg_mesh import Library, __version__
        from link import link
        require(__version__ == version, 'Python binding version mismatch')
        paths = [root / d / 'liblamg.so' for d in ('lib', 'lib64')]
        lib = Library(next(p for p in paths if p.is_file()))
        require(lib.has_cuda == info['cuda_built'], 'mixed libraries')
    expected = None
    for mode in modes:
        r = invoke([tool, mode, example/'link.lmg', 2000000, 64, threads, '--delaunay'])
        stats = json.loads(r.stderr)
        require(stats['stop'] in ('guard_limited','interior_satisfied'), 'budget exceeded')
        check = stats['delaunay']
        require(0 <= check['after_violations'] < check['before_violations'], 'no empty-sphere improvement')
        x, t, c = read_mesh(r.stdout)
        require(2*check['after_interior'] + len(t) == 4*len(c), 'wrong interior face count')
        require(stats['cells'] == len(c) and stats['nodes'] == len(x), 'statistics disagree')
        if expected is None:
            geometry(x, t, c)
            expected = r.stdout
        require(r.stdout == expected, 'inconsistent output across backends')
        if args.numpy:
            pts, tet, inf = lib.generate(*link(), threads=threads, delaunay=True,
                  backend='cpu' if mode == 'cpu' else 'cuda', device_placement=mode == 'cuda-place')
            require([tuple(a) for a in pts.tolist()] == x and [tuple(a) for a in tet.tolist()] == c,
                    'NumPy and CLI outputs disagree')
            require(inf['delaunay'] == check, 'different Delaunay counts')
            require(inf['stop'] == stats['stop'], 'different stop conditions')
        print(mode, len(c), 'tetrahedra,', stats['stop'], hashlib.sha256(expected).hexdigest())
    print('lamgMesher v'+version, 'verification passed')


if __name__ == '__main__':
    try:
        main()
    except subprocess.CalledProcessError as error:
        sys.exit(error.stderr.decode(errors='replace') or str(error))
