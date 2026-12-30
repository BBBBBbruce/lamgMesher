"""Draw a section of the bundled connecting link and its Medit result.

Run from the example directory with Python 3.8 or newer. Only the standard library
is needed. This example uses the original piecewise linear size field, shared
between the two panels. The outlines show the actual cuts through tetrahedra.
"""
import argparse
from itertools import combinations
import math
from pathlib import Path
import sys

if (Path(__file__).resolve().parent / 'source' / 'examples').is_dir():
    sys.path.insert(0, str(Path(__file__).resolve().parent / 'source' / 'examples'))
from link import link
from verify import read_mesh, geometry

CUT = 0.517
SIZE = 9.9



def sections(x, cells, lengths=None):
    """Clip by z=CUT. Each intersection point belongs to an original mesh edge."""
    if any(z == CUT for _, _, z in x):
        raise ValueError('choose a cut that avoids vertices')
    area = 0.
    polygons = []
    segments = {}
    for tet in cells:
        hits = []
        for a, b in combinations(tet, 2):
            if (x[a][2] < CUT) == (x[b][2] < CUT):
                continue
            if a > b:
                a, b = b, a
            t = (CUT - x[a][2]) / (x[b][2] - x[a][2])
            u, v = (x[a][j] + (x[b][j]-x[a][j])*t for j in (0, 1))
            h = lengths[a] + (lengths[b]-lengths[a])*t if lengths else 0.
            hits.append(((u+16.)*SIZE, (16.-v)*SIZE, h, (a, b)))
        if not hits:
            continue
        if len(hits) not in (3, 4):
            raise ValueError('invalid tetrahedral section')
        cx, cy = [sum(p[i] for p in hits)/len(hits) for i in (0, 1)]
        hits.sort(key=lambda p: math.atan2(p[1]-cy, p[0]-cx))
        for p, q in zip(hits, hits[1:]+hits[:1]):
            area += .5*(p[0]*q[1]-p[1]*q[0])
            segments[tuple(sorted((p[3], q[3])))] = (p[:2], q[:2])
        polygons.append(hits)
    return polygons, segments, area


def xy(p):
    return f'{p[0]:.4f},{p[1]:.4f}'


def draw(output):
    _, _, p, c, h = link()
    x, tri, tet = read_mesh(output)
    geometry(x, tri, tet)
    seed, left, original = sections(p, c, h)
    _, right, actual = sections(x, tet)
    if abs(actual/original-1) > 1.e-9:
        raise ValueError('inconsistent section areas')
    lo, hi = min(h), max(h)
    colors = [(0, '#f49b36'), (.32, '#ffe292'), (.68, '#a3e2db'), (1, '#a5d4ed')]
    stops = ''.join(f'<stop offset="{z}" stop-color="{color}"/>' for z, color in colors)
    defs = [f'<linearGradient id="key">{stops}</linearGradient>']
    field = []
    for j, poly in enumerate(seed):
        # On the planar cut through a seed cell, h is affine. The gradient span
        # between the global low and high values encodes this function exactly.
        q, r, s = poly[:3]
        (a, b0, u), (d, e, v) = [tuple(m[k]-q[k] for k in range(3)) for m in (r, s)]
        det = a*e-b0*d
        dx, dy = (u*e-b0*v)/det, (a*v-u*d)/det
        norm = dx*dx+dy*dy
        if norm < 1.e-25:
            value = min(1., max(0., (q[2]-lo)/(hi-lo)))
            for (a0, col), (a1, col1) in zip(colors, colors[1:]):
                if a0 <= value <= a1:
                    f = (value-a0)/(a1-a0)
                    col0, col2 = bytes.fromhex(col[1:]), bytes.fromhex(col1[1:])
                    fill = '#' + bytes(round((1-f)*u+f*v) for u, v in zip(col0, col2)).hex()
                    break
        else:
            x0, y0 = q[0]+(lo-q[2])*dx/norm, q[1]+(lo-q[2])*dy/norm
            x1, y1 = q[0]+(hi-q[2])*dx/norm, q[1]+(hi-q[2])*dy/norm
            defs.append(f'<linearGradient id="gradient{j}" gradientUnits="userSpaceOnUse" '
                        f'x1="{x0:.7f}" y1="{y0:.7f}" x2="{x1:.7f}" y2="{y1:.7f}">{stops}</linearGradient>')
            fill = f'url(#gradient{j})'
        coords = ' '.join(map(xy, poly))
        field.append(f'<polygon points="{coords}" fill="{fill}" stroke="{fill}" stroke-width="0.9"/>')
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
             'viewBox="0 0 1120 888" width="1120" height="888" role="img" aria-labelledby="title desc">',
             '<title id="title">lamgMesher v0.5.3 | Connecting link</title>',
             f'<desc id="desc">Two cuts at z = {CUT} through the same part. '
             f'The {len(tri)} exterior triangles stay fixed. Orange indicates shorter target lengths.</desc>',
             '<defs>', *defs, '<g id="field">', *field, '</g></defs>',
             '<rect width="1120" height="888" fill="#f9fbfc"/>',
             '<g font-family="DejaVu Sans,Arial,sans-serif" fill="#153447">',
             '<text x="36" y="51" font-size="29" font-weight="700">Adaptive meshing of a connecting link</text>',
             '<text x="1080" y="49" font-size="18" text-anchor="end">lamgMesher   /   v0.5.3</text>',
             '<path d="M36 80H1080 M36 444H1080 M36 808H1080" stroke="#cbd9e0"/>']
    for off, label, count, lines, sub in [(104, 'Seed', len(c), left, 'Input geometry'),
                                        (468, 'Adapted', len(tet), right, 'Local flips enabled')]:
        path = ''.join(f'M{xy(a)}L{xy(b0)}' for a, b0 in lines.values())
        parts += [f'<g transform="translate(36,{off+102})">',
                  f'<text y="0" font-size="24" font-weight="700">{label}</text>',
                  f'<text y="32" font-size="16" fill="#476274">{sub}</text>',
                  f'<text y="88" font-size="30" font-weight="700">{count:,}</text>',
                  '<text y="112" font-size="16" fill="#476274">tetrahedra</text></g>',
                  f'<g transform="translate(264,{off})"><use xlink:href="#field"/>',
                  f'<path d="{path}" fill="none" stroke="#10334a" stroke-width="0.64" stroke-linecap="round"/></g>']
    parts += ['<text x="36" y="855" font-size="17" font-weight="700">Target edge length</text>',
              f'<text x="271" y="855" font-size="17" text-anchor="end">{lo:.2f}</text>',
              '<rect x="284" y="841" width="264" height="14" rx="3" fill="url(#key)"/>',
              f'<text x="561" y="855" font-size="17">{hi:.2f}</text>',
              f'<text x="1080" y="855" font-size="17" text-anchor="end">z = {CUT}    /    {len(tri):,} fixed surface triangles</text>',
              '</g></svg>']
    return '\n'.join(parts)+'\n'


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mesh', type=Path, help='Medit output of examples/link.lmg')
    ap.add_argument('output', type=Path, help='new SVG path')
    args = ap.parse_args()
    result = draw(args.mesh.read_bytes())
    with args.output.open('x', encoding='utf-8') as stream:
        stream.write(result)
