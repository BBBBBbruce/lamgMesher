"""Optional NumPy binding for lamgMesher. Build liblamg with LAMG_C_API=ON.

    lib = Library("build/liblamg.so")
    points, tets, stats = lib.generate(boundary, triangles, seed, cells, h, threads=12)

Each input row contains one vertex or cell. Indices start at zero. The returned
coordinates and tetrahedra are independent, writable NumPy arrays.
"""
import ctypes as C
from pathlib import Path
from operator import index

import numpy as np

__version__ = "0.5.3"

_I, _P = C.c_int32, C.c_void_p
_STOPS = ("interior_satisfied", "guard_limited", "round_limit", "cell_limit")


def _fields(ctype, names):
    return [(k, ctype) for k in names.split()]


class _Options(C.Structure):
    _fields_ = (_fields(_I, "backend threads sweeps max_cells max_rounds exchanges polish device_placement")
                + _fields(C.c_double, "max_ratio min_spacing quality short_ratio"))


class _Delaunay(C.Structure):
    _fields_ = _fields(_I, "before_interior before_violations before_ties before_exact_tests "
                           "after_interior after_violations after_ties after_exact_tests "
                           "flips23 flips32 passes geometry_rejects shape_rejects size_rejects "
                           "conflict_rejects cap_rejects")


class _Stats(C.Structure):
    _fields_ = (_fields(_I, "vertices cells base rounds splits long_boundary long_interior stop "
                            "refine_threads host_threads moves before_finish contractions exchanges placed_on_device midpoint_levels")
                + _fields(C.c_int64, "scanned dense") + _fields(C.c_double, "min_quality volume_drift"))


def _integer(x):
    x = index(x)
    if not -(2**31) <= x < 2**31:
        raise OverflowError("expected a signed 32-bit integer")
    return x


def _array(a, columns=None, indices=False):
    a = np.asarray(a)
    shape = (columns,) if columns else ()
    if a.ndim != len(shape) + 1 or a.shape[1:] != shape or not 0 < len(a) <= 50_000_000:
        raise ValueError(f"expected a nonempty array of shape (n, {columns or ''})")
    if indices:
        if a.dtype.kind not in "iu":
            raise TypeError("cell and triangle indices must be integers")
        if a.min() < 0 or a.max() > 2**31 - 1:
            raise ValueError("expected nonnegative signed 32-bit indices")
        return np.ascontiguousarray(a, dtype=np.int32)
    if a.dtype.kind not in "fiu":
        raise TypeError("expected real coordinates or lengths")
    return np.ascontiguousarray(a, dtype=np.float64)


def _checked(dll, ptr):
    if not ptr:
        raise ValueError(dll.lm_error().decode(errors="replace"))
    return ptr


class _Owner:
    def __init__(self, dll, ptr, release):
        self.dll = dll
        self.ptr = _checked(dll, ptr)
        self.release = release

    def __del__(self):
        if getattr(self, "ptr", None):
            self.release(self.ptr)


class _Handle:
    def __init__(self, dll, ptr, release):
        self._owner = _Owner(dll, ptr, release)

    def _get(self):
        owner = self._owner
        if owner is None:
            raise ValueError("closed lamgMesher handle")
        return owner

    def close(self):
        self._owner = None

    def __enter__(self):
        self._get()
        return self

    def __exit__(self, *args):
        self.close()


class PreparedSeed(_Handle):
    def bind(self, boundary, triangles, *, max_cells=2_000_000):
        """Bind a compatible outward surface. Plans remain valid after the seed closes."""
        obj = self._get()
        dll = obj.dll
        b, t = _array(boundary, 3), _array(triangles, 3, True)
        ptr = dll.lm_bind(obj.ptr, len(b), b.ctypes.data, len(t), t.ctypes.data, _integer(max_cells))
        return Plan(dll, ptr, dll.lm_free_plan)


class Plan(_Handle):
    def adapt(self, h, *, backend="cpu", delaunay=False, **options):
        """Adapt from the bound seed using one positive target edge length per seed vertex."""
        obj = self._get()
        dll = obj.dll
        if backend not in ("cpu", "cuda"):
            raise ValueError("backend must be cpu or cuda")
        opts = dll.lm_defaults()
        opts.backend = int(backend == "cuda")
        fields = dict(_Options._fields_)
        for k, v in options.items():
            if k not in fields:
                raise TypeError(f"unknown option {k!r}")
            if k in ("polish", "device_placement") and _integer(v) not in (0, 1):
                raise ValueError(f"{k} must be boolean")
            setattr(opts, k, _integer(v) if fields[k] is _I else float(v))
        h = _array(h)
        if _integer(delaunay) not in (0, 1):
            raise ValueError("delaunay must be boolean")
        args = (obj.ptr, len(h), h.ctypes.data, C.byref(opts))
        if delaunay:
            if not hasattr(dll, "lm_adapt_delaunay"):
                raise RuntimeError("This liblamg has no Delaunay extension")
            report = _Delaunay()
            out = _checked(dll, dll.lm_adapt_delaunay(*args, C.byref(report)))
        else:
            out = _checked(dll, dll.lm_adapt(*args))
        try:
            s = dll.lm_info(out).contents
            info = {k: getattr(s, k) for k, _ in s._fields_}
            if delaunay:
                info["delaunay"] = {k: getattr(report, k) for k, _ in report._fields_}
            info["code"] = s.stop
            info["stop"] = _STOPS[s.stop]
            info["placed_on_device"] = bool(s.placed_on_device)
            pts = np.ctypeslib.as_array((C.c_double * (4*s.vertices)).from_address(dll.lm_xyzh(out)))
            cells = np.ctypeslib.as_array((_I * (4*s.cells)).from_address(dll.lm_tets(out)))
            return pts.reshape(-1, 4)[:, :3].copy(), cells.reshape(-1, 4).copy(), info
        finally:
            dll.lm_free_mesh(out)


class Library:
    def __init__(self, path):
        dll = C.CDLL(str(Path(path).expanduser().resolve()))

        def bind(name, result, *args):
            fn = getattr(dll, "lm_" + name)
            fn.argtypes, fn.restype = args, result

        bind("abi_version", _I)
        if dll.lm_abi_version() != 1:
            raise RuntimeError("unsupported liblamg ABI")
        bind("error", C.c_char_p)
        bind("has_cuda", _I)
        bind("defaults", _Options)
        bind("prepare", _P, _I, _P, _I, _P, _I)
        if hasattr(dll, "lm_prepare_threads"):
            bind("prepare_threads", _P, _I, _P, _I, _P, _I, _I)
        bind("bind", _P, _P, _I, _P, _I, _P, _I)
        bind("adapt", _P, _P, _I, _P, C.POINTER(_Options))
        if hasattr(dll, "lm_adapt_delaunay"):
            bind("adapt_delaunay", _P, _P, _I, _P, C.POINTER(_Options), C.POINTER(_Delaunay))
        bind("info", C.POINTER(_Stats), _P)
        for name in ("xyzh", "tets"):
            bind(name, _P, _P)
        for name in ("seed", "plan", "mesh"):
            bind("free_" + name, None, _P)
        self.has_cuda = bool(dll.lm_has_cuda())
        self._dll = dll

    def prepare(self, points, cells, *, max_cells=2_000_000, threads=1):
        """Copy and check a conforming tetrahedral seed once."""
        p, c = _array(points, 3), _array(cells, 4, True)
        args = (len(p), p.ctypes.data, len(c), c.ctypes.data, _integer(max_cells))
        workers = _integer(threads)
        if workers < 1 or workers > 128:
            raise ValueError("invalid preparation team")
        if workers > 1 and hasattr(self._dll, "lm_prepare_threads"):
            ptr = self._dll.lm_prepare_threads(*args, workers)
        else:
            ptr = self._dll.lm_prepare(*args)
        return PreparedSeed(self._dll, ptr, self._dll.lm_free_seed)

    def generate(self, boundary, triangles, points, cells, h, **options):
        """Prepare, bind, adapt and release in one call."""
        limit = options.get("max_cells", 2_000_000)
        with self.prepare(points, cells, max_cells=limit, threads=options.get("threads", 1)) as seed:
            with seed.bind(boundary, triangles, max_cells=limit) as plan:
                return plan.adapt(h, **options)


def main():
    """Adapt one of the project's b,t,p,c,h requests without any project imports."""
    import argparse
    import json
    import sys

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=f"lamgMesher v{__version__}")
    parser.add_argument("request", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=12)
    parser.add_argument("--backend", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--device-placement", action="store_true")
    parser.add_argument("--delaunay", action="store_true", help="Try guarded local Delaunay flips on the host")
    parser.add_argument("--max-cells", type=int, default=2_000_000)
    parser.add_argument("--max-rounds", type=int, default=64)
    args = parser.parse_args()
    if args.device_placement and args.backend != "cuda":
        parser.error("--device-placement requires --backend cuda")
    if args.output.exists():
        parser.error("output already exists")
    try:
        with np.load(args.request, allow_pickle=False) as z:
            b, t, p, c, h = (z[k] for k in "btpch")
        lib = Library(args.library)
        x, cells, stats = lib.generate(
            b, t, p, c, h, backend=args.backend, threads=args.threads,
            device_placement=args.device_placement, delaunay=args.delaunay,
            max_cells=args.max_cells, max_rounds=args.max_rounds)
        message = json.dumps(stats, allow_nan=False, sort_keys=True)
        with args.output.open("xb") as stream:
            np.savez(stream, x=x, c=cells, t=np.asarray(t, dtype=np.int32), stats=message)
        print(message)
        return 2 if stats["code"] in (2, 3) else 0
    except (ValueError, OSError, TypeError, RuntimeError, OverflowError, KeyError) as exc:
        print(f"lamgMesher: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
