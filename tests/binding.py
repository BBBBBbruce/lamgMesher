"""Run with python tests/binding.py build/liblamg.so [threads] [cuda]."""
import concurrent.futures
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lamg_mesh import Library


def rejects(fn, kind=ValueError):
    try:
        fn()
    except kind:
        return
    raise AssertionError("invalid input was accepted")


def same(a, b):
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    for k in a[2]:
        if k not in ("placed_on_device", "refine_threads", "host_threads"):
            assert a[2][k] == b[2][k], k


lib = Library(sys.argv[1])
threads = int(sys.argv[2]) if len(sys.argv) > 2 else 1
b = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
p = np.vstack((b, [.25, .25, .25]))
t = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
c = np.array([[4, 1, 2, 3], [0, 4, 2, 3], [0, 1, 4, 3], [0, 1, 2, 4]])
h = np.array([.28, .28, .28, .28, .24])
a = lib.generate(b, t, p, c, h)
assert a[0].flags.owndata and a[1].flags.owndata
assert a[2]["cells"] > 4 and a[2]["vertices"] == len(a[0]) and a[2]["splits"] > 0
with lib.prepare(p, c) as seed:
    plan = seed.bind(b, t)
    new = seed.bind(np.vstack((b, [.5, 0., 0.])),
                    [*t[:2], [0, 4, 3], [4, 1, 3], [0, 2, 4], [4, 2, 1]])
seed.close()
rejects(lambda: seed.bind(b, t))
with new:
    assert new.adapt(h)[2]["base"] > 4
with plan:
    same(a, plan.adapt(h, threads=threads))
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        pairs = list(pool.map(plan.adapt, (h, h*8)))
    same(a, pairs[0])
    assert pairs[1][2]["stop"] == "interior_satisfied"
    if "cuda" in sys.argv:
        assert lib.has_cuda
        for use in (False, True):
            ret = plan.adapt(h, threads=threads, backend="cuda", device_placement=use)
            assert ret[2]["placed_on_device"] == use
            same(a, ret)
    elif not lib.has_cuda:
        rejects(lambda: plan.adapt(h, backend="cuda"))
    assert plan.adapt(h, max_rounds=0)[2]["stop"] == "round_limit"
    assert plan.adapt(h, max_cells=4)[2]["stop"] == "cell_limit"
    rejects(lambda: plan.adapt(h, backend="gpu"))
    rejects(lambda: plan.adapt(h, threads=2**32+1), OverflowError)
    rejects(lambda: plan.adapt(h, polish=2))
    rejects(lambda: plan.adapt(h, unknown=True), TypeError)
    rejects(lambda: plan.adapt(h[:4]))
    rejects(lambda: plan.adapt(h.reshape(-1, 1)))
    rejects(lambda: plan.adapt(h * np.nan))
    same(a, plan.adapt(h))
rejects(lambda: plan.adapt(h))
rejects(lambda: lib.prepare(p, np.abs(c - 4).astype(np.uint64) + 2**32))
rejects(lambda: lib.prepare(p, c.astype(float)), TypeError)
rejects(lambda: lib.generate(b, t, p, c, h, max_cells=3))
rejects(lambda: lib.prepare(p, c - 1))
same(a, lib.generate(np.asfortranarray(b), t, p, c, h))
print("Python ownership, input validation, option forwarding, thread and backend checks passed")

