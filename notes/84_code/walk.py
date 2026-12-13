"""CSV trace of a fixed-Q orbit, including the intermediate tau frames.

Run from the repository root with python3 -m notes.84_code.walk
"""
import csv
import sys

from draft import ChordFrame, Curve
from draft.cell import J, TAU


def trace(start, steps):
    """Each row describes its own ordered endpoints, including the local anchor."""
    current = start
    yield row(0, "start", current)
    for n in range(1, steps + 1):
        middle = current.apply(TAU)
        yield row(n, "tau", middle)
        current = middle.apply(J)
        yield row(n, "J", current)


def row(n, step, f):
    state = f.state() if f.Q is not None else None
    data = dict(n=n, step=step, P=f.P or "O", Q=f.Q or "O", R=f.third or "O",
                line=(f.line.A, f.line.B, f.line.C), parameter=f.parameter,
                slope=state.slope if state else None, branch=state.branch if state else None)
    q = f.quaternion
    if q is not None:
        z = q.to_z12()
        gf = z.gauss_frame()
        m = f.profile.initial
        data.update(hamilton_doubled=(q.r2, q.i2, q.j2, q.k2), z12=z.c,
                    h_minus=m.minus, h_plus=m.plus, area=m.area, gram=f.profile.gram(),
                    eisenstein=f.frame.vector, word=f.frame.word, scale=f.frame.s,
                    gaussian=gf.vector, gaussian_word=gf.word, gaussian_scale=gf.s)
    return data


if __name__ == "__main__":
    curve = Curve.toy(79, 3)
    start = ChordFrame(curve, (22, 12), (25, 67))
    writer = csv.DictWriter(sys.stdout, fieldnames=row(0, "start", start), lineterminator="\n")
    writer.writeheader()
    writer.writerows(trace(start, curve.order))
