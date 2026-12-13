"""Orientation from three orbit readings and phase from a calibrated graph mode.
Run python3 -Werror -m notes.119_code.triangle
"""
from collections import Counter
from itertools import product

import numpy as np

from draft import Curve
from draft.eisenstein import ONE, UNITS, W


def obstruction():
    # Signs and the three rotations form the six unit group.
    counts = Counter(((a-c)*(b-1)-W*(a-b)*(c-1)).norm()
                     for a, b, c in product(UNITS, repeat=3)
                     if ONE not in (a, b, c) and a not in (b, c))
    assert sum(counts.values()) == 80
    assert sorted(counts) == [3, 7, 9, 12, 13, 19, 21, 27, 36, 37]
    print("Obstruction norms", sorted(counts))


def orbit(E, P):
    return None if P is None else pow(P[0], 3, E.p)


def turn(z, n):
    return int(np.rint(np.angle(z)*n/(2*np.pi))) % n


def measure(E, R, first):
    n = E.order
    points = [None, *E.all_points()]
    def key(P):
        return orbit(E, P)
    reps = {key(P): P for P in points}
    index = {c: i for i, c in enumerate(reps)}
    def row(P):
        return index[key(P)]
    def fingerprint(P, shifts):
        return tuple(key(E.add(P, Q)) for Q in shifts)
    def count(shifts):
        return len({fingerprint(P, shifts) for P in points})
    triangle = (None, R, E.phi(R))
    counts = [count([None]), count([None, R]), count([None, R, E.mul(-1, R)]), count(triangle)]
    assert counts == {97: [17, 87, 93, 97], 79: [14, 69, 75, 79]}[n]
    print(f"Order {n}, single / pair / line / triangle", counts)

    # Construct the quotient graph from the raw point coordinates only.
    rotations = [R, E.phi(R), E.phi(E.phi(R))]
    steps = rotations + [E.mul(-1, Q) for Q in rotations]
    A = np.zeros((len(reps), len(reps)), dtype=int)
    for i, P in enumerate(reps.values()):
        for Q in steps:
            A[i, row(E.add(P, Q))] += 1
    weights = np.bincount([row(P) for P in points])
    assert np.all(A.sum(axis=1) == 6)
    assert np.array_equal(weights[:, None]*A, weights*A.T)
    for P in points:
        neighbors = [row(E.add(P, Q)) for Q in steps]
        assert np.array_equal(A[row(P)], np.bincount(neighbors, minlength=len(reps)))
    # Symmetrize in the orbit-size inner product, then undo the rescaling.
    root = np.sqrt(weights)
    vals, vecs = np.linalg.eigh(root[:, None]*A/root[None, :])
    f = vecs[:, -2]/root
    f /= f[row(None)]
    lam = vals[-2]
    assert np.allclose(A@f, lam*f)
    assert len(set(f.round(10))) == len(reps)

    # Local controls, with additive offset and overall scale removed.
    def residual(y):
        y = np.asarray(y, float)
        y -= np.average(y, weights=weights)
        rms = lambda v: np.sqrt(np.average(v*v, weights=weights))
        return rms(A@y-lam*y)/rms(y)
    errors = [residual([0 if P is None else E.lift(P[j]).norm()
                        for P in reps.values()]) for j in (0, 1)]
    assert min(errors) > 1
    print(f"  eigenvalue {lam:.10f}, mode residual {residual(f.copy()):.2g}, "
          f"lift norm residuals {errors[0]:.5f}, {errors[1]:.5f}")

    # Orient the six waves with the marked step, rotations and signed axis.
    # No per-point labels enter the graph or the local linear system.
    u = np.array([1, E.glv_lambda(), E.glv_lambda()**2 % n])
    units = np.r_[u, -u]
    freq = first*units % n
    wave = lambda j: np.exp(2j*np.pi*(j % n)/n)
    assert np.isclose(wave(freq).sum(), lam)
    ring = [E.mul(4, Q) for Q in steps]
    matrix = wave(4*units[:, None]*freq)
    def signed(P):
        values = [f[row(E.add(P, Q))] for Q in ring]
        return np.linalg.solve(matrix, 6*np.array(values))[0]
    observed = {P: signed(P) for P in points}
    assert np.isclose(observed[None], 1)
    assert all(abs(observed[E.add(P, R)] - wave(first)*v) < 1e-10
               for P, v in observed.items())

    # Use known multiples only for independent validation.
    for k in range(n):
        P = E.mul(k, R)
        assert abs(observed[P]-wave(first*k)) < 1e-10
        assert abs(f[row(P)]-wave(freq*k).mean()) < 1e-10
    print(f"  condition number {np.linalg.cond(matrix):.3f}, {n} signed phases verified")
    return observed


if __name__ == "__main__":
    obstruction()
    source = measure(Curve.j0(79, 3), (50, 5), -11)
    target = measure(Curve.j0(97, 5), (1, 43), -10)
    P = (25, 67)
    assert turn(source[P], 97) == 40
    phases = {turn(x*y.conjugate(), 7663) for x in source.values() for y in target.values()}
    assert len(phases) == 7663
    for Q, expected in [((82, 92), -235), ((27, 26), 444)]:
        j = turn(source[P]*target[Q].conjugate(), 7663)
        assert j == expected % 7663
        print(P, Q, "relative phase", expected, "/ 7663")
