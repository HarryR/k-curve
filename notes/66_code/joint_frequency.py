"""A phase-scrambled control for a joint CF/coordinate triangle statistic."""

import sys
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from sympy import isprime, sqrt_mod

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from draft import Curve, Frame
from draft.eis_canon import IDENTITY_FOLD, fold_step


Signal = NDArray[np.complex128]
OMEGA = np.exp(2j * np.pi / 3)
SURROGATES = 2047


def point_signals(curve: Curve) -> tuple[Signal, Signal, Signal, Signal]:
    """Enumerate a toy prime-order group and mark its cubic coordinate channel."""
    n = curve.order
    assert isprime(n)
    for x in range(curve.p):
        y = sqrt_mod((x**3 + curve.b) % curve.p, curve.p)
        if y is not None:
            base = x, min(y, -y % curve.p)
            break
    else:
        raise AssertionError("expected an affine generator")
    lam = curve.glv_lambda()
    assert curve.mul(lam, base) == curve.phi(base)
    angular = np.zeros(n, dtype=complex)
    signed_angular = np.zeros(n, dtype=complex)
    prefix = np.zeros(n, dtype=complex)
    signed_prefix = np.zeros(n, dtype=complex)
    point = base
    for k in range(1, n):
        assert point is not None
        x = curve.lift(point[0])
        if x.norm():
            angular[k] = (x.a + OMEGA * x.b) / np.sqrt(x.norm())
        y = curve.lift(point[1])
        if y.norm():
            signed_angular[k] = angular[k] * (y.a + OMEGA * y.b) / np.sqrt(y.norm())
        word = Frame.from_xy(curve, point).address()
        if len(word) > 1:
            A, _, _, _ = fold_step(IDENTITY_FOLD, word[0])
            prefix[k] = 1 - 2 * (A.a % 2)
            signed_prefix[k] = np.sign(A.a)
        point = curve.add(point, base)
    assert point is None
    indices = np.arange(n)
    def project(raw: Signal, parity: int) -> Signal:
        parity_part = (raw + parity * raw[-indices % n]) / 2
        return (parity_part + OMEGA.conjugate() * parity_part[lam * indices % n]
                + OMEGA * parity_part[lam * lam * indices % n]) / 3

    signals = project(prefix, 1), angular, project(signed_prefix, -1), signed_angular
    assert all(np.allclose(signal[lam * indices % n], OMEGA * signal) for signal in signals)
    return signals


def frequency_orbits(n: int, lam: int) -> NDArray[np.int64]:
    indices = np.arange(1, n)
    orbits = np.vstack([(sign * pow(lam, power, n) * indices) % n
                        for sign in (1, -1) for power in range(3)])
    return orbits[:, indices == orbits.min(axis=0)]


def phase_test(f: Signal, h: Signal, lam: int, rng: np.random.Generator) -> tuple[float, float]:
    """Test phase coherence conditional on the auto- and cross-spectra."""
    n = len(f)
    terms = (np.fft.fft(f) / n)**2 * (np.fft.fft(h) / n).conjugate()
    terms[0] = 0
    if n <= 211:
        indices = np.arange(n)
        direct = np.mean(f[:, None] * f[None, :] * h[(indices[:, None] + indices) % n].conjugate())
        assert np.allclose(terms.sum(), direct)

    # Use one phase per sextic orbit, shared by the two signals.
    # The same control preserves every coefficient of their cross-spectrum.
    sums = terms[frequency_orbits(n, lam)].sum(axis=0)
    observed = abs(terms.sum())
    tail = 0
    for start in range(0, SURROGATES, 32):
        size = min(32, SURROGATES - start)
        phases = np.exp(2j * np.pi * rng.random((size, len(sums))))
        tail += int(np.count_nonzero(abs((phases * sums).sum(axis=1)) >= observed))
    return observed / np.abs(terms).sum(), (tail + 1) / (SURROGATES + 1)


def offset_test(f: Signal, g: Signal, h: Signal, lam: int, rng: np.random.Generator) -> tuple[float, float]:
    """Test the largest translated triangle moment against an all-offset null."""
    n = len(f)
    terms = (np.fft.fft(f) / n) * (np.fft.fft(g) / n) * (np.fft.fft(h) / n).conjugate()
    profile = np.fft.fft(terms)
    indices = np.arange(n)
    assert np.allclose(profile[-indices % n], -profile)
    assert np.allclose(profile[lam * indices % n], profile)
    if n <= 211:
        offset = (indices[:, None] + indices + 1) % n
        direct = np.mean(f[:, None] * g[None, :] * h[offset].conjugate())
        assert np.allclose(profile[1], direct)
    observed = np.abs(profile).max()
    if not np.abs(terms).sum():
        return 0.0, 1.0
    orbits = frequency_orbits(n, lam)
    tail, trials = 0, 511
    for start in range(0, trials, 32):
        size = min(32, trials - start)
        phases = np.exp(2j * np.pi * rng.random((size, orbits.shape[1])))
        scrambled = np.zeros((size, n), dtype=complex)
        scrambled[:, orbits] = phases[:, None, :] * terms[orbits][None, :, :]
        maxima = np.abs(np.fft.fft(scrambled, axis=1)).max(axis=1)
        tail += int(np.count_nonzero(maxima >= observed))
    return observed / np.abs(terms).sum(), (tail + 1) / (trials + 1)


def main() -> None:
    rng = np.random.default_rng(62)
    print("curve, group order, triangle coherence / phase-null upper tail")
    for p, b in ((103, 21), (199, 3), (1009, 11), (4003, 2), (16069, 2)):
        curve = Curve.toy(p, b)
        prefix, angular, signed_prefix, signed_angular = point_signals(curve)
        h = angular**2
        residual = prefix - angular * np.vdot(angular, prefix) / np.vdot(angular, angular)
        print(f"F_{p}, b={b}, n={curve.order}")
        for name, signal in (("CF first prefix", prefix), ("angular", angular), ("CF residual", residual)):
            coherence, tail = phase_test(signal, h, curve.glv_lambda(), rng)
            print(f"  {name:15} {coherence:.5f} / {tail:.5f}")
        for name, left, right in (("CF odd offsets", prefix, signed_prefix),
                                  ("angular offsets", angular, signed_angular)):
            coherence, tail = offset_test(left, right, h, curve.glv_lambda(), rng)
            print(f"  {name:15} {coherence:.5f} / {tail:.5f}")


if __name__ == "__main__":
    main()
