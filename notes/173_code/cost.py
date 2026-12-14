"""Variable-time Python timings of known scalars. Run python3 -m notes.173_code.cost."""
from random import Random
from statistics import median
from time import perf_counter_ns

from draft import AffineJet, Curve


def joint_glv(E, k, P, jet=None):
    """Joint binary scan with the toolkit decomposition. Includes table setup."""
    a, b = E.glv_reduce(k)
    add = E.add if jet is None else jet.add
    n = E.p if jet is None else jet.modulus
    Q = E.phi(P) if jet is None else (jet.teich(E.beta)*P[0] % n, P[1])
    if a < 0:
        P = P[0], -P[1] % n
    if b < 0:
        Q = Q[0], -Q[1] % n
    a, b = abs(a), abs(b)
    table = (None, P, Q, add(P,Q))
    result = None
    for i in reversed(range(max(a.bit_length(), b.bit_length()))):
        result = add(result, result)
        index = ((a >> i) & 1) + 2*((b >> i) & 1)
        if index:
            result = add(result, table[index])
    return result


def hensel(J, B, P, t):
    """Choose X=x+p*t, then lift y with one Newton step at fixed B."""
    p = J.curve.p
    x, y = P
    X = x+p*t
    return X, y+p*((X**3+B-y*y)//p * pow(2*y, -1, p) % p)


def bench(count=15):
    E = Curve.named('secp256k1')
    G = E.generator().xy()
    rng = Random(173)
    jets = [AffineJet(E, level=h) for h in (1,2)]
    J = jets[0]
    B = J.coefficient
    times = {}
    changed = [0,0]

    def measure(key, fn):
        start = perf_counter_ns()
        result = fn()
        if sample:
            times.setdefault(key, []).append((perf_counter_ns()-start)/1e6)
        return result

    for sample in range(count+1):
        k = rng.randrange(2**255, E.order)
        P = E.mul(rng.randrange(1, E.order), G)
        t = rng.randrange(1, E.p)
        target = measure('affine binary', lambda: E.mul(k,P))
        glv = measure('affine joint GLV', lambda: joint_glv(E,k,P))
        assert glv == target
        raw = measure('Hensel lift only', lambda: hensel(J,B,P,t))
        assert J.lower(raw) == P
        quick = measure('Hensel total', lambda: J.lower(J.multiple(k,hensel(J,B,P,t))))
        assert quick == target
        for jet in jets:
            label = f'p^{jet.level+1} '
            X = measure(label+'lift', lambda: jet.lift(P,t))
            Y = measure(label+'multiply', lambda: jet.multiple(k,X))
            result = measure(label+'lower', lambda: jet.lower(Y))
            assert result == target
            full = measure(label+'total', lambda: jet.lower(jet.multiple(k,jet.lift(P,t))))
            assert full == target
            # Base GLV decomposition preserves reduction, not arbitrary kernel digits.
            def lifted_glv():
                Z = joint_glv(E,k,jet.lift(P,t),jet)
                return Z,jet.lower(Z)
            Z, lowered = measure(label+'GLV total', lifted_glv)
            assert lowered == target
            if sample and Z != Y:
                changed[jet.level-1] += 1
            V = measure(label+'join', lambda: jet.join(P,t))
            joined = measure(label+'join total', lambda: jet.lower(jet.multiple(k,jet.join(P,t))))
            assert joined == target
            split = measure(label+'split GLV', lambda: (joint_glv(E,k,P), k*t % jet.kernel_order))
            assert jet.split(jet.multiple(k,V)) == split

    print('changed full lifts at p², p³:', changed)
    print('median ms, ratio to affine binary, ratio to GLV')
    for key, samples in times.items():
        m = median(samples)
        print(f'{key:22} {m:9.4f} {m/median(times["affine binary"]):7.3f} {m/median(times["affine joint GLV"]):7.3f}')


if __name__ == '__main__':
    bench()
