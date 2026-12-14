"""Run python3 -Werror -m notes.156_code.transport."""
from draft import Eis, W, ExtensionCurve, K1Phase, SeededWalk
from draft.eisenstein import UNITS

TAU = 1-W


def red(z, n):
    return Eis(z.a % (1 << n), z.b % (1 << n))


def phase(z, n):
    """Recover i modulo 2**(n-2) from N(z) = +/-3**i mod 2**n."""
    if n < 3 or not z.norm() % 2:
        raise ValueError("use an odd-norm label at level >= 3")
    modulus = 1 << n
    norm = z.norm() % modulus
    i, trial, step = 0, 1, 3
    for k in range(3, n+1):
        m = 1 << k
        if trial % m not in (norm % m, -norm % m):
            i += 1 << (k-3)
            trial = trial*step % modulus
        step = step*step % modulus
    return i


def read_label(X, P, T, WT, n):
    """Recover the two coefficients of a supplied torsion point, low bits first."""
    steps = [None, T, WT, X.add(T, WT)]
    top = {X.mul(1 << (n-1), V): Eis(i % 2, i//2) for i, V in enumerate(steps)}
    assert len(top) == 4
    z = Eis(0)
    for j in range(n):
        digit = top[X.mul(1 << (n-1-j), P)]
        z += (1 << j)*digit
        V = steps[digit.a + 2*digit.b]
        P = X.add(P, X.mul(-1, V))
        steps = [X.add(A, A) for A in steps]
    assert P is None
    return z


def torsion_table(C, d):
    X = ExtensionCurve(C, d)
    T = next(iter(X.torsion(4)))
    assert X.mul(2, T) is not None and X.mul(4, T) is None
    WT = (X.F.embed(C.beta)*T[0], T[1])
    tab = {Eis(a,b): X.add(X.mul(a, T), X.mul(b, WT))
           for a in range(4) for b in range(4)}
    assert len(set(tab.values())) == 16
    for z, P in tab.items():
        assert read_label(X, P, T, WT, 2) == z
        assert X.frobenius(P) == tab[red(C.pi*z, 2)]
        assert X.add(P, P) == tab[red(2*z, 2)]
    return X, tab


def points():
    pair = SeededWalk(3).cover.pair
    E, F = pair.curve, pair.companion
    X, a = torsion_table(E, 6)
    Y, b = torsion_table(F, 3)
    lift = {P: b[red(z.conj(), 2)] for z, P in a.items()}
    for P in a.values():
        Q = lift[P]
        assert Y.frobenius(Q) == Y.add(Q, Y.mul(-1, lift[X.frobenius(P)]))
        assert lift[X.add(P, P)] == Y.add(Q, Q)
        for V in a.values():
            assert lift[X.add(P, V)] == Y.add(Q, lift[V])
    print('97/79: 16 actual torsion points per curve, 256 additions verified')


def modules(pi):
    other = (1-pi).conj()
    assert (pi.norm()-other.norm()) % 4 == 2
    for n in range(1, 65):
        m = 1 << n
        for z in (Eis(1), W, pi, other, Eis(m-1, m//2)):
            y = red(z.conj(), n)
            assert red(y.conj(), n) == red(z, n)
            assert red((pi*z).conj(), n) == red((1-other)*y, n)
            assert red((TAU*z).conj(), n) == red(TAU.conj()*y, n)
            assert red((2*z).conj(), n) == red(2*y, n)
            if n > 1:
                assert red(y, n-1) == red(red(z, n-1).conj(), n-1)
        # tau mod the six units has order 2^(n-1).
        if n >= 2:
            units = {red(u, n) for u in UNITS}
            half = red(pow(TAU, m//4, m), n)
            assert half not in units and red(half*half, n) in units
        if n >= 3:
            for k in (0, 1, 7, 29, m//8, m-1):
                z = pow(TAU, k, m)
                assert phase(z, n) == phase(z.conj(), n) == k % (m//4)
    print('module and phase checks through level 64')


def quotient(n):
    m = 1 << n
    units = [Eis(a,b) for a in range(m) for b in range(m) if a % 2 or b % 2]
    # Kernel of norm equals the image of z -> z / conjugate(z).
    kernel = {z for z in units if z.norm() % m == 1}
    ratios = {red(z*z*pow(z.norm(), -1, m), n) for z in units}
    assert kernel == ratios and len(kernel) == 3*m//2
    seen = set()
    for z in units:
        i = phase(z, n)
        seen.add(i)
        assert pow(3, i, m) in (z.norm() % m, -z.norm() % m)
    assert len(seen) == m//4
    print('modulus', m, 'units', len(units), 'norm kernel', len(kernel),
          'cyclic norm positions', len(seen))


def compare(E):
    q = E.order
    step = 1-E.glv_lambda()
    R = (q-1)//32
    shifts = {pow(step, i*R, q): i for i in range(32)}
    assert len(shifts) == 32
    for z, expected in [(TAU, (1,1)), (W, (0,0)), (Eis(6,3), (3,3)),
                        (Eis(3), (2,2)), (Eis(5), (15,22)), (Eis(7), (23,28))]:
        affine = shifts[pow(E.scalar_ev(z), R, q)]
        assert (affine, phase(z, 7)) == expected
        print(z, 'outer', affine, 'local', phase(z, 7))
    assert red(pow(TAU, 32, 64), 6) == W
    assert red(pow(TAU, 22, 64), 6) == red(5*W**2, 6)
    assert phase(E.pi, 7) == 4 and phase((1-E.pi).conj(), 7) == 16


if __name__ == '__main__':
    points()
    E = K1Phase('secp256k1').curve
    modules(E.pi)
    for depth in (6, 7):
        quotient(depth)
    compare(E)
