"""Exact weighted arithmetic for the E_3 shared-frame fixtures."""
from draft.eisenstein import ZERO, eis_gcd


def primitive(a, d, c):
    # The reduced x and y denominators have local orders 2k and 3k.
    cx = c**2 / eis_gcd(a, c**2)
    cy = c**3 / eis_gcd(d, c**3)
    new_c = cy / cx
    scale = c / new_c
    out = a / scale**2, d / scale**3, new_c
    assert out[1]**2 == out[0]**3 + 3*out[2]**6
    assert eis_gcd(out[0], out[2]).norm() == 1
    return out


def raw_add(p, q):
    if p is None or q is None:
        return q if p is None else p
    a, d, c = p
    b, e, f = q
    u = b*c**2 - a*f**2
    v = e*c**3 - d*f**3
    if u == ZERO:
        if v != ZERO or d == ZERO:
            return None
        return a**4-24*a*c**6, a**6+60*a**3*c**6-72*c**12, 2*d*c
    new_c = c*f*u
    new_a = v**2 - u**2*(a*f**2 + b*c**2)
    new_d = v*(a*f**2*u**2-new_a) - d*f**3*u**3
    return new_a, new_d, new_c


def add(p, q):
    result = raw_add(p, q)
    return None if result is None else primitive(*result)


def neg(q):
    return (q[0], -q[1], q[2]) if q is not None else None
