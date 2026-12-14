"""Finite precision principal-unit coordinates for odd primes (note 180)."""


def principal_log(unit, p, depth):
    """log(unit) modulo p**depth for unit congruent to 1 modulo odd prime p."""
    if depth < 1 or p < 3 or p % 2 == 0 or unit % p != 1:
        raise ValueError("expected positive depth, odd prime and principal unit")
    n = p**depth
    x = (unit-1) % n
    if not x:
        return 0
    result = 0
    # j - v_p(j) >= j/2. Strip p from denominators before inversion.
    for j in range(1, 2*depth):
        d = j
        while d % p == 0:
            d //= p
        scale = j//d
        term = pow(x,j,n*scale)//scale * pow(d,-1,n)
        result += term if j % 2 else -term
    return result % n


def loop_residue(block, observed, p, depth):
    """Return (count, modulus) or None if the retained ratio is incompatible."""
    a = principal_log(block,p,depth)
    b = principal_log(observed,p,depth)
    n = p**depth
    if not a:
        return None if b else (0,1)
    while a % p == 0:
        if b % p:
            return None
        a, b, n = a//p, b//p, n//p
    return b*pow(a,-1,n) % n, n
