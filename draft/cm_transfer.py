"""Reversible six-unit transfer with a small branch tag. See note 202."""
from .motion import _point


def _root(E, a):
    """Smaller square root or None. E.b is a known nonsquare on these models."""
    p = E.p
    a %= p
    if not a:
        return 0
    if pow(a, (p-1)//2, p) != 1:
        return None
    odd, m = p-1, 0
    while odd % 2 == 0:
        odd //= 2
        m += 1
    c = pow(E.b, odd, p)
    t = pow(a, odd, p)
    x = pow(a, (odd+1)//2, p)
    while t != 1:
        i, u = 0, t
        while u != 1:
            u = u*u % p
            i += 1
        h = pow(c, 1 << (m-i-1), p)
        x, c, m = x*h % p, h*h % p, i
        t = t*c % p
    return min(x, p-x)


def _orbit(E, x):
    return sorted((x, x*E.beta % E.p, x*E.beta**2 % E.p))


class CMTransfer:
    """Given a CompanionPair, encode either direction in the cover's CM convention."""

    def __init__(self, pair, reverse=False, *, placement=(1, 0)):
        self.source, self.target = ((pair.companion, pair.curve) if reverse else
                                    (pair.curve, pair.companion))
        E = self.target
        self.skip = _root(E, -1-E.b)
        self.size = (E.p-1)//2 - int(self.skip is not None)
        # Optional affine permutation of the zero-based source representative.
        # Keep the default placement identical to note 202.
        self.scale, self.shift = placement
        self.inverse_scale = pow(self.scale, -1, self.source.p)
        limit = (2*self.source.p)//3 if placement == (1, 0) else self.source.p
        self.tag_limit = 12*((limit+self.size-1)//self.size)

    def _place(self, t):
        """Three j=0 candidates. The third has two possible squared inputs."""
        E = self.target
        r, c, s = E.p, E.b+1, t*t % E.p
        j = 1+2*E.beta
        a = (E.beta-j*s*pow(c+s, -1, r)) % r
        for branch, x in enumerate((a, (-1-a) % r, (1-(c+s)**2*pow(3*s, -1, r)) % r)):
            y = _root(E, x**3+E.b)
            if y is not None:
                if branch == 2 and s > c*c*pow(s, -1, r) % r:
                    branch = 3
                return x, y, branch
        raise ArithmeticError("no square among three candidates")

    def _unplace(self, x, branch):
        E = self.target
        r, c = E.p, E.b+1
        if branch < 2:
            a = x if branch == 0 else -1-x
            u = (E.beta-a) % r
            den = (1+2*E.beta-u) % r
            if not den:
                raise ValueError("singular candidate")
            s = c*u*pow(den, -1, r) % r
        else:
            b = 2*c+3*(x-1)
            root = _root(E, b*b-4*c*c)
            if root is None:
                raise ValueError("invalid quadratic branch")
            s = sorted((v-b)*pow(2, -1, r) % r for v in (root, -root))[branch-2]
        t = _root(E, s)
        if not t or t == self.skip:
            raise ValueError("invalid parameter")
        return t

    def encode(self, point):
        """Return (companion point, tag). The tag is fixed under all six units."""
        E, F = self.source, self.target
        P = _point(E, point)
        if P is None:
            return None, 0
        x, y = P
        base = min(_orbit(E, x))
        i = next(k for k in range(3) if base*E.beta**k % E.p == x)
        index = (self.scale*(base-1)+self.shift) % E.p
        block, offset = divmod(index, self.size)
        t = offset+1
        if self.skip is not None and t >= self.skip:
            t += 1
        a, b, branch = self._place(t)
        rank = _orbit(F, a).index(a)
        Q = a*pow(F.beta, -i, F.p) % F.p, b if y < E.p-y else F.p-b
        return Q, 12*block + 4*rank + branch

    def decode(self, point, tag):
        """Invert on the image, rejecting noncanonical encodings."""
        E, F = self.source, self.target
        Q = _point(F, point)
        if Q is None and tag == 0:
            return None
        if Q is None or not 0 <= tag < self.tag_limit:
            raise ValueError("invalid transfer")
        x, y = Q
        block, sub = divmod(tag, 12)
        rank, branch = divmod(sub, 4)
        a = _orbit(F, x)[rank]
        i = next(k for k in range(3) if x*F.beta**k % F.p == a)
        t = self._unplace(a, branch)
        index = block*self.size + t - 1 - int(self.skip is not None and t > self.skip)
        base = 1 + (index-self.shift)*self.inverse_scale % E.p
        b = _root(E, base**3+E.b)
        if b is None:
            raise ValueError("no source point")
        P = base*pow(E.beta, i, E.p) % E.p, b if y < F.p-y else E.p-b
        if self.encode(P) != (Q, tag):
            raise ValueError("noncanonical transfer")
        return P

    def preimages(self, point):
        """Return (raw tag, source point) pairs in increasing tag order (note 203)."""
        Q = _point(self.target, point)
        if Q is None:
            return [(0, None)]
        valid = []
        for tag in range(self.tag_limit):
            try:
                P = self.decode(Q, tag)
            except ValueError:
                continue
            valid.append((tag, P))
        return valid

    def encode_compact(self, point):
        """Replace the raw tag by its rank among valid tags for this target."""
        Q, tag = self.encode(point)
        tags = [k for k, _ in self.preimages(Q)]
        return Q, tags.index(tag)

    def decode_compact(self, point, rank):
        """Invert encode_compact using the same placement and direction."""
        candidates = self.preimages(point)
        if not 0 <= rank < len(candidates):
            raise ValueError("invalid preimage rank")
        return candidates[rank][1]
