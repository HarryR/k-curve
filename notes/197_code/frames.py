"""Run python3 -Werror -m notes.197_code.frames [--write] to verify [and refresh viewer]."""
import json
from pathlib import Path
import sys

from draft import EisensteinCover, SeededWalk, tangent_coordinates

I = (1,0,0,1)


def analyze(E, G):
    p = E.p
    rho = -E.beta**2 % p

    def mul(A, B):
        a,b,c,d = A
        e,f,g,h = B
        return tuple(x%p for x in (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))

    def inv(A):
        a,b,c,d = A
        k = pow(a*d-b*c, -1, p)
        return tuple(x*k%p for x in (d,-b,-c,a))

    def power(A, n):
        R = I
        for _ in range(n):
            R = mul(A,R)
        return R

    def orbit(P):
        row = []
        for _ in range(6):
            row.append(P)
            P = E.mul(-1,E.phi(E.phi(P)))
        return row

    def frame(P):
        a,c = tangent_coordinates(E,P)
        b,d = tangent_coordinates(E,E.add(P,P))
        return a,b,c,d

    def walk(P):
        path = [P]
        Q = E.add(P,P)
        while Q != P:
            path.append(Q)
            Q = E.add(Q,Q)
        return path

    path = walk(G)
    n = next(i for i in range(1,len(path)+1) if path[i%len(path)] in orbit(G))
    shift = orbit(G).index(path[n%len(path)])
    h = pow(rho,shift,p)
    target = (h,0,0,h)
    scalars = [x for x in range(p) if pow(x,n,p) == h]
    # Every nonscalar 2x2 matrix is similar to a companion matrix.
    roots = [(0,-d%p,1,t) for t in range(p) for d in range(1,p)
             if pow(d,n,p) == h*h%p and power((0,-d%p,1,t),n) == target]
    A = roots[0] if roots else (scalars[0],0,0,scalars[0])
    order = next(k for k in range(1,len(path)+1) if power(A,k) == I)
    frames = {}
    remaining = {E.mul(k,G) for k in range(1,E.order)}
    cycles = 0
    while remaining:
        start = G if G in remaining else min(remaining)
        cycles += 1
        P = start
        for i in range(n):
            for Q in orbit(P):
                remaining.remove(Q)
                if E.order != 7:
                    frames[Q] = mul(power(A,i),inv(frame(P)))
            P = E.add(P,P)
        assert P == orbit(start)[shift]
    local = set()
    for P in frames:
        Q = E.add(P,P)
        L = mul(frame(Q),inv(frame(P)))
        local.add(L)
        assert mul(frames[Q], L) == mul(A, frames[P])
        assert frames[P] == frames[orbit(P)[1]]
        assert mul(frames[P], frame(orbit(P)[1])) == mul((rho,0,0,rho), mul(frames[P],frame(P)))
        product = I
        for _ in range(n):
            Q = E.add(P,P)
            product = mul(mul(frame(Q),inv(frame(P))), product)
            P = Q
        assert product == target
    print(p, 'cycles',cycles,'lap',n,'rotation',shift,'h',h,'scalar roots',scalars,
          'nonscalar classes',len(roots),'A',A,'order',order,'local matrices',len(local))
    return dict(p=p, q=E.order, lap=n, shift=shift, h=h, A=A, order=order,
                points=path, vectors=[tangent_coordinates(E,P) for P in path])


if __name__ == '__main__':
    for C in (EisensteinCover.from_primes(13,7), SeededWalk(3).cover):
        data = [analyze(E,G) for E,G in zip((C.pair.curve,C.pair.companion),C.marks)]
    # Note 197 viewer uses the last marked pair. Clock phase and CM
    # rotation have opposite signs under the shared one-third turn.
    for E, row in zip((C.pair.curve, C.pair.companion), data):
        pts, vec = row['points'], row['vectors']
        for t in range(624):
            a, b = t % len(pts), (t+208) % len(pts)
            assert pts[b] == E.phi(E.phi(pts[a]))
            assert vec[b] == tuple(x*E.beta**2 % E.p for x in vec[a])
    assert [t for t in range(624) if t == 13*t % 624 == 16*t % 624] == [0,208,416]
    # In the other curve's coordinate field, +1 is the scalar step.
    for E, G, row in zip((C.pair.curve, C.pair.companion), C.marks, data):
        row['multiples'] = [E.mul(i, G) for i in range(E.order)]
        assert len(set(row['multiples'])) == E.order
        for g, generator in enumerate(row['multiples'][1:], 1):
            for i in range(E.order):
                P = row['multiples'][i*g % E.order]
                assert E.add(P, generator) == row['multiples'][(i+1)*g % E.order]
    for filename, keys in [('nested.html', ('points','vectors','order','lap','shift','p','q','h','A')),
                           ('generator.html', ('p','q','multiples'))]:
        page = Path(__file__).with_name(filename)
        payload = [{k:v for k,v in row.items() if k in keys} for row in data]
        start, old, end = page.read_text().split('/*DATA*/')
        new = json.dumps(payload,separators=(',',':'))
        if '--write' in sys.argv:
            page.write_text('/*DATA*/'.join((start,new,end)))
        else:
            assert new == old, 'refresh viewer with --write'
