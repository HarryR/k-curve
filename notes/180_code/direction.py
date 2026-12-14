"""Run python3 -Werror -m notes.180_code.direction from the project root."""
from hashlib import sha256
from importlib import import_module
from math import prod

from draft import K1Phase, chord_scale, principal_log, loop_residue


def tower():
    for p in (3,5,79,97):
        for h in range(1,9):
            n = p**h
            u = pow(2,624,n) if p > 5 else 1+p
            for k in (0,1,-1,1234,p**h+17):
                v = pow(u,k,n)
                assert principal_log(v,p,h) == k*principal_log(u,p,h) % n
                assert loop_residue(u,v,p,h) == (k % (n//p), n//p)
            assert loop_residue(1,1,p,h) == (0,1)
            if h >= 2:
                assert loop_residue(1+p*p,1+p,p,h) is None
                assert loop_residue(1+p*p,(1+p*p)**7,p,h) == (7 % (n//p**2),n//p**2)
    print('principal units through depth 8 passed')


def triangle():
    fixtures = import_module('notes.133_code.fixtures')
    phase = K1Phase('secp256k1')
    E,G,Q = phase.curve,phase.walk.start,fixtures.Q
    N,p = E.order,E.p
    states = []
    for msg,r,s in fixtures.SAMPLES:
        z = int.from_bytes(sha256(msg).digest(),'big')
        b,c = s*pow(r,-1,N) % N,z*pow(r,-1,N) % N
        U = E.add(Q,E.mul(c,G))
        R = E.mul(pow(b,-1,N),U)
        assert R[0] % N == r
        assert E.mul((N-s)*pow(r,-1,N) % N,E.mul(-1,R)) == U
        states.append((R,U,b,c,r,s))
    edges = list(zip(states,states[1:]+states[:1]))
    direct = []
    for (R,U,b,c,_,_), (S,V,d,e,_,_) in edges:
        assert E.add(U,E.mul((e-c)%N,G)) == V
        a = b*pow(d,-1,N) % N
        assert E.add(E.mul(a,R),E.mul((e-c)*pow(d,-1,N)%N,G)) == S
        direct.append(a)
    assert prod(direct) % N == 1
    for h in (1,2,4,8):
        n = p**h
        for factors in ([b for _,_,b,_,_,_ in states],
                        [s*pow(r,-1,n)%n for _,_,_,_,r,s in states]):
            ratios = [b*pow(d,-1,n)%n for b,d in zip(factors,factors[1:]+factors[:1])]
            assert prod(ratios)%n == 1
            if h == 1:
                assert prod(a*chord_scale(E,S,G)*pow(chord_scale(E,R,G),-1,p)
                            for a,((R,*_),(S,*_)) in zip(ratios,edges)) % p == 1
        # Choosing the least residue independently on each edge breaks closure upstairs.
        assert prod(direct)%n != 1
        assert principal_log(pow(prod(direct),p-1,n),p,h) != 0 or h == 1
    print('three public signatures, two consistent lifts and independent edge control passed')


if __name__ == '__main__':
    tower()
    triangle()
