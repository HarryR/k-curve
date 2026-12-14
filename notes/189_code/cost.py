"""Run python3 -Werror -m notes.189_code.cost for local forward-operation timings."""
from statistics import median
from timeit import repeat

from draft import ConicFrame, ConicMotion, Curve


def benchmark(count=256):
    E = Curve.named("secp256k1")
    G = E.generator().xy()
    p = E.p
    C = ConicMotion(ConicFrame(E,G))
    P = E.mul(17,G)

    def double(S):
        x,y,z = S
        y2 = y*y%p
        a,b = 4*x*y2%p, 3*x*x%p
        u = (b*b-2*a)%p
        return u,(b*(a-u)-8*y2*y2)%p,2*y*z%p

    def chord(S,h,v):
        x,y,z = S
        h2 = h*h%p
        h3 = h*h2%p
        w = x*h2%p
        u = (v*v-h3-2*w)%p
        return u,(v*(w-u)-y*h3)%p,h*z%p

    def tau(S):
        x,y,_ = S
        return chord(S,(E.beta-1)*x%p,-2*y%p)

    def translate(S):
        x,y,z = S
        zz = z*z%p
        h,v = (G[0]*zz-x)%p,(G[1]*zz%p*z-y)%p
        assert h  # Benchmark trajectory avoids exceptional additions.
        return chord(S,h,v)

    def lower(S):
        x,y,z = S
        inv = pow(z,-1,p)
        return x*inv*inv%p,y*inv*inv*inv%p

    def chain(state,step):
        for _ in range(count):
            state = step(state)
        return state

    print(count,'steps, median ms per chain, affine / Jacobian / conic')
    for name,affine,jac,conic in (
        ('double',lambda X:E.add(X,X),double,C.double),
        ('tau',E.tau,tau,C.tau),
        ('translate',lambda X:E.add(X,G),translate,C.translate)):
        # Endpoints include conversion to and from the internal representation.
        runs = (lambda:chain(P,affine),
                lambda:lower(chain((*P,1),jac)),
                lambda:C.point(chain(C.start(P),conic)))
        assert len({f() for f in runs}) == 1
        print(name,*(round(1000*median(repeat(f,number=1,repeat=11)),3) for f in runs))


if __name__ == '__main__':
    benchmark()
