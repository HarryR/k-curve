"""Scalar-free self-test. Points are obtained WITHOUT any scalar multiplication:
by scanning a toy curve, and from G plus its CM images (GLV, negation) on the big
curves. Run:  python3 -m draft.demo
"""
import itertools
import math
import random
from math import isqrt

from draft import (Curve, Coordinate, Net, Frame, Topograph2D,
                   GaussFrame, Torus, Z12, Zi, Move, Eis, W, j0_order)
from draft import eis_canon
from draft import topograph as _topo
from draft.topograph import is_admissible_digit, descent_walk
from draft.eisenstein import UNITS
from draft.torus import ONE12


def check(label, cond):
    print(f"  [{'ok' if cond else 'FAIL'}] {label}")
    assert cond, label


def reps(E, P):
    return Coordinate.from_xy(E, P), Net.from_xy(E, P), Frame.from_xy(E, P)


def exercise(E, pts, name):
    print(f"=== {name}: {E!r} ===")

    # (1) lift in, recover out -- every rep agrees on the point, dlog-free
    ok = all(c.xy() == P and n.xy() == P and t.xy() == P
             for P in pts for (c, n, t) in [reps(E, P)])
    check("lift/recover round-trip in all three reps", ok)

    # (2) fully-connected conversions preserve the point
    ok = True
    for P in pts:
        c, n, t = reps(E, P)
        for src in (c, n, t):
            if not (src.coordinate().xy() == P
                    and src.net().xy() == P
                    and src.frame().xy() == P):
                ok = False
    check("every rep -> every rep preserves xy (no scalar)", ok)

    # (2b) GAP 1: the lift reps share xi, so Coordinate<->Frame<->Topograph2D
    # convert NATIVELY (pass the lift; no ev-to-F_p + re-lift round-trip).
    # GAP 2: Topograph2D is the forgetful x-only projection; to_point(y) is the exit.
    ok = True
    for P in pts:
        c = Coordinate.from_xy(E, P)
        if c.frame().vector != c.limbs: ok = False                 # native identity
        if c.frame().coordinate().limbs != c.limbs: ok = False    # round-trips natively
        if c.topograph2d().v != c.limbs[0]: ok = False                # x-node shares xi(x)
        if c.frame().topograph2d().x() != P[0]: ok = False        # uniform edge
        if c.topograph2d().to_point(P[1]).xy() != P: ok = False       # forget y, then restore
    check("GAP1 native lift conversions (no field round-trip) + GAP2 forget/restore", ok)

    # (3) net seeds are the coordinates: W_1 = 1, W_2 = 2y
    ok = all(Net.from_xy(E, P).W(1) == 1 and Net.from_xy(E, P).W(2) == (2 * P[1]) % E.p
             for P in pts)
    check("net seeds polynomial in (x,y): W_1=1, W_2=2y", ok)

    # (4) GLV phi=(beta x, y): consistent across reps, native == generic
    ok = True
    for P in pts:
        phi = ((E.beta * P[0]) % E.p, P[1])
        c, n, t = reps(E, P)
        if not (c.glv().xy() == phi and n.glv().xy() == phi and t.glv().xy() == phi):
            ok = False
    check("GLV = (beta x, y) in every rep", ok)
    # and the native limb rotation equals the lift of beta x
    ok = all(Coordinate.from_xy(E, P).glv().limbs[0]
             == E.lift((E.beta * P[0]) % E.p) for P in pts)
    check("GLV is the carry-free limb rotation xi(beta x)=omega.xi(x)", ok)

    # (5) negation
    ok = all(Coordinate.from_xy(E, P).negate().xy() == (P[0], (-P[1]) % E.p) for P in pts)
    check("negation flips y", ok)

    # (6) the CF tree is now CANONICAL (prefix-closed): EVERY prefix of a node's
    # word is the canonical word of its convergent, and parent drops exactly a digit
    for P in pts[:6]:
        t = Frame.from_xy(E, P)
        w = t.address()
        M = _topo._fold(w)                                   # slope recovered projectively
        proj_ok = M[0][0] * t.slope[1] == M[1][0] * t.slope[0]
        prefix_ok = all(eis_canon.is_canonical(w[:j]) for j in range(len(w) + 1))
        par = t.parent()
        back_ok = (par.address() == w[:-1] and par.child(w[-1]) == t) if w else True
        check(f"canonical CF depth={len(w)}: every prefix canonical, parent/child exact",
              proj_ok and prefix_ok and back_ok)

    # (7) walk to root strictly shortens the CF word
    t = Frame.from_xy(E, pts[0])
    chain = t.walk_to_root()
    check("walk_to_root: CF length decreases to 0 (the root)",
          [c.depth() for c in chain] == list(range(t.depth(), -1, -1)))

    # (8) frame / relative: the GL_2(Z[omega]) Bianchi structure on slopes
    a4, b4 = Frame.from_xy(E, pts[0]), Frame.from_xy(E, pts[1])
    T = a4.relative_to(b4)
    check("fold_matrix(u) . relative(u,v) == fold_matrix(v)",
          _topo._matmul(a4.fold_matrix(), T) == b4.fold_matrix())


def exercise_frame(E, pts, name):
    """The faithful frame one step up: canonical direction word + exact scalar s,
    v = s*p. Faithful (recovers the point), with the D_6 star and prefix tree."""
    print(f"=== {name}: faithful frame (direction word + scalar) ===")

    # (1) faithful: the exact vector and the point are recovered (nothing forgotten)
    ok = True
    for P in pts:
        fr = Frame.from_xy(E, P)
        if fr.vector != Coordinate.from_xy(E, P).limbs or fr.xy() != P:
            ok = False
    check("frame is faithful: .vector and .xy() recover the point", ok)

    # (2) the 8-integer determinant-s frame: first column v, det = s (content)
    ok = True
    for P in pts:
        fr = Frame.from_xy(E, P)
        A, Bc, C, D = fr.matrix()
        if (A, C) != fr.vector or A * D - Bc * C != fr.s or len(fr.coeffs) != 8:
            ok = False
    check("8-coeff det-s frame: col0 = v, det = s", ok)

    # (3) D_6 star laws: tau^6 = id, tau^3 = neg (s -> -s), sigma relations
    ok = True
    for P in pts[:8]:
        fr = Frame.from_xy(E, P)
        if fr.tau().tau().tau().tau().tau().tau() != fr: ok = False
        if fr.tau().tau().tau() != fr.neg(): ok = False
        if fr.sigma1().sigma1() != fr: ok = False
        if fr.tau().sigma1() != fr.sigma2(): ok = False
        if fr.sigma1().tau() != fr.sigma3(): ok = False
    check("D_6 star: tau^6=id, tau^3=neg, sigma2=sigma1.tau, sigma3=tau.sigma1", ok)

    # (4) prefix navigation keeps the scalar fixed; parent/child round-trip
    ok = True
    for P in pts:
        fr = Frame.from_xy(E, P)
        if fr.word:
            par = fr.parent()
            if par.s != fr.s or par.child(fr.word[-1]) != fr: ok = False
    check("prefix parent/child round-trip, scalar fixed", ok)

    # (5) is_primitive iff the scalar is a unit; and to/from frame round-trips xy
    from draft.eisenstein import UNITS
    ok = all(Frame.from_xy(E, P).is_primitive()
             == (Frame.from_xy(E, P).s in UNITS) for P in pts)
    check("is_primitive() <=> scalar a unit", ok)

    # (6) curve CM interop: frame glv/negate agree with the slope reps
    ok = all(Frame.from_xy(E, P).glv().xy()
             == ((E.beta * P[0]) % E.p, P[1]) for P in pts)
    ok = ok and all(Frame.from_xy(E, P).negate().xy()
                    == (P[0], (-P[1]) % E.p) for P in pts)
    check("frame glv/negate match the curve CM action", ok)

    # (7) Frame is a first-class node: every rep .frame() recovers P, and frame
    # converts out to every rep (native within the lift family, hub for Net)
    ok = True
    for P in pts:
        for r in reps(E, P):
            if r.frame().xy() != P: ok = False
        f = Coordinate.from_xy(E, P).frame()
        if f.vector != Coordinate.from_xy(E, P).limbs: ok = False   # native, no round-trip
        if not (f.coordinate().xy() == P and f.net().xy() == P
                and f.xy() == P): ok = False
    check("Frame first-class: every rep <-> frame preserves the point", ok)

    # (8) evaluate: the one-way bridge to a shifted quotient (alpha = pi_E - 1).
    # It descends (well-defined from the exact (W,s)); the parent map does not,
    # and by comaximality the mod-pi residue alone determines nothing here.
    alpha = E.annihilator()
    ok = True
    for P in pts:
        fr = E.point(*P).frame()
        v0, v1 = fr.vector
        if fr.evaluate(alpha) != (v0 % alpha, v1 % alpha):
            ok = False
    check("frame.evaluate(pi-1): coordinate class in R/(pi-1), one-way bridge", ok)


def exercise_navigation(E, pts, name):
    """Navigation as the GL_2(Z[omega]) group: moves between slope nodes, the three
    trace regimes, and the Cayley-Hamilton O(log j) fast-forward."""
    print(f"=== {name}: navigation group (GL_2(Z[omega]) moves) ===")
    nodes = [Frame.from_xy(E, P) for P in pts]

    # (1) move_to / apply round-trip (projective: address level)
    ok = all(a.apply(a.move_to(b)).address() == b.address()
             for a in nodes for b in nodes[:6])
    check("apply(move_to(b)) lands on b (address round-trip)", ok)

    # (2) fast-forward: power(j) == j-fold composition (O(log j) vs O(j)). Moves
    # compose at the frame level; the geodesic from a base is a.apply(M.power(j)).
    import functools
    a, b = nodes[0], nodes[1]
    M = a.move_to(b)
    ok = all(M.power(j) == (Move.identity() if j == 0
                            else functools.reduce(lambda x, y: x * y, [M] * j))
             for j in range(7))
    check("power(j) == j-fold composition (Cayley-Hamilton fast-forward)", ok)
    check("one-shot apply(move_to(b)) reads off b", a.apply(M).address() == b.address())

    # (3) group laws
    check("inverse . move == identity, power(0) == identity",
          (M.inverse() * M) == Move.identity() and M.power(0) == Move.identity())

    # (4) the three regimes, incl. the torus unit U = 1+zeta as a hyperbolic move
    tau = Move(Eis(0), Eis(1), Eis(-1), Eis(1))        # x(-omega), order 6
    Lsh = Move(Eis(1), Eis(1), Eis(0), Eis(1))         # a shear
    RL = Move(Eis(2), Eis(1), Eis(1), Eis(1))          # tr 3, det 1
    U = Move(Eis(1), W, -W, Eis(1))                    # 1 + zeta on pairs
    check("regimes: tau elliptic, shear parabolic, RL & U=1+zeta hyperbolic",
          tau.regime() == "elliptic" and Lsh.regime() == "parabolic"
          and RL.regime() == "hyperbolic" and U.regime() == "hyperbolic")
    check("U.power(j) == U composed j times", U.power(9) == __import__("functools").reduce(
          lambda x, y: x * y, [U] * 9))

    # (5) fixed slopes. EXACT surd over Z[omega] (any size, no floats): the
    # discriminant is B^2 - 4AC = tr^2 - 4det. Numeric via mpmath (arbitrary
    # precision, NOT Python float) stays exact even at crypto scale.
    import mpmath as mp
    H = next((a.move_to(b) for a in nodes for b in nodes
              if a.move_to(b).regime() == "hyperbolic"), None)
    if H is not None:
        A, Bq, C = H.fixed_point_quadratic()
        check("fixed-point surd exact: discriminant == B^2-4AC == tr^2-4det (any size)",
              H.discriminant() == Bq * Bq - A * C * 4 == H.trace() ** 2 - H.det() * 4)
        z1, z2 = H.fixed_slopes()               # mpmath, auto-sized precision
        bits = max(x.a.bit_length() + x.b.bit_length()
                   for x in (H.a, H.b, H.c, H.d, H.discriminant()))
        with mp.workprec(2 * bits + 64):
            w = mp.expjpi(mp.mpf(2) / 3)
            e = lambda x: mp.mpc(x.a) + mp.mpc(x.b) * w
            res = max(abs((e(H.a) * z + e(H.b)) / (e(H.c) * z + e(H.d)) - z)
                      for z in (z1, z2) if e(H.c) * z + e(H.d) != 0)
        check("fixed_slopes via mpmath are fixed at full curve size (no float)",
              res < mp.mpf(10) ** -20)

    # (6) Navigator carries the frame, so moves COMPOSE (iterated navigation)
    nav = a.navigator()
    Mn = nav.move_to(b.navigator())
    check("Navigator.apply composes: iterate == power",
          nav.apply(Mn).apply(Mn) == nav.apply(Mn * Mn) == nav.apply(Mn.power(2)))
    Hn = Move(Eis(1), W, -W, Eis(1))            # U = 1+zeta, hyperbolic geodesic
    walk, ok = nav, True
    for j in range(8):
        if nav.apply(Hn.power(j)) != walk:
            ok = False
        walk = walk.apply(Hn)
    check("Navigator geodesic: step-by-step == power(j) fast-forward (frame-exact)", ok)
    check("Navigator move_to/apply round-trip (node address)",
          nav.apply(nav.move_to(b.navigator())).node().address() == b.address())
    ok = True
    inverse = Hn.inverse()
    for P, f in zip(pts, nodes):
        restored = f.navigator().apply(Hn).apply(inverse).node()
        ok = ok and f.apply(Move.identity()) == f and restored == f and restored.xy() == P
    check("Navigator preserves the exact lift through identity and inverse moves", ok)
    outside = Frame.from_vector(E, Eis(1), Eis(0))
    try:
        outside.xy()
    except ValueError:
        rejects_off_curve = True
    else:
        rejects_off_curve = False
    check("Frame.xy rejects an off-curve lattice vector", rejects_off_curve)


def exercise_norm_rings(E, pts, name):
    print(f"=== {name}: norm rings ===")

    # (1) mu_6 / GLV rotates WITHIN a norm ring: N(xi x) is preserved by phi
    ok = True
    for P in pts:
        t = Frame.from_xy(E, P)
        orbit = [t, t.glv(), t.glv().glv(), t.negate()]
        if len({n.shell() for n in orbit}) != 1:
            ok = False
    check("GLV / negation preserve the x norm ring N(xi x) (one shell = the mu_6 fan)", ok)

    # (2) 2D pi_E-tree: placement recovers x, depth O(log_3 p), norm drops >=3/step
    bound = int(math.log(E.p, 3)) + 2
    ok_x = ok_depth = ok_drop = True
    for P in pts:
        t2 = Topograph2D.from_point(E, P)
        if t2.x() != P[0]:
            ok_x = False
        if not (t2.depth() <= bound):
            ok_depth = False
        trail = t2.walk_to_root()
        for a, b in zip(trail, trail[1:]):
            if not (b.shell() * 3 <= a.shell() or b.shell() == 1):
                ok_drop = False
    check("2D topograph recovers x(P) from the lift (no scalar)", ok_x)
    check(f"2D depth <= log_3(p)+2 = {bound}", ok_depth)
    check("2D descent drops the norm ring by >= 3x each step", ok_drop)

    # (3) 2D GLV stays on the same shell; +-P share the 2D node
    ok = all(Topograph2D.from_point(E, P).glv().shell()
             == Topograph2D.from_point(E, P).shell() for P in pts)
    check("2D GLV rotates within the norm ring", ok)
    ok = all(Topograph2D.from_point(E, P) == Topograph2D.from_point(E, (P[0], (-P[1]) % E.p))
             for P in pts)
    check("+-P share the 2D x-only node", ok)


def exercise_endomorphism(E, pts, name):
    print(f"=== {name}: Z[omega]-endomorphism action ===")
    def ref(a, c, P):                                  # reference via the group law
        return E.add(E.mul(a, P), E.phi(E.mul(c, P)))

    cases = [(2, 0), (3, 1), (1, 2), (2, -1), (0, 1), (-1, 0), (5, 3)]
    ok = all(Net.from_xy(E, P).endomorphism(a, c).xy() == ref(a, c, P)
             for P in pts for (a, c) in cases)
    check("Net.endomorphism [a+c.omega] matches [a]P (+) [c]phi(P)", ok)

    # it generalises the unit action we already had on every rep
    ok = all(Net.from_xy(E, P).endomorphism(0, 1).xy() == E.point(*P).glv().xy()
             and Net.from_xy(E, P).endomorphism(-1, 0).xy() == E.point(*P).negate().xy()
             for P in pts)
    check("endomorphism(0,1)=GLV, (-1,0)=negate (generalises the units)", ok)

    # Eisenstein division inverts it (uses the order, not a point's dlog)
    ok = all(E.point(*P).net().eisenstein_divide(a, c).endomorphism(a, c).xy() == P
             for P in pts for (a, c) in [(2, 0), (3, 1), (1, 2), (5, 3)])
    check("eisenstein_divide then endomorphism returns the point", ok)

    # applied from another rep via .net(), then back -- stays consistent
    ok = (Frame.from_xy(E, pts[0]).net().endomorphism(2, 1).frame().xy()
          == ref(2, 1, pts[0]))
    check("Z[omega] action via .net() round-trips back to the rep", ok)

    # closed-form small endomorphisms == the net action on [1-w], [2-w], [3-w]
    ok = all(E.tau(P) == Net.from_xy(E, P).endomorphism(1, -1).xy()
             and E.rho(P) == Net.from_xy(E, P).endomorphism(2, -1).xy()
             and E.sigma(P) == Net.from_xy(E, P).endomorphism(3, -1).xy()
             for P in pts)
    check("closed-form tau/rho/sigma == net endomorphism [1-w]/[2-w]/[3-w]", ok)

    # the field zero-test (lattice divisibility, no evaluation)
    ok = (E.is_field_zero(E.lift(0)) and not E.is_field_zero(E.lift(1))
          and E.ev(E.pi) == 0 and E.ev(E.pi * W) == 0)  # multiples of pi reduce to 0
    check("is_field_zero: pi_E | z  <=>  z reduces to 0 in F_p", ok)


def exercise_fan_carry(E, pts, name):
    print(f"=== {name}: mu_6 fan + base-pi carry ===")

    # the fan is {u.v}, six nodes, always containing the GLV orbit (exact everywhere)
    ok = all(len(Topograph2D.from_point(E, P).fan()) == 6
             and any(f.x() == E.phi(P)[0] for f in Topograph2D.from_point(E, P).fan())
             for P in pts)
    check("mu_6 fan = {u.v}; the GLV orbit sits in it", ok)
    # share-one-parent is the generic property (exact off the nearest-division tie
    # boundaries -- asserted on the large, effectively tie-free curve)
    if E.name:
        ok = all(len({f.parent().v for f in Topograph2D.from_point(E, P).fan()}) == 1
                 for P in pts)
        check("mu_6 fan shares one parent (generic; large curve)", ok)

    # interior descent digits are admissible (N(q) >= 3)
    ok = all(is_admissible_digit(q)
             for P in pts for q in descent_walk(E.lift(P[0]), E.pi)[1][1:-1])
    check("interior descent digits admissible (N(q) >= 3)", ok)

    # base-pi carry: xi(x)+xi(y) = xi(x+y) + kappa*pi, kappa in {0} u mu_6; GLV carry-free
    random.seed(0)
    ok = glvfree = True
    for _ in range(300):
        x, y = random.randrange(E.p), random.randrange(E.p)
        k = E.lift_carry(x, y)
        if (E.lift(x) + E.lift(y)) - E.lift((x + y) % E.p) != k * E.pi:
            ok = False
        if k.norm() != 0 and k not in UNITS:
            ok = False
        if E.lift_carry(E.beta * x % E.p, E.beta * y % E.p) != k * W:
            glvfree = False
    check("lift carry kappa in {0} u mu_6 (c = kappa*pi)", ok)
    check("GLV is carry-free: kappa(bx,by) = w.kappa(x,y)", glvfree)

    # two-point join on the descent tree (robust; eisenstein_order Sec 7)
    t2 = Topograph2D.from_point(E, pts[0])
    g2 = t2.glv()
    jp, l = t2.join_path(g2), t2.lca(g2)
    check("Topograph2D join: exact endpoints, lca on the path",
          jp[0].v == t2.v and jp[-1].v == g2.v and any(n.v == l.v for n in jp))


def exercise_counting(E, name):
    """Fixed-point counting over extensions: #E(F_p^n) = N(1 - pi^n), the group
    structure from one gcd, and the sextic twists -- all pi-level, no scalar."""
    print(f"=== {name}: extension counting + twists ===")

    # (1) order_over(1) is the stored order; base group is cyclic (cofactor 1)
    check("order_over(1) == #E metadata", E.order_over(1) == E.order)
    if E.name:
        check("base group cyclic (d1 = 1)", E.group_structure(1)[0] == 1)

    # (2) cross-check N(1-pi^n) against the Lucas trace recurrence
    t = [2, E.t]                                        # t_0 = 2, t_1 = tr pi
    ok = True
    for n in range(1, 7):
        if n + 1 > len(t):
            t.append(E.t * t[-1] - E.p * t[-2])
        if E.order_over(n) != E.p ** n + 1 - t[n]:
            ok = False
    check("order_over(n) == p^n + 1 - t_n (trace recurrence)", ok)

    # (3) invariant factors multiply to the order and divide (d1 | d2)
    ok = all((lambda d: d[0] * d[1] == E.order_over(n) and d[1] % d[0] == 0)
             (E.group_structure(n)) for n in range(1, 5))
    check("group_structure: d1*d2 = #E and d1 | d2", ok)

    # (4) six sextic twists; 6/gcd(n,6) distinct orders over F_p^n
    tw = E.twists()
    check("twists(): u=1 is the curve itself", tw[0].order == E.order)
    ok = all(len({t.order_over(n) for t in tw}) == 6 // math.gcd(n, 6)
             for n in range(1, 7))
    check("twists have 6/gcd(n,6) distinct orders over F_p^n", ok)
    # each twist's structure is consistent with its own order
    ok = all(t.group_structure(1)[0] * t.group_structure(1)[1] == t.order for t in tw)
    check("each twist group_structure multiplies to its order", ok)

    # closed-form order j0_order agrees with the brute toy count (independent)
    if E.name is None and E.p <= 10 ** 7:
        ok = all(j0_order(E.p, b) == Curve.toy(E.p, b).order for b in range(1, E.p))
        check("j0_order == brute Curve.toy count (all b)", ok)

    # the rank-4 cyclotomic shadow: U = pi_E gives the curve count SQUARED
    Tc = E.torus()
    check("torus(U=pi_E).fix_order(n) == (#E(F_p^n))^2",
          all(Tc.fix_order(n) == E.order_over(n) ** 2 for n in (1, 2, 3)))
    if E.name is None:                              # toy: group is the point group doubled
        def dbl(gs):
            return tuple(sorted(x for x in gs for _ in range(2) if x > 1))
        ok = all(tuple(sorted(Tc.fix_structure(n))) == dbl(E.group_structure(n))
                 for n in range(1, 5))
        check("torus(U=pi_E) group == point group doubled (two copies of E)", ok)

    # twist sharing (section 4): common fixed points = N(gcd(1 - u pi, u - v))
    tws = E.twists()                                 # indexed by UNITS = [1,w,w^2,-1,-w,-w^2]
    check("twist.common(self) == its own order", all(t.common(t) == t.order for t in tws))
    check("twist.common is symmetric",
          all(tws[i].common(tws[j]) == tws[j].common(tws[i]) for i, j in itertools.combinations(range(6), 2)))
    if E.name is None and E.pi == Eis(3, 1):   # pi = 3+w (toy b=4)
        s = {(i, j): tws[i].common(tws[j]) for i, j in itertools.combinations(range(6), 2)}
        # units 1,w,w^2 (idx 0,1,2) pairwise share 3; w,-w (idx 1,4) share 4; rest 1
        check("twist sharing matches section-4 table (3 at 120deg, 4 at 180deg)",
              s[(0, 1)] == 3 and s[(0, 2)] == 3 and s[(1, 2)] == 3 and s[(1, 4)] == 4
              and all(v == 1 for k, v in s.items() if k not in {(0, 1), (0, 2), (1, 2), (1, 4)}))

    # fan() and twists() are the SAME mu_6, index-aligned by UNITS
    if E.name is None:
        P = next(iter(E.all_points()))
        t2 = Topograph2D.from_point(E, P)
        fan = t2.fan()
        check("Topograph2D.fan() and Curve.twists() are one mu_6 (same unit order)",
              len(fan) == 6 and all(fan[k].v == UNITS[k] * t2.v and tws[k].u == UNITS[k]
                                    for k in range(6)))


def exercise_extension(E, name):
    """Realize points over F_{p^n} without ever scanning the group: the order is
    the theorem N(1-pi^n), points come one at a time (embed / one sqrt)."""
    print(f"=== {name}: realized coordinates over F_p^n (no scan) ===")

    # (1) the realized order is the lattice theorem, not a count
    ok = all(E.over(n).order() == E.order_over(n) for n in (2, 3, 6))
    check("ExtensionCurve.order() == N(1-pi^n) (theorem, not scan)", ok)

    # (2) a base point embeds (same coords) and is annihilated by the big order
    EC = E.over(2); o = EC.order()
    bp = next(P for P in E.all_points())            # any base point
    eP = EC.embed(bp)
    check("base point embeds onto E(F_p^2) and [#E] P = O (Lagrange)",
          EC.is_on(eP) and EC.mul(o, eP) is None)
    check("base point and identity survive embedding and lowering",
          EC.to_base(eP) == bp and EC.to_base(EC.embed(None)) is None)

    # (3) a point realized from a fresh abscissa (x not in F_p) lives on the curve
    # and is annihilated by #E -- try a few x until x^3+b is a square (~half are)
    P = next((q for a in range(7) for q in [EC.point_from_x(EC.F([a, 1]))] if q), None)
    check("point_from_x gives a genuine E(F_p^2) point (x not in F_p) with [#E] P = O",
          P is not None and not P[0].c[1:] == (0,) and EC.is_on(P) and EC.mul(o, P) is None)
    try:
        EC.to_base(P)
    except ValueError:
        rejects_nonrational = True
    else:
        rejects_nonrational = False
    check("lowering rejects points outside the base field", rejects_nonrational)

    # (4) the twist's concrete Weierstrass form matches its Frobenius-level order
    ok = all(tw.weierstrass().order == tw.order for tw in E.twists())
    check("Twist.weierstrass(): concrete b' curve order == Frobenius order", ok)

    # (5) torsion realization closes the loop: group_structure(n) predicts WHICH
    # torsion is rational, the division polynomial (scalable count) confirms it
    ok = all((E.over(n).rational_torsion_x_count(3) == 4) == (E.group_structure(n)[0] % 3 == 0)
             for n in range(1, 7))
    check("rational 3-torsion count (div poly) <=> 3 | d1 (group_structure)", ok)

    # ... and realizes the actual coordinates over the smallest full extension
    nfull = next(n for n in range(1, 7) if E.group_structure(n)[0] % 3 == 0)
    EF = E.over(nfull); T3 = EF.torsion(3)
    check(f"E[3] realized over F_p^{nfull}: 8 affine points, each on curve, [3]P = O",
          len(T3) == 8 and all(EF.is_on(P) and EF.mul(3, P) is None for P in T3))


def exercise_torus():
    """The rank-4 sibling: Z[zeta_12], U = 1+zeta, counted the SAME way."""
    print("=== cyclotomic 4-torus Z[zeta_12], U = 1+zeta ===")
    T = Torus()

    # (1) the published fixed-point orders N(1-U^n)
    orders = [T.fix_order(n) for n in range(1, 9)]
    check("fix orders == [1,13,52,169,661,2704,10333,38025]",
          orders == [1, 13, 52, 169, 661, 2704, 10333, 38025])

    # (2) the Smith structures: squares at 4|n or 6|n; at 8 the ideal does NOT
    # descend (ramification at 3), at 12 it is a FOURTH power (Z/52)^4, not (Z/d)^2
    want = {1: (), 2: (13,), 3: (2, 26), 4: (13, 13), 5: (661,),
            6: (2, 2, 26, 26), 7: (10333,), 8: (195, 195),
            12: (52, 52, 52, 52)}
    ok = all(T.fix_structure(n) == want[n] for n in want)
    check("fix structures match (square at 4|n or 6|n; n=12 is (Z/52)^4)", ok)

    # (3) structure order == fixed-point order
    ok = all((lambda s, o: (1 if not s else math.prod(s)) == o)
             (T.fix_structure(n), T.fix_order(n)) for n in range(1, 9))
    check("product of invariant factors == N(1-U^n)", ok)

    # (4) Phi_12 reduction is correct: zeta^12 = 1, zeta^6 = -1
    z = Z12(0, 1, 0, 0)
    check("zeta^12 = 1 and zeta^6 = -1 in Z[zeta_12]",
          z ** 12 == ONE12 and (z ** 6).c == (-1, 0, 0, 0))
    values = (Z12(), z, T.U, Z12(-7, 11, -15, 19), T.U ** 12)
    check("Z12 round-trips through Gaussian coordinates and exact frames",
          all(Z12.from_gauss_coords(*u.gauss_coords()) == Z12.from_gauss_frame(u.gauss_frame()) == u
              for u in values))
    x, y = Zi(78, 76), Zi(77, 75)
    check("Gaussian frame recovers both residue coordinates",
          GaussFrame.from_fp2(x, y, 79).to_fp2(79) == (x, y))

    # (5) the prime-by-prime mechanism: p | fix_order(n) iff a residue order of U
    # divides n. U = 1+zeta is a primitive root of F_9 at the ramified prime 3.
    check("ramified prime 3: unit_residue_orders == (8,) (U a primitive root of F_9)",
          T.unit_residue_orders(3) == (8,))
    check("split prime 13: unit_residue_orders == (2, 3, 4, 12)",
          T.unit_residue_orders(13) == (2, 3, 4, 12))
    ok = True
    for p in (2, 3, 5, 7, 13):
        orders = T.unit_residue_orders(p)
        for n in range(1, 25):
            divides = (T.fix_order(n) % p == 0)
            by_order = any(n % o == 0 for o in orders)
            if divides != by_order:
                ok = False
    check("p | fix_order(n)  <=>  some residue order of U divides n", ok)

    # (6) the ramified valuation formula: v_3(fix_order(n)) = 0 unless 8|n,
    # then 2 + 4*v_3(n/8) -- the e=2 doubled lifting-the-exponent
    def _v(m, p):
        k = 0
        while m % p == 0:
            m //= p; k += 1
        return k
    ok = all(T.fix_order_valuation(3, n)
             == (0 if n % 8 else 2 + 4 * _v(n // 8, 3)) for n in range(1, 49))
    check("v_3(fix_order(n)) = 0 (8 not| n) else 2 + 4*v_3(n/8)", ok)


def exercise_matrix_order():
    """The common order M_2(Z[omega]): K + tau = E_22 generates it as an R-algebra,
    and the torus Z[zeta_12] is the centraliser of the quarter-turn K."""
    from draft.eisenstein import ZERO, ONE
    print("=== the common order M_2(Z[omega]) ===")
    def mm(A, B):
        (a, b), (c, d) = A; (e, f), (g, h) = B
        return ((a*e+b*g, a*f+b*h), (c*e+d*g, c*f+d*h))
    def addm(A, B):
        return tuple(tuple(A[i][j] + B[i][j] for j in (0, 1)) for i in (0, 1))
    def scm(s, A):
        return tuple(tuple(s * A[i][j] for j in (0, 1)) for i in (0, 1))
    def unit(i, j):
        return tuple(tuple(ONE if (r, c) == (i, j) else ZERO for c in (0, 1)) for r in (0, 1))
    I2 = ((ONE, ZERO), (ZERO, ONE))
    K = ((ZERO, Eis(-1)), (ONE, ZERO))              # quarter-turn, K^2 = -I
    tau = ((ZERO, ONE), (Eis(-1), ONE))             # star rotation

    E22 = addm(K, tau)
    E11 = addm(I2, scm(Eis(-1), E22))
    E21 = mm(K, E11)
    E12 = scm(Eis(-1), mm(K, E22))
    check("K + tau = E_22 (the integral projection)", E22 == unit(1, 1))
    check("E_11, E_21, E_12 recovered  =>  R[K, tau] = M_2(Z[omega])",
          E11 == unit(0, 0) and E21 == unit(1, 0) and E12 == unit(0, 1))

    import random
    random.seed(0)
    ok = all(mm(K, A) == mm(A, K) for A in
             (((a, -b), (b, a)) for a, b in
              ((Eis(random.randint(-4, 4), random.randint(-4, 4)),
                Eis(random.randint(-4, 4), random.randint(-4, 4))) for _ in range(60))))
    check("torus = centraliser of K: [[a,-b],[b,a]] commutes with K (= Z[zeta_12])", ok)

    U = addm(I2, scm(-W, K))                        # 1 + zeta = I - omega K
    detU = U[0][0] * U[1][1] - U[0][1] * U[1][0]
    check("U = 1+zeta = I - omega K, det = -omega (toral unit in GL_2(R))",
          U == ((ONE, W), (-W, ONE)) and detU == -W)


if __name__ == "__main__":
    # toy: all points by scanning (no scalar)
    Et = Curve.toy(79, 3)
    toy_pts = [P for P in Et.all_points()][:20]
    exercise(Et, toy_pts, "toy p=79")
    exercise_frame(Et, toy_pts, "toy p=79")
    exercise_navigation(Et, toy_pts, "toy p=79")
    exercise_norm_rings(Et, toy_pts, "toy p=79")
    exercise_endomorphism(Et, toy_pts, "toy p=79")
    exercise_fan_carry(Et, toy_pts, "toy p=79")

    # the counting law in rank 2 (curve) and rank 4 (torus)
    Ec = Curve.toy(7, 4)                 # b=4 has real order 3; pi = 3 + w
    exercise_counting(Ec, "toy F_7 (b=4, pi = 3+w)")
    exercise_extension(Ec, "toy F_7")
    exercise_torus()
    exercise_matrix_order()

    # secp256k1: G and its CM images (GLV orbit, negation) -- still no scalar
    E = Curve.named("secp256k1")
    G = E.generator().xy()
    beta = E.beta
    fam = [G, ((beta * G[0]) % E.p, G[1]), ((beta * beta * G[0]) % E.p, G[1]),
           (G[0], (-G[1]) % E.p)]
    exercise(E, fam, "secp256k1 (G and CM images)")
    exercise_frame(E, fam, "secp256k1")
    exercise_navigation(E, fam, "secp256k1")
    exercise_norm_rings(E, fam, "secp256k1")
    exercise_counting(E, "secp256k1")

    def exercise_glv_scalar_side(Eg):
        """The ONE scalar-side operation, shown AFTER the dlog-free core: the GLV
        reduction is the same round_div as the lift, mod pi_E - 1 instead of pi_E."""
        print(f"=== SCALAR SIDE (separate from the above): GLV reduction (p={Eg.p}, #E={Eg.order}) ===")
        n = Eg.order
        p = Eg.p
        P = None                                   # one point by O(p) x-scan (p = 3 mod 4)
        for x in range(p):
            r = (x * x * x + Eg.b) % p
            if r == 0:
                P = (x, 0); break
            if pow(r, (p - 1) // 2, p) == 1:
                P = (x, pow(r, (p + 1) // 4, p)); break
        random.seed(0); bad = mx = 0
        for _ in range(300):
            k = random.randrange(1, n)
            k1, k2 = Eg.glv_reduce(k)
            mx = max(mx, abs(k1), abs(k2))
            if Eg.mul(k % n, P) != Eg.add(Eg.mul(k1 % n, P), Eg.phi(Eg.mul(k2 % n, P))):
                bad += 1
        check("GLV: [k]P == [k1]P (+) [k2]phi(P), i.e. k = k1 + k2.lambda mod #E", bad == 0)
        check(f"GLV short: max|ki| = {mx} <= 2 sqrt(#E/3) = {2 * isqrt(n // 3)}", mx <= 2 * isqrt(n // 3))
        # same primitive, two moduli: lift = round_div mod pi_E; glv = round_div mod pi_E-1
        e = 12345 % Eg.p
        check("round_div mod pi_E = dlog-free field lift (round-trips)", Eg.ev(Eg.lift(e)) == e)
        check("annihilator (pi_E - 1) has norm #E", Eg.annihilator().norm() == n)
        print("  -> one round_div: mod pi_E navigates the FIELD (no scalar); "
              "mod pi_E-1 reduces a known SCALAR.")

        # scalar_frame: point AND scalar live in the SAME space P^1(Z[omega]),
        # sharing navigation; the CM action [omega] is omega-mult on both sides.
        from draft.eisenstein import W as _W, ONE as _ONE
        lam = Eg.glv_lambda()
        check("glv_lambda: lambda^2 + lambda + 1 = 0 mod #E", (lam * lam + lam + 1) % n == 0)
        k = 12345 % n
        sf = Eg.scalar_frame(k)
        alpha = Eg.pi - _ONE
        r = Eis(*Eg.glv_reduce(k))                  # r = k mod (pi-1), the scalar's Z[w] rep
        check("scalar_frame(k) is a Frame with rep r = k mod (pi_E - 1)",
              sf.vector[0] == r and alpha.divides(r - Eis(k)))
        check("CM [omega]: (omega*r) == (lambda*k) mod (pi_E - 1)  [scalar map k->lambda k]",
              (r * _W) % alpha == Eis(*Eg.glv_reduce((lam * k) % n)) % alpha)
        # the SAME Move connects a point's frame-node and the scalar's frame-node
        pf = Eg.point(*P).frame()
        mv = pf.move_to(sf)
        check("one GL_2(Z[omega]) Move takes the point-node to the scalar-node (shared space)",
              pf.apply(mv).address() == sf.address())
        # LOWERING: scalar_ev inverts scalar_frame, and lift-act-lower realises the
        # scalar's own affine arithmetic (shift / CM rotation / dilation) through the frame
        check("lower o lift: scalar_ev(r) == k mod #E (round-trip)", Eg.scalar_ev(r) == k)
        kQ = 6789
        rQ = Eis(*Eg.glv_reduce(kQ))
        check("lift-act-lower, translation: (r + rQ) -> k + kQ",
              Eg.scalar_ev((r + rQ) % alpha) == (k + kQ) % n)
        check("lift-act-lower, CM [omega]:  (omega*r) -> lambda*k",
              Eg.scalar_ev((r * _W) % alpha) == (lam * k) % n)
        check("lift-act-lower, doubling:    (2*r)     -> 2*k",
              Eg.scalar_ev((r * Eis(2)) % alpha) == (2 * k) % n)

    # closed-form counting + twist realization at cryptographic size (no scan)
    print("=== secp256k1: closed-form order + twist Weierstrass (crypto size) ===")
    check("j0_order(p, 7) == published secp256k1 order", j0_order(E.p, 7) == E.order)
    tw = E.twists()
    ok = all(t.weierstrass().order == t.order for t in tw)
    check("all six twists realize a concrete b' curve of matching order", ok)
    bset = {t.weierstrass().b for t in tw}
    check("the six twists give six distinct b' (bijection i <-> unit)", len(bset) == 6)

    # realize E[3] coordinates over F_p^2 at crypto size (d1 = 3 there), no scan
    check("secp256k1 has full 3-torsion over F_p^2 (3 | d1)", E.group_structure(2)[0] % 3 == 0)
    EC2 = E.over(2); T3 = EC2.torsion(3)
    check("E[3] realized over F_p^2 (256-bit): 8 points, each on curve, [3]P = O",
          len(T3) == 8 and all(EC2.is_on(P) and EC2.mul(3, P) is None for P in T3))
    check("solve the Frobenius quadratic and project the 256-bit subgroup generator",
          EC2.frobenius_eigenvalues(E.order) == (1, E.p % E.order)
          and EC2.eigen_components(EC2.embed(G), E.order) == (EC2.embed(G), None))
    quarter = E.quarter_turn_twist()
    check("quarter-turn torus invariant factors match the 256-bit twist",
          quarter.torus().fix_structure(1) == tuple(d for d in quarter.group_structure() if d > 1))
    exercise_endomorphism(E, fam, "secp256k1")
    exercise_fan_carry(E, fam, "secp256k1")

    print("\nall checks passed -- no scalar, no dlog anywhere.")

    # epilogue: the one scalar-side op, to show the shared round_div primitive
    print()
    exercise_glv_scalar_side(Curve.j0(20011, 3 ** 5))   # prime order 19843, p = 3 mod 4
    print("\n(scalar-side GLV is the SAME round_div as the lift, mod pi_E - 1 not pi_E.)")
