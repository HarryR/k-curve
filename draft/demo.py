"""Scalar-free self-test. Points are obtained WITHOUT any scalar multiplication:
by scanning a toy curve, and from G plus its CM images (GLV, negation) on the big
curves. Run:  python3 -m draft.demo
"""
import itertools
import math
import random
from math import isqrt

from draft import (Curve, Coordinate, Net, Frame, Topograph2D,
                   GaussFrame, Hurwitz, Torus, Z12, Zi, Move, Eis, W, j0_order)
from draft import eis_canon
from draft import topograph as _topo
from draft.topograph import is_admissible_digit, descent_walk
from draft.eisenstein import UNITS
from draft.torus import ONE12, ZETA12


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

    # (5) Compare the CM norm/GCD calculation with the division-polynomial GCD.
    for n in (1, 2, 3):
        ext = E.over(n)
        check(f"CM and division-polynomial abscissa counts agree over F_p^{n}",
              all(ext.rational_torsion_x_count(m) == ext._rational_torsion_x_count_polynomial(m)
                  for m in (2, 3, 4, 5, 6)))
    base = Curve.toy(13, 1)
    ext = base.over(1)
    check("pi = -1 mod 4 gives six rational abscissae with no rational order-four points",
          base.rational_torsion_x_count(4) == ext._rational_torsion_x_count_polynomial(4) == 6
          and ext.torsion(4) == [])

    # ... and realizes the actual coordinates over the smallest full extension
    nfull = next(n for n in range(1, 7) if E.group_structure(n)[0] % 3 == 0)
    EF = E.over(nfull); T3 = EF.torsion(3)
    check(f"E[3] realized over F_p^{nfull}: 8 affine points, each on curve, [3]P = O",
          len(T3) == 8 and all(EF.is_on(P) and EF.mul(3, P) is None for P in T3))


def exercise_hurwitz():
    """Carry a nonprimitive lift through both frames and the Hurwitz order."""
    print("=== Hurwitz lattice round trip ===")
    curve = Curve.toy(79, 3)
    frame = Frame.from_xy(curve, (34, 26))
    q = Hurwitz.from_eis_coords(*frame.vector)
    z = q.to_z12()
    gaussian = z.gauss_frame()
    print(f"  (34, 26) -> {frame.vector} -> {q} -> {z} -> {gaussian.vector}")
    check("half-integral quaternion and Gaussian coordinates",
          q == Hurwitz(5, 7, 1, 3) and z == Z12(1, 1, 2, 2)
          and gaussian.vector == (Zi(3, 2), Zi(1, 2)))
    back = Hurwitz.from_z12(Z12.from_gauss_frame(gaussian))
    recovered = Frame.from_vector(curve, *back.eis_coords())
    check("recover the exact lift, word, scale and point",
          back == q and recovered.vector == frame.vector
          and recovered.word == frame.word and recovered.s == frame.s
          and recovered.xy() == (34, 26))

    i, j, k = Hurwitz(0, 2, 0, 0), Hurwitz(0, 0, 2, 0), Hurwitz(0, 0, 0, 2)
    w = Hurwitz(-1, 1, 1, 1)
    check("Hamilton product and conjugation",
          i*j == k and j*i == -k and q*q.conj() == Hurwitz(2*q.norm()))
    values = [Z12(*c) for c in itertools.product(range(-1, 2), repeat=4)]
    values.append(Torus().U ** 180)
    check("exact basis conversion and zeta action by -L_w R_i",
          all(h.to_z12() == t and (-w*h*i).to_z12() == ZETA12*t
              and (h*i).eis_coords() == (-v, u)
              for t in values for h in [Hurwitz.from_z12(t)]
              for u, v in [h.eis_coords()]))


def exercise_cell():
    """Check the whole cell and replay mixed words on a lift and on E x E."""
    from draft.cell import IDENTITY, J, LEFT_W, SIGMA, TAU, LatticeAction, StarProfile, cell_symmetries
    from draft.hurwitz import HI, HJ, HW, HURWITZ_UNITS
    from draft.eisenstein import ONE, ZERO

    print("=== 24-cell and D6 actions ===")
    vertices = set(HURWITZ_UNITS)
    cell = cell_symmetries()
    star = {LatticeAction.word(*([TAU]*n), s)
            for n in range(6) for s in (IDENTITY, SIGMA)}
    check("1152 symmetries permute all 24 vertices",
          len(vertices) == 24 and len(cell) == 1152
          and all({g(q) for q in vertices} == vertices for g in cell))
    check("D6 meets the cell in +I and -I",
          len(star) == 12 and star & cell == {IDENTITY, J*J})
    eis = {g for g in cell if g.as_move() is not None}
    gauss = {g for g in cell if g.gaussian_linear()}
    check("72 Eisenstein-linear, 96 Gaussian-linear, 12 cyclotomic",
          len(eis) == 72 and len(gauss) == 96 and len(eis & gauss) == 12
          and {g.multiplier() for g in eis & gauss} == {ZETA12**n for n in range(12)}
          and all(LatticeAction.from_move(g.as_move()) == g for g in eis))

    R = LatticeAction.right
    check("right products follow chronological order", R(HJ)*J == R(HI*HJ) != J*R(HJ))
    shear = J*TAU
    check("tau followed by J gives the elementary shear",
          shear.as_move() == Move(ONE, -ONE, ZERO, ONE))
    phi = (R(HW), TAU, R(HW), R(HJ), LEFT_W, LEFT_W)
    neg = (SIGMA, R(-HI))
    check("mixed words give GLV and point negation as exact matrices",
          LatticeAction.word(*phi) == LatticeAction.from_move(Move(W, ZERO, ZERO, ONE))
          and LatticeAction.word(*neg) == LatticeAction.from_move(Move(ONE, ZERO, ZERO, -ONE)))

    E = Curve.toy(79, 3)
    P = (34, 26)
    start = Frame.from_xy(E, P)
    assert TAU.frame(start) == start.tau() and SIGMA.frame(start) == start.sigma1()
    frame = start
    nav = start.navigator()
    q = Hurwitz.from_eis_coords(*start.vector)
    profile = StarProfile.measure(q)
    z = q.to_z12()
    gaussian = z.gauss_frame()
    pair = (P, E.phi(P))
    original_pair = pair
    total = IDENTITY
    labels = ("start", "R_w", "tau", "R_w", "R_j", "L_w", "L_w", "sigma1", "R_-i")
    for label, step in zip(labels, (IDENTITY, *phi, *neg), strict=True):
        total = step * total
        frame, gaussian = step.frame(frame), step.gaussian(gaussian)
        nav = step.navigator(nav)
        q, z = step(q), step.z12(z)
        profile = profile.transport(step)
        assert profile == StarProfile.measure(q)
        pair = step.point_pair(E, *pair)
        assert frame.vector == q.eis_coords() == total.frame(start).vector
        assert nav.node() == frame
        assert Z12.from_gauss_frame(gaussian) == z == q.to_z12()
        assert pair == total.point_pair(E, *original_pair)
        xy = tuple(map(E.ev, frame.vector))
        valid = E.on_curve(xy)
        if valid:
            assert frame.coordinate().xy() == frame.net().xy() == xy
            assert frame.topograph2d().x() == xy[0]
        print(f"  {label:6} {q}  {z}  {frame.vector}  {gaussian.vector}  "
              f"{tuple(q.metrics())}  {xy} {'on' if valid else 'off'} curve")
    check("mixed word and inverse recover both the exact frame and point pair",
          frame == start.glv().negate() and total.inverse().frame(frame) == start
          and total.inverse().navigator(nav) == start.navigator()
          and total.inverse().point_pair(E, *pair) == original_pair)

    twist = E.quarter_turn_twist()
    C = twist.split_curve
    A = next(pt for x in range(E.p) if (pt := twist.point_from_x(twist.F([x, 1]))))
    fixed = twist.to_fixed_pair(A)
    B = R(HJ)
    X, Y = B.point_pair(C, *fixed)
    check("R_j reverses the quarter-turn fixed-pair orientation",
          B*J == J.inverse()*B and Y == C.mul(-1, C.frobenius(X))
          and C.frobenius(Y) == X
          and twist.from_fixed_pair(B.inverse().point_pair(C, X, Y)) == A)


def exercise_metrics():
    """Check both quadratic forms, the D6 profile and the chord construction."""
    from collections import Counter
    from draft.cell import IDENTITY, J, SIGMA, TAU, LatticeAction, StarProfile, cell_symmetries
    from draft.hurwitz import HURWITZ_UNITS

    print("=== oriented Hurwitz metrics ===")
    both, swap = ("minus", "plus"), ("plus", "minus")
    cell = cell_symmetries()
    star = {LatticeAction.word(*([TAU]*n), s)
            for n in range(6) for s in (IDENTITY, SIGMA)}
    check("24 cell maps preserve both forms, 1128 preserve only h-",
          Counter(g.metric_action() for g in cell) == {both: 24, ("minus", None): 1128})
    check("D6 preserves both at +/-I and exchanges them at +/-sigma1",
          {g for g in star if g.metric_action() == both} == {IDENTITY, J*J}
          and {g for g in star if g.metric_action() == swap} == {SIGMA, J*J*SIGMA}
          and sum(g.metric_action() == (None, None) for g in star) == 8)
    check("the 24 vertices split into two twelve-element shells",
          Counter(q.metrics() for q in HURWITZ_UNITS) == {(1, 1): 12, (1, 3): 12})
    U = Torus().U

    def identities(z):
        q = Hurwitz.from_z12(z)
        u, v = q.eis_coords()
        m = q.metrics()
        return (m.energy == u.norm() + v.norm() and m.area == u.a*v.b - u.b*v.a
                and m.cyclotomic_norm() == z.norm()
                and m.pell_step() == Hurwitz.from_z12(U*z).metrics()
                and StarProfile.measure(q).gram() == (u.norm(), v.norm(), u.conj()*v))

    check("Pell transport, signed area and Gram recovery",
          identities(U**180) and all(identities(Z12(*c)) for c in itertools.product(range(-2, 3), repeat=4)))

    E = Curve.toy(79, 3)
    P = (34, 26)
    for Q in [(9, 69), (12, 54)]:
        profile = StarProfile.chord(E, P, Q)
        print(f"  {Q}: {profile}, slope={profile.slope(E)}, sum={E.add(P, Q)}")

    def via_profile(curve, P, Q):
        if P is None or Q is None:
            return Q if P is None else P
        profile = StarProfile.chord(curve, P, Q)
        if profile.gram()[0] == 0:
            return None
        slope = profile.slope(curve)
        x = (slope*slope - P[0] - Q[0]) % curve.p
        return x, (slope*(P[0]-x) - P[1]) % curve.p

    for curve in (E, Curve.toy(7, 1)):
        points = [None, *curve.all_points()]
        check(f"chord and tangent sums on all {len(points)**2} ordered pairs at p={curve.p}",
              all(via_profile(curve, P, Q) == curve.add(P, Q)
                  for P in points for Q in points))


def exercise_chord():
    """Compare all candidate sets with independent enumeration of actual sums."""
    from collections import Counter, defaultdict
    from draft import Chord, StarProfile, alignment

    print("=== following a chord from independent point profiles ===")
    for E in (Curve.toy(7, 1), Curve.toy(79, 3)):
        points = E.all_points()
        profiles = {P: StarProfile.point(E, P) for P in points}
        fibers = defaultdict(set)
        for P, f in profiles.items():
            fibers[f].add(P)
        check(f"p={E.p} ray intersections recover every profile fiber",
              all(set(f.points(E)) == pts for f, pts in fibers.items()))

        outcomes = Counter()
        aligned = Counter()
        for f, g in itertools.product(fibers, repeat=2):
            expected = set(itertools.product(fibers[f], fibers[g]))
            chords = Chord.candidates(E, f, g)
            assert {(ch.P, ch.Q) for ch in chords} == expected
            outcomes[len({ch.sum_point for ch in chords})] += 1
            groups = defaultdict(set)
            for ch in chords:
                assert ch.sum_point == E.add(ch.P, ch.Q)
                groups[alignment(E, ch.P, ch.Q)].add(ch)
                if ch.third is not None:
                    assert E.on_curve(ch.third)
                    assert all((y-ch.slope*x) % E.p == ch.offset
                               for x, y in (ch.P, ch.Q, ch.third))
            for r, group in groups.items():
                assert set(Chord.candidates(E, f, g, ratio=r)) == group
                if len(group) > 1:
                    assert all((ch.P[0]**3-ch.Q[0]**3) % E.p == 0 for ch in group)
                aligned[len({ch.sum_point for ch in group})] += 1
        print(f"  p={E.p} distinct sums per input: {dict(outcomes)}, aligned: {dict(aligned)}")

    check("p=79 counts of distinct sums before and after alignment",
          outcomes == {1: 7056, 2: 1008, 3: 12, 4: 24} and aligned == {1: 9150, 2: 30})
    branches = Chord.candidates(E, profiles[22, 12], profiles[25, 67], ratio=55)
    left, right = branches
    check("both endpoint lifts differ by the same Eisenstein unit",
          all((1+W)*E.lift(x) == E.lift(y)
              for x, y in zip(left.P + left.Q, right.P + right.Q)))
    check("same direction profile and slope, distinct parallel chords and sum profiles",
          len({ch.profile for ch in branches}) == 1 and {ch.slope for ch in branches} == {71}
          and {ch.offset for ch in branches} == {30, 21}
          and len({profiles[ch.sum_point] for ch in branches}) == 2)
    for ch in branches:
        following, = ch.follow(profiles[34, 26])
        assert following.sum_point == E.add(ch.sum_point, (34, 26))
        print(f"  {ch.P}, {ch.Q} -> y={ch.slope}x+{ch.offset} -> third {ch.third}"
              f" -> sum {ch.sum_point} -> add (34,26) -> {following.sum_point}")


def exercise_chord_frame():
    """Independent group, plane and line-pencil actions on a marked chord."""
    from draft import ChordFrame, ChordState, Line, StarProfile
    from draft.cell import J, TAU, SIGMA, IDENTITY, LatticeAction
    from draft.point_relations import neg

    print("=== oriented chord frames ===")
    E = Curve.toy(79, 3)
    P, Q = (22, 12), (25, 67)
    start = ChordFrame(E, P, Q)
    minus = J*J
    cycle, swap = minus*TAU, minus*SIGMA
    star = {LatticeAction.word(*([TAU]*n), s)
            for n in range(6) for s in (IDENTITY, SIGMA)}
    R = start.third
    triples = set(itertools.permutations(start.triple))
    triples |= {tuple(neg(E, p) for p in t) for t in triples}
    check("D6 gives the six orders and their six reflections",
          {start.apply(g).triple for g in star} == triples and len(triples) == 12
          and start.apply(cycle).triple == (Q, R, P)
          and start.apply(swap).triple == (Q, P, R)
          and start.apply(cycle).parameter == pow(1-start.parameter, -1, E.p))
    check("J switches the addition chord to a difference chord",
          start.apply(J).triple == (Q, neg(E, P), E.add(P, neg(E, Q))))

    for g in (*star, J, J*TAU):
        line = start.line.transport(E, g)
        m = g.as_move()
        a, b, c, d = map(E.ev, (m.a, m.b, m.c, m.d))
        assert all(line.contains(E, ((a*x+b*y) % E.p, (c*x+d*y) % E.p))
                   for x, y in start.triple)
    check("dual coordinate shear and signed group shear give different lines",
          start.line.transport(E, J*TAU) == Line(43, 78, 56)
          and start.apply(J*TAU).line == Line(5, 78, 21))

    state = start.state()
    states = set()
    for n, f in enumerate(start.walk(E.order)):
        assert state.resolve(E, Q) == f and f.state() == state
        assert f.P == E.add(P, E.mul(n, Q)) and f.Q == Q
        assert f.apply(TAU).apply(J) == f.apply(J*TAU)
        assert all(f.line.contains(E, value) for value in f.triple)
        if f.quaternion is not None:
            assert f.frame.vector == f.quaternion.eis_coords()
            assert f.profile == StarProfile.measure(f.quaternion)
        if n < 6:
            print(f"  {n} P={f.P} R={f.third} line={f.line} lambda={f.parameter} "
                  f"branch={state.branch} metrics={tuple(f.profile.initial)} scale={f.frame.s}")
        states.add(state)
        state = state.advance(E, Q)
    check("97 distinct states and return to the initial frame",
          f == start and len(states) == 97
          and {ChordState(None, 0), ChordState(None, 1)} <= states)
    check("one slope can have two different successor slopes",
          ChordState(71, 0).advance(E, Q).slope != ChordState(71, 1).advance(E, Q).slope)

    for curve in (Curve.toy(7, 1), Curve.toy(7, 3)):
        points = [None, *curve.all_points()]
        for p, q in itertools.product(points, repeat=2):
            f = ChordFrame(curve, p, q)
            assert f.third == neg(curve, curve.add(p, q))
            assert all(f.line.contains(curve, value) for value in f.triple)
            assert f.apply(cycle).triple == (q, f.third, p)
            if q is not None:
                s = f.state()
                assert s.resolve(curve, q) == f
                assert s.advance(curve, q).resolve(curve, q) == f.apply(J*TAU)
    check("the tangent at infinity is Z=0", ChordFrame(E, None, None).line == Line(0, 0, 1))


def exercise_chord_chart():
    """The same walk on signed pairs, chord slopes and centered abscissae."""
    from draft import ChordChart, ChordFrame, ChordState
    from draft.cell import SIGMA, TAU
    from draft.point_relations import neg

    print("=== centered chord chart ===")
    E, Q = Curve.toy(79, 3), (25, 67)
    chart = ChordChart.at(E, Q)
    start = ChordFrame(E, (22, 12), Q)
    check("the two sheets over slope 71 are opposite centered points",
          chart.H == (36, 72) and chart.to_x(71) == 70
          and chart.centered(ChordState(71, 1)) == (70, 8)
          and chart.centered(ChordState(71, 0)) == (70, 71))
    check("vertical and centered infinity exchange with finite values",
          chart.to_x(None) == 36 and chart.to_slope(36) is None
          and chart.to_x(52) is None and chart.to_slope(None) == 52)
    prev = ChordFrame(E, E.add(start.P, neg(E, Q)), Q).state().slope
    current = start.state().slope
    for n, frame in enumerate(start.walk(E.order)):
        U = E.add(frame.P, chart.H)
        state = frame.state()
        assert current == state.slope and chart.state(U) == state
        assert chart.from_slopes(prev, current) == chart.centered(state) == U
        assert chart.centered(frame.apply(SIGMA*TAU).state()) == neg(E, U)
        if n < 5:
            print(f"  {n} P={frame.P} slopes=({prev}, {current}) U={U} branch={state.branch}")
        prev, current = current, chart.next_slope(prev, current)
    check("centered differential addition closes the 97-step walk", (prev, current) == (71, 5))


def exercise_chord_motion():
    """Compile a fixed stride and compare with forward and reversed chord walks."""
    from draft import ChordChart, ChordMotion, ChordState
    from draft.eisenstein import ONE

    E, Q = Curve.toy(79, 3), (25, 67)
    C = ChordChart.at(E, Q)
    step = ChordMotion.advance(C)
    flip = ChordMotion(C, -ONE)
    rotate = ChordMotion(C, W)
    block = step.power(17)
    print("=== centered chord motions ===")
    check("reversal conjugates a stride to its inverse",
          flip*block*flip == block.inverse() == ChordMotion.advance(C, -17))
    check("three translated cubic rotations cancel",
          (step*rotate).power(3) == ChordMotion(C))
    check("opposite sheets over slope 71 land at slopes 64 and 74",
          block.on_slopes(0, 71) == (4, 64)
          and block.on_state(ChordState(71, 0)) == ChordState(74, 1))
    for U in [None, *E.all_points()]:
        state = C.state(U)
        expected = state
        for _ in range(17):
            expected = expected.advance(E, Q)
        assert block.on_state(state) == expected
        assert block.inverse()(block(U)) == U
        assert (rotate*block)(U) == rotate(block(U))
        assert (step*rotate).power(-1)(U) == (step*rotate).inverse()(U)
    check("one whole orbit cancels", step.power(E.order) == ChordMotion(C))


def exercise_relative_motion():
    """Endpoint displacements, unknown unit actions and chord observations."""
    from draft import ChordChart, ChordFrame, ChordMotion, Motion
    from draft.eisenstein import ONE, UNITS
    from draft.point_relations import neg

    print("=== relative motion ===")
    E = Curve.toy(79, 3)
    P, R = E.point(22, 12), E.point(30, 71)
    Q = (25, 67)
    C = ChordChart.at(E, Q)
    t = Motion.between(P.frame(), R.net())
    check("relative translation agrees with the known 17-step stride",
          t.offset == (47, 39) == E.mul(17, Q) and t(P) == R.xy()
          and t.inverse()(R) == P.xy() and t == Motion.between(P, R))
    check("the displacement has a faithful frame and oriented metrics",
          t.frame().xy() == t.displacement(P) == t.offset
          and t.frame().vector == t.quaternion().eis_coords()
          and t.metrics() == (21, 23))
    A, B = E.add(P.xy(), Q), E.add(R.xy(), Q)
    check("changing origin preserves pure translations",
          Motion.between(A, B, curve=E) == t)
    check("one correspondence admits six motions, a second selects the translation",
          len(Motion.candidates(P, R)) == 6
          and Motion.from_correspondences((P, R), (A, B)) == t)

    for g in Motion.candidates(P, R):
        assert g(P) == R.xy() and g.inverse()(R) == P.xy()
        assert g.displacement(P) == t.offset
        assert Motion.from_correspondences((P, R), (A, g(A))) == g
        centered = g.in_chart(C)
        assert centered.to_motion() == g
        assert centered.on_state(ChordFrame(E, A, Q).state()) == ChordFrame(E, g(A), Q).state()
        assert g.power(-1) == g.inverse() and g.compose(g.inverse()) == Motion(E)

    s, r = ChordFrame(E, P.xy(), Q).state(), ChordFrame(E, R.xy(), Q).state()
    check("four unoriented candidates collapse to one oriented translation",
          {m.offset for m in ChordMotion.translations(C, s.slope, r.slope)}
          == {(47, 39), (50, 5), (50, 74), (47, 40)}
          and ChordMotion.between(C, s, r) == t.in_chart(C))
    identity = Motion.between(P, P)
    check("zero displacement is the group identity with no affine lift",
          identity == Motion(E) and identity.frame().xy() is None
          and identity.metrics() is None and identity.symmetries() == tuple(UNITS))

    small = Curve.toy(7, 1)
    pts = [None, *small.all_points()]
    for x, y in itertools.product(pts, repeat=2):
        d = Motion.between(x, y, curve=small)
        assert d(x) == y and d.offset == small.add(y, neg(small, x))
        matches = Motion.candidates(x, x, (y, y), curve=small)
        assert tuple(g.unit for g in matches) == d.symmetries()
        for z in pts:
            assert Motion.between(y, z, curve=small) * d == Motion.between(x, z, curve=small)
    check("two-torsion and three-torsion can leave ambiguous units",
          {len(Motion(small, ONE, x).symmetries()) for x in pts} == {1, 2, 3, 6})

    def rejected(fn, message):
        try:
            fn()
        except ValueError as exc:
            return message in str(exc)
        return False

    check("reject inconsistent, ambiguous, off-curve and mixed-curve observations",
          rejected(lambda: Motion.from_correspondences((P, R), (P, P)), "inconsistent")
          and rejected(lambda: Motion.from_correspondences((P, R)), "ambiguous")
          and rejected(lambda: Motion.between(P, (0, 0)), "off the curve")
          and rejected(lambda: Motion.between(P, small.point(0, 1)), "different curve")
          and rejected(lambda: t * Motion(small), "same curve"))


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
    exercise_hurwitz()
    exercise_cell()
    exercise_metrics()
    exercise_chord()
    exercise_chord_frame()
    exercise_chord_chart()
    exercise_chord_motion()
    exercise_relative_motion()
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
