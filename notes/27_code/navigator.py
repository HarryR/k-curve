"""Note 27: the symplectic TorsionNavigator -- the two coordinate systems joined.

A point of E[ell] has two faces, both held by draft.TorsionNavigator:
  * symplectic / dual:  (a, b) with P = [a]G + [b]R  (toy-scale decode = MOV dlog);
  * field-side:         the Eisenstein-CF `frame` of a Lagrangian point (dlog-free).

Structural navigation -- independence, Lagrangian membership, relation testing,
finding a complement -- is dlog-free. Run:  python3 draft/notes/27_code/navigator.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))))
import random                                              # noqa: E402
from draft import Curve, TorsionNavigator                  # noqa: E402


def main() -> None:
    random.seed(0)
    E = Curve.toy(13, 7)                                   # #E = ell = 7, k = 2 (F_169)
    nav = TorsionNavigator(E)
    print(nav)

    # (1) encode/decode is a bijection E[ell] <-> F_ell^2 \ {0}
    for a in range(nav.ell):
        for b in range(nav.ell):
            P = nav.point(a, b)
            if P is not None:
                assert nav.coords(P) == (a, b)

    # (2) dlog-free structural navigation
    G, R = nav.G, nav.R
    assert nav.independent(G, R)                            # {G,R} a symplectic basis
    assert nav.in_lagrangian(G) and not nav.in_lagrangian(R)
    assert nav.in_lagrangian(nav.point(3, 0))              # [3]G is a base-field point
    assert not nav.in_lagrangian(nav.point(2, 1))          # has an R-component
    assert nav.dependent(nav.point(2, 0), nav.point(5, 0))  # both in <G>

    # (3) the two faces of a Lagrangian point P = [a]G
    P = nav.point(3, 0)
    a, b = nav.coords(P)                                   # symplectic face (toy dlog): (3, 0)
    fr = nav.frame(P)                                      # field face: its CF-tree address
    assert (a, b) == (3, 0)
    for k in range(nav.ell):
        point = nav.point(k, 0)
        assert nav.EC.embed(nav.frame(point).xy()) == point
    print(f"  Lagrangian [3]G: symplectic (a,b)=({a},{b}); field frame depth={fr.depth()}")

    # (4) blind gap-filling: find a point independent of a given one (no dlog)
    target = nav.point(4, 0)
    filler = next(nav.point(x, y) for x in range(nav.ell) for y in range(1, nav.ell)
                  if nav.independent(target, nav.point(x, y)))
    assert nav.independent(target, filler)
    print("  found an independent complement to [4]G by blind certification")
    print("navigator: dlog-free structure + toy symplectic coords + field frame -- OK")


if __name__ == "__main__":
    main()
