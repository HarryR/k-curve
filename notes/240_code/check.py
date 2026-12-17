"""Plan a manuscript sphere, or run note 240's earlier two-digit audit."""
from argparse import ArgumentParser

if __package__:
    from .bounds import Query, audit
    from .groups import groups, node_count, shifted_pairs
    from .lifting import lift_group
    from .manuscript import Sphere, prepare
    from .toy import models
else:
    # Support the isolated invocation with python3 -IBS.
    if __name__ == "__main__":
        import sys
        from pathlib import Path
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from bounds import Query, audit
    from groups import groups, node_count, shifted_pairs
    from lifting import lift_group
    from manuscript import Sphere, prepare
    from toy import models


def report(sphere: Sphere) -> None:
    plan = prepare(sphere)
    c, params = sphere.curve, sphere.params
    print(f"p={c.p} b={c.b} M={c.order} B={params.B} Y={params.Y} "
          f"center={sphere.center} width={sphere.width} energy={sphere.energy} "
          f"rank={len(plan.basis)}")
    if c.order <= params.order_threshold:
        print(f"Section 4 would stop at r <= {params.order_threshold}. "
              "Planning the requested sphere separately, without enumeration.")
    print("Constructing exact Section 6 shell weights for the query.", flush=True)
    count = failed = 0
    for term in plan.terms:
        link, bound = term.link, term.bounds
        print(f"  {link.start} -> {link.end}: H_W={bound.H_W} H_C={bound.H_C} "
              f"e0={bound.clearing} K={bound.cutoff}")
        for group in groups(plan, term):
            lift = lift_group(group)
            pairs = sum(1 for _ in shifted_pairs(group))
            nodes = node_count(group, pairs)
            count += 1
            failed += nodes > c.p-1
            slopes = tuple(part for part in group.parts if part is not None)
            print(f"    slopes={slopes} widths={group.level_widths} D_w={lift.denominator} "
                  f"M0={lift.modulus} variables={group.dimension} r0={pairs} N={nodes}")
    print(f"{failed}/{count} groups exceed {c.p-1} nonzero residues per branch. "
          "No nodes evaluated or scalar computed.")


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--field", type=int, help="split prime in the eight-bit study")
    parser.add_argument("--b", type=int, help="select y^2=x^3+b within --field")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--radix", type=int, help="odd two-digit radix for the earlier audit")
    mode.add_argument("--sphere", type=int, nargs=3, metavar=("CENTER", "WIDTH", "ENERGY"),
                      help="derive the grouped query, exact shell tables and Section 7 node counts")
    parser.add_argument("--order", action="store_true", help="use the rank-one order sphere")
    parser.add_argument("--all", action="store_true", help="audit every matching model")
    args = parser.parse_args()
    if args.b is not None and args.field is None:
        parser.error("--b requires --field")
    if args.order and args.sphere is None:
        parser.error("--order requires --sphere")
    found = False
    for curve in models(args.field):
        if args.b is not None and curve.b != args.b:
            continue
        try:
            if args.sphere is None:
                audit(Query.for_model(curve, args.radix))
            else:
                report(Sphere(curve, *args.sphere, search=not args.order))
        except ValueError as exc:
            parser.error(str(exc))
        found = True
        if not args.all:
            break
    if not found:
        parser.error("no matching prime-order model in the eight-bit study")


if __name__ == "__main__":
    main()
