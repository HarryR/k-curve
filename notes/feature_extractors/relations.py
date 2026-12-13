"""Aligned families of named constructions on known point/scalar pairs."""
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from itertools import combinations, product
from urllib.parse import quote

from draft import Curve, Frame
from draft.base import Point
from draft.point_relations import RELATIONS, neg
from . import FeatureRow, extract


@dataclass(frozen=True)
class Construction:
    name: str
    operation: str
    parents: tuple[str, ...]


@dataclass(frozen=True)
class Vertex:
    name: str
    point: Point
    scalar: int
    construction: Construction | None


@dataclass
class Family:
    curve: Curve
    generator: Point
    vertices: dict[str, Vertex]


def family(curve, generator, seeds, steps, *, operations=RELATIONS):
    """Seeds map names to supplied (point, scalar) pairs on the marked CM line."""
    if generator is None or not curve.on_curve(generator):
        raise ValueError('expected a nonidentity marked generator')
    n, lam = curve.order, curve.glv_lambda()
    if curve.mul(n, generator) is not None or curve.mul(lam, generator) != curve.phi(generator):
        raise ValueError('generator must lie on the specified scalar CM line')
    vertices = {}

    def store(name, point, scalar, construction):
        if name in vertices:
            raise ValueError(f'duplicate construction name {name!r}')
        scalar %= n
        if curve.mul(scalar, generator) != point:
            raise ValueError(f'point and scalar disagree at {name!r}')
        vertices[name] = Vertex(name, point, scalar, construction)

    for name, (point, scalar) in seeds.items():
        store(name, point, scalar, None)
    for step in steps:
        labels, point_map, scalar_map = operations[step.operation]
        if len(step.parents) != len(labels) or len(labels) not in (1, 2):
            raise ValueError(f'wrong arity for {step.operation!r}')
        left = vertices[step.parents[0]]
        # The shared registry uses a fixed two-input call signature.
        right = vertices[step.parents[1]] if len(labels) == 2 else None
        q, b = (right.point, right.scalar) if right is not None else (None, 0)
        store(step.name, point_map(curve, left.point, q),
              scalar_map(left.scalar, b, lam, n), step)
    return Family(curve, generator, vertices)


def expand(parent, other=None, *, operations=RELATIONS):
    """One layer of all registered unary moves and, when supplied, ordered binary moves."""
    for name, (labels, _, _) in operations.items():
        if len(labels) == 1:
            inputs = (parent,)
        elif len(labels) == 2 and other is not None:
            inputs = (parent, other)
        else:
            continue
        yield Construction(f"{name}({','.join(inputs)})", name, inputs)


Edge = tuple[str, str]
Observer = Callable[[Vertex, Vertex], Mapping]


@dataclass
class EdgeTable:
    rows: dict[Edge, FeatureRow]
    displacements: dict[Edge, int | Point]


def observe_edges(fam: Family, side: str, *, edges: Iterable[Edge] | None = None,
                  observe: Observer | None = None, views=None):
    """Extract each oriented edge once. An observer can supply evidence for any catalogue view."""
    if side not in ('point', 'scalar'):
        raise ValueError('side must be point or scalar')
    if edges is None:
        edges = combinations(fam.vertices, 2)
    views = None if views is None else tuple(views)
    curve = fam.curve
    frames = {}

    def frame(name):
        if name not in frames:
            v = fam.vertices[name]
            frames[name] = (Frame.from_xy(curve, v.point) if side == 'point'
                            else curve.scalar_frame(v.scalar))
        return frames[name]

    rows, displacements = {}, {}
    for i, j in edges:
        left, right = fam.vertices[i], fam.vertices[j]
        delta = (curve.add(right.point, neg(curve, left.point)) if side == 'point'
                 else (right.scalar - left.scalar) % curve.order)
        inputs = dict(curve=curve)
        if views is None or 'relative_frames' in views:
            inputs.update(left_frame=frame(i), right_frame=frame(j))
        inputs['point' if side == 'point' else 'scalar'] = delta
        if observe is not None:
            extra = observe(left, right)
            if inputs.keys() & extra.keys():
                raise ValueError('observer would overwrite the edge evidence')
            inputs.update(extra)
        rows[i, j] = extract(inputs, views)
        displacements[i, j] = delta
    return EdgeTable(rows, displacements)


def _joint_values(u, v, comparisons, equalities):
    values = {}
    if equalities:
        for key in u.values.keys() & v.values.keys():
            x, y = u.values[key], v.values[key]
            values[f'equal.{key}'] = None if x is None or y is None else x == y
    for key, fn in (comparisons or {}).items():
        values[f'joint.{key}'] = fn(u, v)
    return values


def cross_edges(left: EdgeTable, right: EdgeTable, *, comparisons=None, pairs=None,
                equalities=True):
    """Yield (left edge, right edge, joint feature row), preserving off-diagonal comparisons.

    comparisons maps a name to a function of the two FeatureRows returning an
    exact number or None. The two sides can use different edges and representations.
    """
    if pairs is None:
        pairs = product(left.rows, right.rows)
    for a, b in pairs:
        u, v = left.rows[a], right.rows[b]
        values = {f'left.{k}': x for k, x in u.values.items()}
        values.update({f'right.{k}': x for k, x in v.values.items()})
        values.update(_joint_values(u, v, comparisons, equalities))
        missing = {f'left.{k}': x for k, x in u.missing_inputs.items()}
        missing.update({f'right.{k}': x for k, x in v.missing_inputs.items()})
        yield a, b, FeatureRow(values, missing)


def family_row(left, right, *, comparisons=None, pairs=None, equalities=True):
    """One row per seed tuple, with each within-side edge stored once."""
    def edge_name(edge):
        return '/'.join(quote(name, safe='').replace('.', '%2E') for name in edge)

    values, missing = {}, {}
    for side, table in (('left', left), ('right', right)):
        for edge, row in table.rows.items():
            prefix = f'{side}.{edge_name(edge)}.'
            values.update({prefix+k: v for k, v in row.values.items()})
            missing.update({prefix+k: v for k, v in row.missing_inputs.items()})
    if pairs is None:
        pairs = product(left.rows, right.rows)
    for a, b in pairs:
        prefix = f'cross.{edge_name(a)}.{edge_name(b)}.'
        joint = _joint_values(left.rows[a], right.rows[b], comparisons, equalities)
        values.update({prefix+k: v for k, v in joint.items()})
    return FeatureRow(values, missing)


def phase_agreement(left, right):
    """Exact cosine of the difference of two relative sixth-harmonic angles."""
    key = 'relative_frames.sextic_phase.'
    a, b = (left.values.get(key + str(i)) for i in (0, 1))
    c, d = (right.values.get(key + str(i)) for i in (0, 1))
    if None in (a, b, c, d):
        return None
    # Re((a+b*w) conjugate(c+d*w)), using Re(w) = -1/2.
    return a*c + b*d - (a*d + b*c)/2
