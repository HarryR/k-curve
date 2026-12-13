"""Features of registered lifts, relations and complete supplied branch templates."""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from importlib import import_module

from draft import Eis, Frame
from draft.eisenstein import ONE, TAU, ZERO, eis_gcd
from . import view
from .representations import framed

orders = import_module('notes.73_code.denominator_orders')
shared = import_module('notes.76_code.shared_tangent')
marks = import_module('notes.77_code.two_level_trial')
boundary = import_module('notes.79_code.block_boundary')
pairing = import_module('notes.72_code.anchored_stride_cover')
fit = import_module('notes.78_code.frame_fit')


@dataclass(frozen=True)
class WeightedLift:
    """Affine point (a/c²,y/c³) on the stated number-field model."""
    a: Eis
    y: Eis
    c: Eis
    b: int | Eis

    def __post_init__(self):
        if self.c == ZERO or self.y**2 != self.a**3 + self.b*self.c**6:
            raise ValueError('expected a finite weighted point on the declared model')

    def x_fraction(self):
        den = self.c**2
        common = eis_gcd(self.a,den)
        return self.a/common, den/common


def order(value, prime):
    return None if value == ZERO else orders.valuation(value,prime)


@view('73', 'registered number-field lift')
def denominator(lift: WeightedLift):
    a,c = lift.x_fraction()
    return dict(numerator=a,denominator=c, numerator_zero=a==ZERO,
                vt_a=order(a,TAU), vt_c=order(c,TAU),
                v2_a=order(a,Eis(2)), v2_c=order(c,Eis(2)))


@view('73', 'registered number-field lift and named move')
def denominator_step(lift: WeightedLift, lift_move):
    a,c = lift.x_fraction()
    f,g,common = orders.advance(a,c,lift.b,lift_move)
    return dict(cancellation=common,numerator=f,denominator=g,
                pole=g==ZERO,vt_c=order(g,TAU),v2_c=order(g,Eis(2)))


@dataclass(frozen=True)
class ReconstructionWindow:
    factor: Eis
    numerator_cap: int
    denominator_cap: int


@view('74', 'finite point and independently supplied denominator window')
def reconstruction(curve, point, window: ReconstructionWindow):
    u,v,d = window.numerator_cap,window.denominator_cap,window.factor
    if min(u,v)<0 or not curve.ev(d):
        raise ValueError('invalid bounds or noninvertible known factor')
    return dict(factor=d,numerator_cap=u,denominator_cap=v,
                denominator_after=Fraction(v,d.norm()),
                uniqueness_margin=curve.p*d.norm()-4*u*v,
                unique=4*u*v<curve.p*d.norm(),identity=point is None,
                scaled_x=None if point is None else curve.lift(curve.ev(d)*point[0]))


@view('75,76', 'registered endpoint and anchor on a common lift')
def translation(endpoint_lift: WeightedLift, anchor_lift: WeightedLift):
    q,h = endpoint_lift,anchor_lift
    if q.b != h.b:
        raise ValueError('endpoint and anchor must share the curve model')
    num = q.a*h.c**2-h.a*q.c**2
    den = q.c**2*h.c**2
    level = None if num==ZERO else order(num,TAU)-order(den,TAU)
    return dict(equal_x=num==ZERO,order=level,
                leading_residue=None if level is None else reduced_digit(num,den,level))


def reduced_digit(num, den, level):
    if level < 0:
        num *= TAU**(-level)
    else:
        den *= TAU**level
    return shared.residue(num,den)


@view('76', 'registered number-field lift')
def local_tangent(lift: WeightedLift):
    num,den = -lift.a*lift.c,lift.y
    if num==ZERO or den==ZERO:
        return dict(zero=num==ZERO,pole=den==ZERO)
    level = order(num,TAU)-order(den,TAU)
    return dict(zero=False,pole=False,order=level,leading_residue=reduced_digit(num,den,level),
                integral_residue=None if level<0 else shared.residue(num,den))


def _edge_masks(curve, references, edges):
    if not references or any(not 0 <= i < j < len(references) for i, j in edges):
        raise ValueError('expected ordered edges of a nonempty reference tuple')
    # Identity references have a one-point orbit under rotation.
    if any(p is None for p in references):
        raise ValueError('the marked edge model requires affine references')
    return shared.masks_from_edges(curve, references, edges)


@view('76,77', 'observed edge orbits and marked finite references')
def phase_constraints(curve, references, edge_orbits):
    masks = _edge_masks(curve, references, edge_orbits)
    assignments = shared.solutions(len(references),masks)
    out = {'assignments':len(assignments), 'joint_states':sorted(assignments)}
    for (i,j),mask in masks.items():
        out[f'edge_{i}_{j}'] = sum(1<<v for v in mask)
    for i in range(len(references)):
        out[f'vertex_{i}'] = sum(1<<v for v in {a[i] for a in assignments})
    return out


@view('77', 'registered CM coefficient, possible phases and known offset')
def ternary_transport(coefficient, phases, offset):
    digits = marks.digits(coefficient)
    possible = {marks.transport(digits,j,offset) for j in phases}
    return dict(first=digits[0],second=digits[1],possibilities=len(possible),
                mask=sum(1<<((a+1)*3+b+1) for a,b in possible))


@view('72', 'target values in one pairing context and a supplied stride plan')
def anchored_cover(target_values, target_anchor, stride_plan):
    ratios = [q*target_anchor.inv() for q in target_values]
    bounds,probes = stride_plan.cover_bounds(ratios)
    return dict(covered=bounds is not None,lo=None if bounds is None else bounds[0],
                hi=None if bounds is None else bounds[1],probes=probes,
                cap=stride_plan.length, width=stride_plan.width,ratios=ratios)


@view('78', 'finite point and finite center')
def centered(curve, point, center):
    r = curve.add(point,marks.neg(curve,center))
    rep,phase = marks.orbit(curve,r)
    return dict(identity=r is None,residual=r,sign_rep=None if r is None else min(r,marks.neg(curve,r)),
                unit_rep=rep,phase=None if rep is None else phase,
                frame=framed(Frame.from_xy(curve,r)))


@view('71,78', 'explicit finite branch support')
def branch_support(curve, support, box_side):
    from .representations import regions
    if box_side<=0:
        raise ValueError('box_side must be positive')
    points = set(support)
    rotated = points
    stab = 0
    for j in range(6):
        if rotated==points:
            stab |= 1<<j
        rotated = {marks.neg(curve,curve.phi(p)) for p in rotated}
    labels = {marks.orbit(curve,p)[0] for p in points}
    sign = {None if p is None else min(p,marks.neg(curve,p)) for p in points}
    return dict(size=len(points),unit_stabilizer=stab,unit_classes=len(labels),
                sign_classes=len(sign),boxes=len({regions.lift_box(curve,p,box_side) for p in points}),
                occupied_fraction=Fraction(len(points),curve.order))


@view('79', 'coefficient digit block and initial signed carry')
def carry_path(word, initial_carry, unit):
    out = []
    carry = initial_carry
    for digit in word:
        if digit not in (-1,0,1):
            raise ValueError('expected balanced ternary digits in low-first order')
        nxt = boundary.step(carry,unit,digit)
        normalized = carry+unit*digit-TAU*nxt
        out.append(normalized.a)
        carry = nxt
    return dict(depth=len(out),normalized=out,terminal=carry,exits=carry!=ZERO)


@view('79', 'coefficient block depth and supplied displacement')
def block_boundary(depth, initial_carry, unit):
    if depth<0:
        raise ValueError('expected nonnegative depth')
    counts = Counter({initial_carry:1})
    for _ in range(depth):
        counts = boundary.advance(counts,unit)
    total = 3**depth
    return dict(words=total, exits=total-counts[ZERO],
                exit_fraction=Fraction(total-counts[ZERO],total),
                terminal={f'{c.a}_{c.b}':count for c,count in counts.items()})


@view('71', 'explicit source support, marked generator and radix word')
def region_transport(curve, support, generator, radix, radix_word, box_side):
    """Measure whole-block and per-digit box closure on the supplied source set."""
    from .representations import regions
    if radix < 2 or box_side < 1:
        raise ValueError('expected radix >= 2 and positive box side')
    def boxes(points):
        return {regions.lift_box(curve,p,box_side) for p in points}

    def closure(points):
        return regions.lift_box_cover(curve,boxes(points),box_side)[0]

    direct = set(support)
    whole = composed = closure(direct)
    for d in radix_word:
        if not 0 <= d < radix:
            raise ValueError('digit outside the supplied radix')
        shift = curve.mul(d,generator)
        def image(points):
            return {curve.add(curve.mul(radix,p),shift) for p in points}
        direct = image(direct)
        whole = image(whole)
        composed = closure(image(composed))
    whole_cover = closure(whole)
    return dict(seed_image=len(direct),inverse_region=len(whole),whole_cover=len(whole_cover),
                whole_boxes=len(boxes(whole)),per_digit_cover=len(composed))


@view('76,77', 'supplied nonterminal CF prefix and marked orbit reference')
def prefix_cone(curve, prefix_fold, reference):
    if reference is None:
        return {'defined':False}
    phases = shared.sextic_prefix_mask(curve,prefix_fold,reference)
    return dict(defined=True, count=len(phases),mask=sum(1<<j for j in phases))


@view('79', 'explicit coefficient tails and translated digit block')
def seeded_boundary(depth, initial_carry, tail_coefficients):
    if depth<0:
        raise ValueError('expected nonnegative depth')
    tails=set(tail_coefficients)
    counts=Counter({initial_carry:1})
    for _ in range(depth):
        counts=boundary.advance(counts,ONE)
    return dict(size=3**depth*len(tails),
                exits=sum(m*boundary.exit_count(tails,c) for c,m in counts.items()))


@view('71,76,78,80', 'two supplied Eisenstein frames in one marked lattice')
def relative_frames(left_frame: Frame, right_frame: Frame):
    if left_frame.s is None or right_frame.s is None:
        return {'defined':False}
    a,c=left_frame.slope
    b,d=right_frame.slope
    det=a*d-b*c
    left,right=left_frame.address(),right_frame.address()
    prefix=next((i for i,(x,y) in enumerate(zip(left,right)) if x!=y),min(len(left),len(right)))
    result=dict(defined=True, shared_prefix=prefix, depth_change=len(right)-len(left),
                determinant=det, equal_direction=det==ZERO, tau_order=order(det,TAU),
                relative_matrix=left_frame.relative_to(right_frame))
    if a.norm()*b.norm()*c.norm()*d.norm():
        from .representations import chirality
        phase=chirality.relative_phase(a*c.conj(),b*d.conj())
        result['sextic_phase']=(phase.a,phase.b)
    return result


@view('78', 'supplied finite label partition and move permutations')
def partition_refinement(partition, moves):
    n = len(partition)
    domain = set(range(n))
    if any(len(move) != n or set(move) != domain for move in moves):
        raise ValueError('moves must permute the supplied partition domain')
    sizes = fit.refine(partition,moves)
    return dict(states=n, initial=sizes[0], rounds=len(sizes)-1, sizes=sizes, final=sizes[-1])


@view('78', 'complete label partition and explicit branch indices')
def fiber_support(partition, branch_indices):
    members = set(branch_indices)
    if any(i < 0 or i >= len(partition) for i in members):
        raise ValueError('branch index outside partition')
    labels = {partition[i] for i in members}
    compatible = sum(value in labels for value in partition)
    return dict(occupied_labels=len(labels),size=len(members), compatible=compatible,
                inflation=Fraction(compatible,len(members)) if members else None)


@view('76,77', 'registered coefficient and marked joint observations')
def joint_digits(curve, references, edge_orbits, prefix_constraints, vertex, coefficient):
    masks = _edge_masks(curve, references, edge_orbits)
    if not 0 <= vertex < len(references):
        raise ValueError('vertex outside the marked references')
    states = shared.solutions(len(references),masks)
    for i,allowed in prefix_constraints.items():
        if not 0 <= i < len(references):
            raise ValueError('prefix vertex outside the marked references')
        states = [s for s in states if s[i] in allowed]
    return dict(assignments=len(states), joint_states=sorted(states), **ternary_transport(coefficient,{s[vertex] for s in states},ZERO))


@view('73,75,76', 'registered number-field lift')
def rational_frame(lift: WeightedLift):
    # x/y = ac/y; keeping the weighted denominator also preserves both coordinates.
    return dict(a=lift.a,y=lift.y,c=lift.c,
                frame=framed(Frame.from_vector(None,lift.a*lift.c,lift.y)))


@view('77', 'supplied marked seed register and specified shifts')
def registered_digits(curve, point, seed_register, shifts):
    predicted, parity, probes, coefficient = marks.prediction(curve, point, seed_register, shifts)
    return dict(matched=predicted is not None, predicted=predicted,
                parity_mask=sum(1 << (3*(a+1)+b+1) for a,b in parity),
                probes=probes, transported_coefficient=coefficient)
