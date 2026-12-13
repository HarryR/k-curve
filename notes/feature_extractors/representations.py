"""Adapters for actual point, scalar, lift and target representations."""
from fractions import Fraction
from importlib import import_module
from math import gcd

from draft import Coordinate, Frame, Net
from draft.scalar import cf_address, characters, glv_digits, involutions
from . import view

regions = import_module('notes.71_code.region_transport')
chirality = import_module('notes.80_code.chiral_powerset')


def framed(fr):
    if fr is None or fr.s is None or not fr.s.norm():
        return {'defined': False}
    return dict(defined=True, depth=fr.depth(), content=fr.s, slope=fr.slope, word=fr.word)


@view('71,78', 'finite point')
def point_frame(curve, point):
    return framed(Frame.from_xy(curve, point))


@view('71', 'finite point')
def coordinate(curve, point):
    if point is None:
        return {'identity': True}
    c = Coordinate.from_xy(curve, point)
    topo = c.topograph2d()
    return dict(identity=False, xy=point, limbs=c.limbs, shell=topo.shell(),
                descent=topo.address(), depth=topo.depth(),
                characters={m:c.chi(m) for m in (2,3,6) if (curve.p-1)%m==0})


@view('71', 'finite point')
def elliptic_net(curve, point, net_indices):
    if point is None or point[1] == 0:
        return {'defined': False}
    net = Net.from_xy(curve, point)
    return {'defined': True, 'W': {i:net.W(i) for i in net_indices}}


@view('71', 'finite point and supplied box scale')
def lift_box(curve, point, box_side):
    if box_side < 1:
        raise ValueError('box_side must be positive')
    return dict(side=box_side, identity=point is None, cell=regions.lift_box(curve, point, box_side))


def field_facts(field, value):
    iv = involutions(field, value)
    return dict(value=value, glv=glv_digits(field,value), cf=cf_address(field,value),
                characters=characters(field,value), orbit_size=iv.size, orbit_rep=iv.rep, j=iv.j)


@view('12,77', 'known scalar')
def scalar_frame(curve, scalar):
    return framed(curve.scalar_frame(scalar % curve.order))


@view('13,77', 'known scalar and scalar field')
def scalar_field(scalar_context, scalar):
    return field_facts(scalar_context,scalar % scalar_context.ell)


@view('11,71', 'finite point and scalar field')
def projected_coordinates(curve, point, scalar_context):
    if scalar_context.curve is not curve:
        raise ValueError('scalar_context must belong to curve')
    if point is None or gcd(curve.pi.b,curve.order)!=1:
        return {'defined': False}
    return dict(defined=True, x=field_facts(scalar_context,curve.scalar_ev(curve.lift(point[0]))),
                y=field_facts(scalar_context,curve.scalar_ev(curve.lift(point[1]))))


@view('72', 'supplied extension point in marked G1, G2 or mixed line')
def extension_point(extension, extension_point):
    if extension_point is None:
        return {'identity': True}
    x,y = extension_point
    if x.F is not extension.F or y.F is not extension.F or not extension.is_on(extension_point):
        raise ValueError('invalid extension point for this field and curve')
    return dict(identity=False,x=x,y=y,frobenius=extension.frobenius(extension_point))


@view('72', 'supplied target element')
def target(target_value):
    return {'value':target_value}


@view('37,72', 'supplied native trace')
def native_trace(trace):
    return dict(value=trace.value)


@view('55,72', 'supplied oriented target modes')
def target_modes(modes):
    return dict(trace=modes.trace.value, weight_one=modes.weight_one, weight_two=modes.weight_two)


@view('52,53', 'supplied cyclotomic lattice element')
def cyclotomic(lattice_element):
    return dict(coeff=lattice_element.c,norm=lattice_element.norm(),
                gaussian_coordinates=lattice_element.gauss_coords(),
                gaussian_frame=framed(lattice_element.gauss_frame()))


@view('53,54', 'supplied Gaussian frame')
def gaussian_frame(gauss_frame):
    return framed(gauss_frame)


@view('80', 'finite point')
def cm_shells(curve, point):
    if point is None:
        return {'defined': False}
    shell = (point,curve.tau(point),curve.add(point,point))
    if any(p is None or 0 in p for p in shell):
        return {'defined': False}
    dirs = [chirality.slope(curve,p) for p in shell]
    result = {'defined': True}
    for label,(z,d) in zip(('unit','fold','double'),dirs):
        result[label+'_radius_squared'] = Fraction(z.norm(),d*d)
    for i,j,key in ((0,1,'unit_fold'),(0,2,'unit_double'),(1,2,'fold_double')):
        phase = chirality.relative_phase(dirs[i][0],dirs[j][0])
        result[key] = (phase.a,phase.b)
    return result


@view('80', 'finite point, all signed CM subset sums')
def subset_geometry(curve, point):
    from collections import Counter
    from math import lcm
    orbit=[]
    q=point
    for _ in range(6):
        orbit.append(q)
        q=curve.phi(q)
        if q is not None:
            q=q[0],(-q[1])%curve.p
    sums=chirality.powerset_sums(orbit,None,curve.add)
    identity=sums.pop(None,0)
    valid={p:chirality.slope(curve,p) for p in sums if 0 not in p}
    result=dict(identity_paths=identity,distinct_affine=len(sums),
                undefined_paths=sum(m for p,m in sums.items() if p not in valid))
    if not valid or len(valid)!=len(sums):
        return dict(result,defined=False)
    scale=lcm(*(den for _,den in valid.values()))
    cloud=Counter()
    for p,(z,den) in valid.items():
        cloud[z*(scale//den)]+=sums[p]
    return dict(result,defined=True, distinct_slopes=len(cloud),
                weighted_mirror=chirality.has_mirror(cloud),
                unweighted_mirror=chirality.has_mirror(dict.fromkeys(cloud,1)))


@view('72', 'two supplied points on the same extension curve')
def extension_edge(extension, extension_left, extension_right):
    for point in (extension_left, extension_right):
        if point is not None and (any(v.F is not extension.F for v in point) or not extension.is_on(point)):
            raise ValueError('endpoints must lie on the supplied extension curve')
    residual = extension.add(extension_right, extension.mul(-1, extension_left))
    return extension_point(extension, residual)


@view('72', 'marked source and dual in a supplied Weil pairing context')
def weil_observation(navigator, pairing_source, pairing_dual):
    return {'value': navigator.weil(pairing_source, pairing_dual)}


@view('72', 'two supplied nonzero target elements in the same field')
def target_edge(target_left, target_right):
    if target_left.is_zero() or target_right.is_zero():
        raise ValueError('target ratios require nonzero field elements')
    return dict(equal=target_left == target_right, ratio=target_right * target_left.inv())


@view('37,55,72', 'two supplied native traces in the same context')
def trace_pair(trace_left, trace_right):
    if trace_left.context is not trace_right.context:
        raise ValueError('traces must share a marked pairing context')
    return dict(equal=trace_left.value == trace_right.value,
                field_difference=trace_right.value-trace_left.value)


@view('55,72', 'two supplied sets of aligned native modes')
def aligned_modes(modes_left, modes_right):
    return target_modes(modes_left * modes_right)


@view('53,54', 'two supplied Gaussian frames in the same lattice')
def gaussian_edge(gauss_left, gauss_right):
    if not gauss_left.s.norm() or not gauss_right.s.norm():
        return {'defined': False}
    a, c = gauss_left.slope
    b, d = gauss_right.slope
    det = a*d - b*c
    first, second = gauss_left.word, gauss_right.word
    shared = next((j for j, (x,y) in enumerate(zip(first,second)) if x != y), min(len(first), len(second)))
    result = dict(defined=True, shared_prefix=shared, depth_change=len(second)-len(first),
                  determinant=det, equal_direction=det.norm()==0)
    h = (b*d.conj()) * (a*c.conj()).conj()
    if h.norm():
        fourth = (h*h)*(h*h)
        result['quartic_phase'] = (Fraction(fourth.a,h.norm()**2), Fraction(fourth.b,h.norm()**2))
    return result
