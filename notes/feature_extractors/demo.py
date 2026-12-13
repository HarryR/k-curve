"""Run with python3 -m notes.feature_extractors.demo from the repository root."""
from fractions import Fraction

from draft import CMTrace, Curve, Eis, Frame, ScalarField, Z12
from draft.eis_canon import IDENTITY_FOLD, fold_step
from draft.eisenstein import ONE, TAU, W, ZERO
from . import VIEWS, columns, extract, extract_event, matrix
from .branches import ReconstructionWindow, WeightedLift, marks, pairing, shared


def fixture():
    curve = Curve.toy(7,3)
    g = (1,2)
    point = curve.tau(g)
    seed = WeightedLift(ONE,Eis(2),ONE,3)
    folded = WeightedLift(*shared.fold(seed.a,seed.y,seed.c,3),3)
    endpoint = WeightedLift(*shared.raw_add((seed.a,seed.y,seed.c),
                                             (folded.a,folded.y,folded.c)),3)
    nav = pairing.PairingOnlyNavigator(curve)
    cm = CMTrace(nav)
    p = nav.EC.embed(point)
    modes = cm.native_modes(p)
    target = nav.weil(p,cm.Q)
    assert modes.to_pairing() == target
    base = nav.weil(nav.EC.embed(g),cm.Q)
    plan = pairing.BoundedOffsets.precompute(base,nav.ell,1,3)
    field = ScalarField.from_curve(curve)
    refs = (g,point,curve.add(g,g))
    edges = {(i,j):shared.orbit(curve,curve.add(refs[i],refs[j]))
             for i,j in ((0,1),(1,2),(0,2))}
    frame = Frame.from_xy(curve,point)
    word = frame.address()
    lattice = Z12.from_omega(curve.pi.a,curve.pi.b)
    roles = {
        'parent':dict(curve=curve,point=g,scalar=1,scalar_context=field,box_side=2,net_indices=(2,3,4)),
        'child':dict(curve=curve,point=point,scalar=curve.scalar_ev(TAU),scalar_context=field,
                     box_side=2,net_indices=(2,3,4),window=ReconstructionWindow(TAU**2,169,9)),
        'G1':dict(extension=nav.EC,extension_point=p,extension_left=nav.EC.embed(g),extension_right=p),
        'G2':dict(extension=nav.EC,extension_point=cm.Q),
        'GT':dict(target_value=target,trace=modes.trace,modes=modes,target_anchor=target,
                  navigator=nav,pairing_source=p,pairing_dual=cm.Q,target_left=base,target_right=target,
                  modes_left=cm.native_modes(nav.EC.embed(g)),modes_right=modes,
                  trace_left=cm.native_trace(nav.EC.embed(g)),trace_right=modes.trace,
                  target_values=[target,target*base],stride_plan=plan),
        'lattice':dict(lattice_element=lattice,gauss_frame=lattice.gauss_frame(),
                       gauss_left=lattice.gauss_frame(),gauss_right=(lattice*lattice).gauss_frame()),
        'lift':dict(lift=folded,lift_move='tau',anchor_lift=seed,endpoint_lift=endpoint),
        'relations':dict(curve=curve,point=point,center=g, references=refs,edge_orbits=edges,
                         vertex=1,coefficient=TAU,prefix_constraints={},
                         seed_register=marks.observations(curve,[TAU])[0],shifts=[(ZERO,None)],
                         reference=point,prefix_fold=fold_step(IDENTITY_FOLD,word[0]),
                         left_frame=frame,right_frame=curve.scalar_frame(curve.scalar_ev(TAU))),
        'block':dict(curve=curve,generator=g,support=refs,box_side=2,radix=3,radix_word=(1,0),
                     partition=[min(k,(-k)%curve.order) for k in range(curve.order)],
                     moves=[[(k+1)%curve.order for k in range(curve.order)]],branch_indices=(1,2),
                     depth=2,word=(-1,0),initial_carry=ONE,unit=ONE,tail_coefficients=(ZERO,ONE),
                     coefficient=TAU,phases=range(6),offset=ZERO)}
    return roles


def check():
    roles = fixture()
    row = extract_event(roles)
    observed = {key.split('.')[1] for key in row.values}
    assert observed == set(VIEWS), set(VIEWS)-observed
    v = row.values
    product = roles['GT']['modes_left'] * roles['GT']['modes_right']
    assert product.to_pairing() == roles['GT']['target_left'] * roles['GT']['target_right']
    assert v['GT.aligned_modes.trace.coeff.0'] == product.trace.value.c[0]
    assert v['GT.anchored_cover.lo']==0 and v['GT.anchored_cover.hi']==1
    assert v['lift.denominator.vt_c']==2 and v['lift.translation.order']==1
    assert v['block.block_boundary.exit_fraction']==Fraction(1,3)
    assert v['block.region_transport.seed_image']<=v['block.region_transport.whole_cover']<=v['block.region_transport.per_digit_cover']
    assert v['G1.extension_point.identity'] is False and v['GT.target_modes.trace.coeff.0']==v['GT.native_trace.value.coeff.0']
    assert 'parent.denominator' in row.missing_inputs and 'parent.target_modes' in row.missing_inputs
    curve=roles['child']['curve']
    identity=extract({'curve':curve,'point':None,'center':None})
    assert identity.values['coordinate.identity'] and not identity.values['cm_shells.defined']
    # Note 76 gives two distinct registered lifts of the very same finite input.
    c=Curve.toy(79,3)
    seeds=[shared.cm_point(-2,-5),shared.cm_point(1,6)]
    same=[shared.reduce_point(c,s) for s in seeds]
    assert same[0]==same[1]
    pairs=[extract({'curve':c,'point':p,'lift':WeightedLift(*s,3)},
                   ['point_frame','local_tangent']) for p,s in zip(same,seeds)]
    assert {r.values['local_tangent.integral_residue'] for r in pairs}=={1,2}
    assert all(pairs[0].values[k]==pairs[1].values[k] for k in pairs[0].values if k.startswith('point_frame.'))
    # The schema is fitted once. Losing the registered lift on a new row leaves NaNs.
    import numpy as np
    import xgboost as xgb
    schema=columns(pairs)
    bare=extract({'curve':c,'point':same[0]},['point_frame','local_tangent'])
    data=matrix([*pairs,bare],schema)
    assert np.isnan(data[-1,schema.index('local_tangent.integral_residue')])
    dm=xgb.DMatrix(data,feature_names=schema,nthread=1)
    assert dm.num_row()==3 and dm.num_col()==len(schema)
    # Exercise the complete event, including all native extension-field coefficients.
    full=columns([row])
    assert xgb.DMatrix(matrix([row],full),feature_names=full,nthread=1).num_col()==len(full)
    print(f'{len(observed)}/{len(VIEWS)} views exercised. {len(full)} named columns in this fixture.')
    print('Identical public frames, opposite registered lift residues. XGBoost matrix checks passed.')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--list', action='store_true', help='show source notes and required inputs')
    if parser.parse_args().list:
        for name, spec in VIEWS.items():
            print(f'{name:24} {spec.note:14} {", ".join(spec.inputs)}')
    else:
        check()
