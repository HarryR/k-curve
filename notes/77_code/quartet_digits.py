"""Project an actual shared-frame solution set onto two successive ternary digits."""
from itertools import combinations, product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "notes/76_code"))
from shared_tangent import masks_from_edges, orbit
from sextic_relations import solutions
from partial_phase import sextic_prefix_mask
from two_level_trial import G, POWERS, digits, transport
from draft import Curve, Eis, Frame
from draft.eisenstein import ZERO, W
from draft.eis_canon import fold_step, IDENTITY_FOLD


def project(coefficient, vertex, assignments):
    return {transport(digits(coefficient), state[vertex], ZERO) for state in assignments}


def check():
    curve = Curve.toy(79,3)
    seed = Eis(-2,-5)
    c = 2*W**2
    refs = (G, curve.mul(curve.scalar_ev(seed),G), curve.mul(curve.scalar_ev(c),G),
            curve.mul(-2*pow(1-curve.scalar_ev(W**2),-1,97)%97,G))
    obs = {e:orbit(curve,curve.add(refs[e[0]],refs[e[1]])) for e in combinations(range(4),2)}
    masks = masks_from_edges(curve,refs,obs)
    ac = solutions(4,{(0,2):masks[0,2]})
    five = solutions(4,{e:m for e,m in masks.items() if e!=(2,3)})
    six = solutions(4,masks)
    word = Frame.from_xy(curve,refs[3]).address()
    assert len(word)>1
    mask = sextic_prefix_mask(curve,fold_step(IDENTITY_FOLD,word[0]),refs[3])
    with_prefix = [v for v in five if v[3] in mask]

    c_early = project(c,2,ac)
    assert len(c_early)==2 and len({d for d,e in c_early})==1
    assert project(c,2,five)=={digits(c)}
    assert len(project(seed,1,five))==2
    assert project(seed,1,with_prefix)==project(seed,1,six)=={digits(seed)}
    # Direct reduction of the complete rotated word is the independent digit oracle.
    for a,b in product(range(3),repeat=2):
        coeff = Eis.from_tau(a,b)
        for k,v in enumerate(POWERS):
            assert transport(digits(coeff),k,ZERO)==digits(v*coeff)
    print("C, single edge then five edges:",sorted(c_early),sorted(project(c,2,five)))
    print("B, five edges then marked D prefix:",sorted(project(seed,1,five)),
          sorted(project(seed,1,with_prefix)))


if __name__ == '__main__':
    check()
