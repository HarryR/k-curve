"""Run python3 -m notes.186_code.check_visual with Node.js available."""
import json
from pathlib import Path
from subprocess import check_output

from draft import SeededWalk, WittAction
from draft.frobenius_phase import FrobeniusPhase
from .action import model


def check():
    html = Path(__file__).with_name('coupling.html').read_text()
    source = html.split('<script id="algebra">')[1].split('</script>')[0]
    source += """
    for(const h of [1,2,3,4])
      for(const id of ['L','J','R','turn','CM','weak','square'])
        for(const k of [0,1,2,3,7,97,9409])
          for(const carried of [true,false]){
            const state=experiment(id,h,k,carried)
            console.log(JSON.stringify({h,id,k,carried,...state},
              (_,x)=>typeof x==='bigint'?Number(x):x))
          }
    """
    curve = SeededWalk(3).cover.pair.curve
    actions = {}
    for h in (1,2,3,4):
        # FrobeniusPhase starts at depth two. Reduce those actions for h=1.
        F = model(FrobeniusPhase.paired(curve,max(h,2))[0])
        L = WittAction.shear(F)
        R = WittAction(F,((0,-1),(1,-1)))
        Z = F.base.side.root
        M = WittAction(F,((1,97),(0,1)))
        actions[h] = dict(L=L,J=WittAction(F,((0,-1),(1,0))),R=R,
                          turn=R*L*R.inverse(),CM=WittAction(F,((Z,0),(0,Z))),
                          weak=M,square=M*L*M.inverse())
    rows = check_output(['node','-e',source],text=True).splitlines()
    for row in rows:
        r = json.loads(row)
        h,k = r['h'],r['k']
        m = 97**h
        M = actions[h][r['id']]
        A = M**k
        observer = A.transport_row() if r['carried'] else (1,0)
        assert [x%m for x in observer] == r['row']
        assert [x%m for pair in A.matrix for x in pair] == r['A']
        def digits(B):
            return 0 if r['carried'] else sum(B.matrix[0][1]%97**i != 0 for i in range(1,h+1))
        assert r['current'] == digits(A)
        assert r['remaining'] == 97**(h-digits(A))
        assert r['history'] == (digits(M) if k else 0)
    print(len(rows),'visualizer cases matched WittAction')


if __name__ == '__main__':
    check()
