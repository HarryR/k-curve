"""Check both scalar actions and the cover. Run python3 -m notes.145_code.check_tori."""
from pathlib import Path
import json
import subprocess

from draft import Eis, EisensteinCover, SeededWalk


def fixtures(cover):
    periods = (cover.rho, cover.period, cover.pi)
    q, C = cover.rho.norm(), cover.modulus
    cases = []
    for t in (-1, 0, 1, 14, q, C-1, C+1):
        cases.append(Eis(t) % cover.period)
    for j in (1, 4, q, 97, 193, 1450):
        cases.append(pow(Eis(6, 3), j, cover.period))
    result = []
    for z in cases:
        k, a = cover.labels(z)
        t = cover.scalar_tick(k, a)
        P, Y = cover.points(z)
        common, outer, inner = cover.phases(z)
        phases = [[int(s*period.norm()) for s in turns[:2]]
                  for turns, period in zip((outer, common, inner), periods)]
        result.append(dict(t=t, k=k, a=a, ph=phases, z=[z.a, z.b], P=P, Y=Y))
    E, G = cover.pair.curve, cover.marks[0]
    return dict(states=result, points=[E.mul(k, G) for k in range(q)],
                lam=E.glv_lambda(), h=cover.labels(Eis(6, 3))[0])


CHECKS = """
const assert=require('node:assert/strict');
for(const [i,model] of models.entries()){
  const g=geometry(model), test=fixtures[i];
  for(const s of test.states)assert.deepEqual(g.state(s.t),s);
  assert.equal(g.h,test.states[7].t);
  assert.equal(power(g.h,g.q,g.C),test.states[9].t);
  const a=actionModel(g);
  assert.deepEqual(a.points,test.points);
  assert.equal(a.lambda,test.lam);
  assert.equal(g.h%g.q,test.h);
  assert.equal(new Set(a.points.map(P=>JSON.stringify(P))).size,g.q);
  assert.equal(a.roots.filter(n=>n===2).length,(g.q-1)/2);
  assert.equal(a.roots.filter(n=>n===1).length,0);
  assert.equal(a.roots.filter(n=>n===0).length,g.p-(g.q-1)/2);
  const images=new Set();
  for(let x=0;x<g.p;x++){
    const {image,derivative}=doubleX(x,g);
    images.add(image);
    assert.notEqual(derivative,0);
    assert.equal(a.roots[image],a.roots[x]);
    const factor=derivative*inverse(2,g.p)%g.p;
    assert.equal((image**3+g.b)%g.p,((x**3+g.b)%g.p)*factor*factor%g.p);
    for(const k of a.fibers[x]){
      assert.deepEqual([image,a.points[k][1]*factor%g.p],a.points[2*k%g.q]);
    }
  }
  assert.equal(images.size,g.p);
  for(const ks of a.fibers)if(ks.length)assert.equal(ks[0]+ks[1],g.q);
  assert.equal(a.cycle(1,test.h).length,g.q-1);
  assert.equal(a.partition(2).length,2);
  for(const m of [test.h,2,test.lam,g.q-1,1,3,5]){
    const periods=a.partition(m);
    const visited=new Set();
    assert.deepEqual(a.cycle(0,m),[0]);
    assert.equal(scale(m,null,g.p),null);
    for(const start of periods){
      const orbit=a.cycle(start,m);
      assert.equal(orbit.length*periods.length,g.q-1);
      const xs=new Set();
      for(const [i,k] of orbit.entries()){
        visited.add(k);
        const P=a.points[k],next=orbit[(i+1)%orbit.length];
        assert.equal(next,k*m%g.q);
        assert.deepEqual(scale(m,P,g.p),a.points[next]);
        xs.add(P[0]);
      }
      assert.equal(xs.size,orbit.length%2===0?orbit.length/2:orbit.length);
    }
    assert.equal(visited.size,g.q-1);
  }
  for(let t=0;t<g.C;t++){
    const k=t%g.q,a=t%g.p;
    assert.equal(g.crt(k,a),t);
    const x=g.phase(k,g.rho),y=g.phase(a,g.pi),d=g.phase(t,g.L);
    for(let j=0;j<2;j++)assert.equal(mod(g.p*x[j]-g.q*y[j],g.C),d[j]);
  }
  console.log(g.C,'phase pairs,',g.q,'scalar labels,',g.p,'x values,',
              test.states.length,'cover fixtures OK');
}
"""


if __name__ == '__main__':
    html = Path(__file__).with_name('three-tori.html').read_text()
    engine = html.split('<script id="geometry">')[1].split('</script>')[0]
    records = [fixtures(c) for c in (SeededWalk(3).cover, EisensteinCover.from_primes(1483, 1447))]
    subprocess.run(['node'], input=engine+'\nconst fixtures='+json.dumps(records)+';\n'+CHECKS,
                   text=True, check=True)
