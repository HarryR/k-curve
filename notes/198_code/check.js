// Run node notes/198_code/check.js. Exercise the viewer math without browser dependencies.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const html = fs.readFileSync(__dirname + '/geodesic.html','utf8');
const ctx = new Proxy({}, {get:()=>()=>{}});
const element = () => ({
  children:[], selectedIndex:0, value:0, clientWidth:620, clientHeight:400,
  getContext:()=>ctx, setAttribute(){}, append(b){this.children.push(b)}
});
const nodes = {};
const document = {createElement:element, getElementById(id){
  assert.ok(html.includes('id="'+id+'"'));
  return nodes[id]??=element();
}};
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0]+ `
for(const [i,{M:[a,b,c,d],m,n}] of configs.entries()){
 assert.equal(a*d-b*c,1);
 select(i);
 const seen=new Set();
 for(let j=0;j<624;j++){
  const x=m*j%624,y=n*j%624;
  assert.equal(((d*x-b*y)%624+624)%624,13*j%624);
  assert.equal(((-c*x+a*y)%624+624)%624,16*j%624);
  seen.add(x+','+y);
 }
 assert.equal(seen.size,624);
 go(0);$('jump').onclick();assert.equal(step,208);
 $('half').onclick();assert.equal(step,520);
 for(const tilt of [-30,0,30]){
  $('tilt').value=tilt;
  for(const shrink of i===2?[0,50,100]:[0]){
   $('shrink').value=shrink;rebuild();
   const b=13*(1-shrink/100),a=Math.sqrt(425-b*b);
   for(let j=0;j<=624;j++){
    const t=tau*j/624,L=Math.sqrt(425);
    const [x,y,z]=project(m*t,n*t,a,b,tilt*tau/360);
    const f=2*L*L/(x*x+y*y+z*z+L*L);
    // Inverse stereographic projection and inverse y,w rotation.
    const w=L*(1-f),s=Math.sin(tilt*tau/360),c=Math.cos(tilt*tau/360);
    assert.ok(Math.hypot(f*x-a*Math.cos(m*t),c*f*y+s*w-a*Math.sin(m*t),
       f*z-b*Math.cos(n*t),-s*f*y+c*w-b*Math.sin(n*t))<1e-10);
   }
  }
 }
 console.log('verified',m,n);
}
`, {document,window:{},assert,console,clearInterval});
