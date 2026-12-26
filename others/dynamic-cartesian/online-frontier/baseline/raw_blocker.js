// Inner raw priority AVL: exact free-monoid differential test, not a full outer-window program.
// A literal string rather than a constant-size monoid reveals every order or projection error.
'use strict';
let state=0x5e7ac019;
function rand(n) {state^=state<<13; state^=state>>>17; state^=state<<5;return (state>>>0)%n}
const stats={steps:0,rotations:0,double:0,negativeLazy:0,changes:0,pure:0,queries:0,maxTreesize:0,fullChecks:0,hiddenEdits:0};
const INF=Infinity;
const prod=(x,y)=>x+y;
function check(ok){if(!ok) throw new Error("failed: "+JSON.stringify(stats))}
function leaf(k,d,x,s){
  let v={k,d,x,s,h:1,n:1,lo:k,hi:k,L:null,H:null,m:[INF,INF],a:[-INF,-INF],t:[0,0],p:['','','','']};
  v.m[d]=0;v.a[d]=x;v.p[1<<d]=v.p[3]=s;return v;
}
function add(v,d,z){
  if(v.m[d]===INF||!z)return;
  v.m[d]+=z;
  if(v.L){v.t[d]+=z;if(v.t[d]<0) stats.negativeLazy++}
  check(v.m[d]>=0);
}
function push(v){
  if(!v.L)return;
  for(let d=0;d<2;d++)if(v.t[d]){
    add(v.L,d,v.t[d]);add(v.H,d,v.t[d]);v.t[d]=0;
  }
}
function pull(v){
  let l=v.L,h=v.H, il=0,ih=0;check(!v.t[0]&&!v.t[1]);
  for(let d=0;d<2;d++){
    v.a[d]=Math.max(l.a[d],h.a[d]);
    v.m[d]=Math.min(l.m[d],h.m[d]);
    if(l.m[d]===v.m[d])il|=1<<d;
    if(h.m[d]===v.m[d])ih|=1<<d;
  }
  for(let b=0;b<4;b++)v.p[b]=prod(l.p[b&il],h.p[b&ih]);
}
function cross(v,d,c,z){
  if(v.a[d]<=c){add(v,d,z);return}
  if(!v.L)return;
  push(v);
  if(v.L.a[d]>c)cross(v.L,d,c,z);
  else {add(v.L,d,z);cross(v.H,d,c,z)}
  pull(v)
}
function expose(v){
  push(v);let l=v.L,h=v.H;
  for(let d=0;d<2;d++)cross(h,d,l.a[d],-1);
  return [l,h];
}
function join(l,h){
  if(!l||!h)return l||h;
  check(l.h<=h.h+1&&h.h<=l.h+1&&l.hi<h.lo);
  let v={L:l,H:h,a:[],m:[],t:[0,0],p:[],h:Math.max(l.h,h.h)+1,n:l.n+h.n,lo:l.lo,hi:h.hi};
  for(let d=0;d<2;d++)cross(h,d,l.a[d],+1);
  pull(v);return v;
}
function reb(l,h){
  if(!l||!h||Math.abs(l.h-h.h)<=1)return join(l,h);
  stats.rotations++;
  if(l.h>h.h){
    let [a,b]=expose(l);
    if(a.h>=b.h)return join(a,join(b,h));
    stats.double++;let [x,y]=expose(b);return join(join(a,x),join(y,h));
  }else{
    let [a,b]=expose(h);
    if(b.h>=a.h)return join(join(l,a),b);
    stats.double++;let [x,y]=expose(a);return join(join(l,x),join(y,b));
  }
}
function ins(v,u){
  if(!v)return u;
  if(!v.L)return v.k<u.k?join(v,u):join(u,v);
  let [l,h]=expose(v);
  return u.k< h.lo?reb(ins(l,u),h):reb(l,ins(h,u));
}
function erase(v,k){
  if(!v.L){check(v.k===k);return null}
  let [l,h]=expose(v);return k<h.lo?reb(erase(l,k),h):reb(l,erase(h,k));
}
function pure(v,k,s){
  if(!v.L){
    check(v.k===k);
    if(v.m[v.d])stats.hiddenEdits++;
    v.s=s;v.p[1<<v.d]=v.p[3]=s;return
  }
  push(v);pure(k<v.H.lo?v.L:v.H,k,s);pull(v);
}
function read(v,l,r,b){
  if(!v||v.lo>=r||v.hi<l)return '';
  if(l<=v.lo&&r>v.hi)return v.p[b&((v.m[0]===0?1:0)|(v.m[1]===0?2:0))];
  push(v);return prod(read(v.L,l,r,b),read(v.H,l,r,b))
}
function brute(list,l,r,b){
  let z='',m=[-INF,-INF];for(let {k,x,d,s} of list)if(x>m[d]){
    m[d]=x;if(l<=k&&k<r&&((1<<d)&b))z+=s;
  }
  return z
}
function audit(v,list,cc=[0,0]){
  let m=[INF,INF],a=[-INF,-INF];
  if(!v.L){
    check(v.k===list[0].k&&list.length===1);
    check(v.m[v.d]===list[0].cnt);
    return;
  }
  let lo=list.slice(0,v.L.n),hi=list.slice(v.L.n);
  for(let d=0;d<2;d++){
    let x=-INF;for(let e of lo) if(e.d===d)x=Math.max(x,e.x);
    for(let e of hi) if(e.d===d){if(e.x>x)break;e.cnt++}
  }
  push(v);audit(v.L,lo);audit(v.H,hi);
  for(let e of list) {m[e.d]=Math.min(m[e.d],e.cnt);a[e.d]=Math.max(a[e.d],e.x)}
  for(let d=0;d<2;d++)check(m[d]===v.m[d]&&a[d]===v.a[d]);
  for(let b=0;b<4;b++)check(v.p[b]===list.filter(e=>e.cnt===m[e.d]&&((1<<e.d)&b)).map(e=>e.s).join(''));
}
function test(rounds=50,steps=1600,N=140){
  for(let j=0;j<rounds;j++){
    const n=3+rand(N),keyLimit=3*n;
    let v=null,w=[],used=new Set(),uid=0;
    for(let i=0;i<steps;i++){
      stats.steps++;let op=rand(5),s=String(++uid)+'.';
      if(!w.length||(w.length<n&&op<2)){
        let k=rand(keyLimit);while(used.has(k))k=rand(keyLimit);
        used.add(k);
        let d=(j%6===0?0:rand(2));
        let x=(j%4===0?k:j%4===1?-k:(rand(4000)*keyLimit+k));
        let el={k,d,x,s};v=ins(v,leaf(k,d,x,s));w.push(el);w.sort((a,b)=>a.k-b.k);stats.changes++;
      }else if(op===2||op===0){
        let q=rand(w.length),k=w[q].k;
        v=erase(v,k);used.delete(k);w.splice(q,1);stats.changes++;
      }else{
        let t=w[rand(w.length)];pure(v,t.k,s);t.s=s;stats.pure++;
      }
      stats.maxTreesize=Math.max(stats.maxTreesize,w.length);
      check(!v?w.length===0:v.n===w.length);
      for(let mask=0;mask<4;mask++){
        let a=rand(keyLimit+1),b=rand(keyLimit+1);
        if(a>b)[a,b]=[b,a];
        check(read(v,a,b,mask)===brute(w,a,b,mask));
        check(read(v,0,keyLimit,mask)===brute(w,0,keyLimit,mask));
        stats.queries+=2
      }
      if(v&&i%71===0){audit(v,w.map(e=>({...e,cnt:0})));stats.fullChecks++}
    }
  }
  return stats;
}
console.log(JSON.stringify(test()));

