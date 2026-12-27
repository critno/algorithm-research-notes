// Exact finite checks of the two-forest reduction, independent of the dynamic algorithm.
// Run "node verify.mjs" in this directory. Node.js with BigInt support. No dependencies.
import assert from "node:assert/strict";
let state = 817213;
function rnd(n) {
  state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
  return Math.floor(state * n / 4294967296);
}
const cmp = ([x,y],[u,v]) => (x*v>u*y ? 1 : x*v===u*y ? 0 : -1);
const mid = ([x,y],[u,v]) => [x*v+u*y,2n*y*v];
function submasks(S) {
  const out=[];
  for(let x=S;;x=(x-1)&S) {out.push(x);if(!x)return out;}
}
const counts = {graphs:0,zeroWeights:0, simultaneous:0, forestPairs:0,
  equalAnchors:0, nontrivialUnknown:0, newPivots:0, endpointPivots:0, separatedPivots:0};
function check(n,a,w,edges) {
  const V=(1<<n)-1, sets=submasks(V);
  const W=[],F=[];
  let pos=0;for(let i=0;i<n;i++)if(w[i])pos|=1<<i;
  if(!pos)return;
  counts.graphs++; if(pos!==V)counts.zeroWeights++;
  for(const S of sets) {
    let x=0n,y=0n;
    for(let i=0;i<n;i++)if(S>>i&1){x+=a[i];y+=w[i];}
    for(const [i,j,c] of edges)if((S>>i&1)&&!(S>>j&1))x+=c;
    F[S]=x;W[S]=y;
  }
  const total=W[V];
  let P=1n;
  while(P<BigInt(64+3*n+edges.length+4*n+2*edges.length+3))P*=2n;
  // Minimum and maximum minimizers by direct evaluation of every cut.
  const extremes=([t,u])=>{
    let best,lo=V,hi=0;
    for(const S of sets) {
      const z=u*F[S]-t*W[S];
      if(best===undefined || z<best){best=z;lo=hi=S;}
      else if(z===best){lo&=S;hi|=S;}
    }
    assert.equal(u*F[lo]-t*W[lo],best);
    assert.equal(u*F[hi]-t*W[hi],best);
    return [lo,hi];
  };
  // Exact envelope by testing the closed optimality interval of every line.
  const active=[], times=[], memo=new Map();
  for(const S of sets) {
    let l=null,r=null,ok=true;
    for(const T of sets) {
      if(W[S]===W[T]) {if(F[S]>F[T]) {ok=false;break;}continue;}
      if(W[T]<W[S]) {
        const t=[F[S]-F[T],W[S]-W[T]];
        if(l===null||cmp(l,t)<0)l=t;
      } else {
        const t=[F[T]-F[S],W[T]-W[S]];
        if(r===null||cmp(r,t)>0)r=t;
      }
      if(l&&r&&cmp(l,r)>0){ok=false;break;}
    }
    if(ok) {
      active.push({S,l,r});
      if(l)times.push(l); if(l&&r&&cmp(l,r)<0)times.push(mid(l,r));
    }
  }
  const unique=times.sort(cmp).filter((x,i,h)=>!i||cmp(x,h[i-1]));
  const anchors=[[],[]];
  let lastHi=0,lastLo=0;
  for(const z of unique) {
    const [lo,hi]=extremes(z);
    assert.equal(lastHi&hi,lastHi);assert.equal(lastLo&lo,lastLo);
    lastHi=hi;lastLo=lo;
    const jump=(lo^hi)&pos;
    if(jump&(jump-1))counts.simultaneous++;
    for(const k of [1n,2n]) {
      if(3n*W[lo]>k*total||3n*W[hi]<k*total)continue;
      counts.separatedPivots++;
      assert(4n*W[lo]<=3n*total && 4n*W[hi]>=total);
      // Overapproximation. Include every possible integral witness near q,
      // and every possible omitted set of total weight <= W/(2P).
      for(const {S,l,r} of active) {
        if((l&&cmp(l,z)>0)||(r&&cmp(z,r)>0))continue;
        const diff=3n*W[S]-k*total;
        if((diff<0n?-diff:diff)*P**10n>3n*total) continue;
        for(const U of submasks(pos))if(2n*P*W[U]<=total){
          anchors[Number(k)-1].push({z,A:S&pos&~U,B:pos&~S&~U,U});
        }
      }
      // Fractional witnesses with exact q can omit a small symmetric difference.
      if(lo!==hi)for(const U of submasks(pos)){
        if((jump&~U)||2n*P*W[U]>total)continue;
        anchors[Number(k)-1].push({z,A:lo&pos&~U,B:pos&~hi&~U,U});
      }
    }
  }
  for(const p of anchors[0])for(const q of anchors[1]) {
    counts.forestPairs++;
    if(!cmp(p.z,q.z))counts.equalAnchors++;
    if(p.U||q.U)counts.nontrivialUnknown++;
    assert(cmp(p.z,q.z)<=0);
    const v=p.B&q.A;assert(v);
    // Enforce B1 off on branch 0, A2 on on branch 1 exactly.
    const branch0=sets.filter(S=>!(S&p.B)),branch1=sets.filter(S=>(S&q.A)===q.A);
    // max_{i in 0} min_{j in 1} (Fj-Fi)/(Wj-Wi) is their unique crossing.
    const key=p.B*(V+1)+q.A;
    let root=memo.get(key) || null;
    if(!root)for(const i of branch0) {
      let t=null;
      for(const j of branch1){
        assert(W[j]>W[i]);
        const z=[F[j]-F[i],W[j]-W[i]];
        if(!t||cmp(t,z)>0)t=z;
      }
      if(!root||cmp(t,root)>0)root=t;
    }
    memo.set(key,root);
    const [x,y]=root;
    const value=i=>F[i]*y-W[i]*x;
    const low=L=>L.reduce((i,j)=>value(i)<value(j)?i:j);
    const i=low(branch0),j=low(branch1);
    assert.equal(value(i),value(j));
    assert(5n*(total-2n*W[i])>=W[j]-W[i]&&5n*(2n*W[j]-total)>=W[j]-W[i]);
    assert(cmp(root,p.z)>=0&&cmp(root,q.z)<=0);
    const [l,h]=extremes(root);
    assert(4n*W[l]<=3n*total&&4n*W[h]>=total);
    if(cmp(root,p.z)&&cmp(root,q.z))counts.newPivots++;else counts.endpointPivots++;
  }
}
for(let s=0;s<1800;s++) {
  const n=3+rnd(5), a=[],w=[],edges=[];
  for(let i=0;i<n;i++) {
    a.push(BigInt(rnd(13)-6));
    w.push([0n,1n,1n,2n,3n,5n][rnd(6)]);
    for(let j=0;j<n;j++)if(i!==j&&!rnd(6))edges.push([i,j,BigInt(1+rnd(4))]);
  }
  check(n,a,w,edges);
}
// Force nontrivial forests on both sides with extremely small unresolved vertices.
// Equal slope totals at the target, an indifference interval, zero slopes and ties.
for(let s=0;s<36;s++) {
  const h=1n<<BigInt(150+s), w=[h,h,h,1n,1n,1n,0n],a=[],edges=[];
  const t=s%18 ? [-5n,2n,8n,-5n,2n,8n,2n] : [0n,0n,0n,0n,0n,0n,0n];
  for(let i=0;i<7;i++){
    a.push(t[i]*w[i]);
    for(let j=0;j<7;j++)if(t[i]>t[j]&&!rnd(3))edges.push([i,j,BigInt(1+rnd(5))]);
  }
  check(7,a,w,edges);
}
assert(counts.nontrivialUnknown && counts.newPivots && counts.equalAnchors);
console.log(JSON.stringify(counts,null,2));
