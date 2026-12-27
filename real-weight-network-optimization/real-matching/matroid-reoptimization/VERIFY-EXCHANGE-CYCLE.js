// Fixed-seed mathematical verifier of negative exchange-cycle legalization.
// Explicit support matrices and arrays, not the optimized HLD / sequence implementation.
let seed=0x271226;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
function tree(n){let e=[];for(let v=1;v<n;v++)e.push([v,rnd(v)]);return e;}
function pathSupport(n,base,other){
 let g=Array.from({length:n},()=>[]);base.forEach(([u,v],i)=>{g[u].push([v,i]);g[v].push([u,i]);});
 return other.map(([u,v])=>{let p=Array(n).fill(-1),pe=Array(n).fill(-1),q=[u];p[u]=u;for(let i=0;i<q.length;i++)for(const [z,e] of g[q[i]])if(p[z]<0){p[z]=q[i];pe[z]=e;q.push(z);}let s=new Set();for(let z=v;z!==u;z=p[z])s.add(pe[z]);return s;});
}
function findCycle(r,m,S,w){
 let edges=[];for(let e=r;e<m;e++){for(const f of S[0][e-r])edges.push([f,e,w[f]-w[e]]);for(const f of S[1][e-r])edges.push([e,f,0]);}
 let d=Array(m).fill(0),p=Array(m).fill(-1),last=-1;
 for(let it=0;it<m;it++){last=-1;for(const [u,v,c] of edges)if(d[u]+c<d[v]){d[v]=d[u]+c;p[v]=u;last=v;}}
 if(last<0)return null;for(let i=0;i<m;i++)last=p[last];let c=[last];for(let v=p[last];v!==last;v=p[v])c.push(v);c.reverse();return c;
}
let chops=0, eliminations=0, changes=0, instances=0;
function legalize(C,r,S,w){
 let alive=[new Set(C.filter(v=>v<r)),new Set(C.filter(v=>v>=r))], times=[new Map(),new Map()], tick=0;
 function gamma(v){return v<r?w[v]:-w[v];}
 function prefix(){let p=[],s=0;for(const v of C){s+=gamma(v);p.push(s);}if(!(s<0))throw Error('nonnegative cycle');return [p,s];}
 function rotate(){while(C[0]>=r)C.push(C.shift());}
 function support(s,u,v){return s===0?S[0][v-r].has(u):S[1][u-r].has(v);}
 rotate();
 const before=C.reduce((s,v)=>s+gamma(v),0);
 for(;;){
  let side=alive[0].size?0:alive[1].size?1:-1;if(side<0)break;
  let [P,W]=prefix(), row=-1;for(let i=0;i<C.length;i++)if(alive[side].has(C[i])&&(row<0||P[i]<P[row]))row=i;
  if(row<0)throw Error('missing active row');
  let next=(row+1)%C.length, target=-1;
  for(let j=0;j<C.length;j++){if(j===next||!alive[side].has(C[(j+C.length-1)%C.length]))continue;
   if(support(side,C[row],C[j])){target=j;break;}}
  if(target<0){alive[side].delete(C[row]);times[side].set(C[row],++tick);eliminations++;continue;}
  if(!alive[side].has(C[(target+C.length-1)%C.length]))throw Error('target inactive');
  let keep=[];for(let j=target;;j=(j+1)%C.length){keep.push(C[j]);if(j===row)break;}
  const kept=new Set(keep);
  for(const v of C)if(!kept.has(v)){alive[0].delete(v);alive[1].delete(v);times[0].delete(v);times[1].delete(v);}
  if(keep.length>=C.length)throw Error('not a proper shortcut');C=keep;rotate();prefix();chops++;
  // Invariant: every eliminated surviving row has no support to a current uneliminated column.
  for(let s=0;s<2;s++)for(let i=0;i<C.length;i++)if(times[s].has(C[i]))for(let j=0;j<C.length;j++)if(alive[s].has(C[(j+C.length-1)%C.length])&&support(s,C[i],C[j]))throw Error('elimination invariant');
 }
 // Surviving triangular certificates in order of eliminations.
 for(let s=0;s<2;s++)for(let i=0;i<C.length;i++)if(times[s].has(C[i])){
  if(!support(s,C[i],C[(i+1)%C.length]))throw Error('lost diagonal');
  for(let j=0;j<C.length;j++){let z=C[(j+C.length-1)%C.length];if(times[s].has(z)&&times[s].get(z)>times[s].get(C[i])&&support(s,C[i],C[j]))throw Error('not triangular');}
 }
 return C;
}
function isForest(n,edges){let p=Array.from({length:n},(_,i)=>i);function root(x){while(p[x]!==x)x=p[x];return x;}for(const [u,v] of edges){let a=root(u),b=root(v);if(a===b)return false;p[a]=b;}return true;}
for(let q=0;q<12000;q++){
 let n=3+rnd(20),r=n-1,m=r+1+rnd(4*n),G=[tree(n),tree(n)];
 for(let g of G)while(g.length<m){let u=rnd(n),v=rnd(n);if(u!==v)g.push([u,v]);}
 let S=G.map(g=>pathSupport(n,g.slice(0,r),g.slice(r))),w=Array.from({length:m},()=>rnd(41)-20),C=findCycle(r,m,S,w);
 if(!C)continue;instances++;let A=legalize(C,r,S,w),set=new Set(A),B=[];
 for(let e=0;e<m;e++)if((e<r)!==set.has(e))B.push(e);
 if(B.length!==r||G.some(g=>!isForest(n,B.map(e=>g[e]))))throw Error('invalid common basis');
 if(!(B.reduce((s,e)=>s+w[e],0)>w.slice(0,r).reduce((s,e)=>s+e,0)))throw Error('no improvement');changes++;
}
console.log('passed 12000 instances, negative cycles',instances,'legal improvements',changes,'shortcuts',chops,'eliminations',eliminations);