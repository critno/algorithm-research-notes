// 无向行图、两条顶点不交路及指定奇偶简单路
"use strict";
const ok=(x,msg="assertion")=>{if(!x)throw Error(msg);};
const tab=(n,f)=>Array.from({length:n},(_,i)=>f(i)), ids=n=>tab(n,i=>i);
const up=(a,b)=>tab(Math.max(0,b-a+1),i=>a+i), walk=(a,b)=>tab(Math.abs(a-b)+1,i=>a+Math.sign(b-a)*i);
const rev=a=>a.slice().reverse(), last=a=>a[a.length-1], key=a=>a.join(",");
const diff=(a,b)=>a.reduce((d,x,i)=>d+(x!==b[i]),0);
const hitCounts=new Map(), hit=x=>hitCounts.set(x,(hitCounts.get(x)||0)+1);
function edge(A,i,j){if(i===j||A[i].includes(j))return; A[i].push(j); A[j].push(i);}
function graph(n,E){let A=tab(n,()=>[]);for(const [i,j] of E)edge(A,i,j);return A;}
function rowGraph(Q){
  const A=tab(Q.length,()=>[]);
  for(let h=0;h<Q[0].length;h++){
    let map=new Map();
    Q.forEach((q,i)=>{
      let k=key(q.slice(0,h).concat(q.slice(h+1)));
      if(!map.has(k))map.set(k,[]);
      for(const j of map.get(k)){ A[i].push(j); A[j].push(i); }
      map.get(k).push(i);
    });
  }
  return A;
}
// Mask is a predicate on allowed vertices.
function region(A,s,allow=()=>true){
  const todo=[], par=new Map();
  if(allow(s)){par.set(s,null);todo.push(s);}
  for(const i of todo)for(const j of A[i])if(allow(j)&&!par.has(j)){par.set(j,i);todo.push(j);}
  return par;
}
function route(A,s,t,allow){
  const par=region(A,s,allow),P=[];
  if(par.has(t))for(let i=t;i!==null;i=par.get(i))P.push(i);
  return P.reverse();
}
// Two vertex-disjoint paths from two sources into a target set, or a one-vertex separator.
function twoLink(A,sources,targets,allow=()=>true){
  let s=2*A.length,t=s+1,G=tab(t+1,()=>[]);
  const add=(i,j,c=3)=>{
    let a={j,c,cap:c},b={j:i,c:0,cap:0}; a.back=b; b.back=a;
    G[i].push(a);G[j].push(b);
  };
  for(const i of ids(A.length))if(allow(i)){
    add(2*i,2*i+1,1);
    for(const j of A[i])if(allow(j))add(2*i+1,2*j);
  }
  for(const i of sources)add(s,2*i);
  for(const i of targets)add(2*i+1,t);
  const find=test=>{
    const todo=[s],par=new Map([[s,null]]);
    for(const i of todo)for(const a of G[i])if(test(a)&&!par.has(a.j)){par.set(a.j,a);todo.push(a.j);}
    return par;
  };
  for(let f=0;f<2;f++){
    let par=find(a=>a.c>0);
    if(!par.has(t)){
      let cut=ids(A.length).find(i=>par.has(2*i)&&!par.has(2*i+1));
      ok(f===1&&cut!==undefined,"no separator");return {cut};
    }
    for(let i=t;i!==s;){let a=par.get(i);a.c--;a.back.c++;i=a.back.j;}
  }
  const paths=tab(2,()=>{
    let par=find(a=>a.cap>a.c),p=[];
    for(let i=t;i!==s;){let a=par.get(i);a.c++;a.back.c--;i=a.back.j;if(i<s&&i%2===0)p.push(i/2);}
    return p.reverse();
  });
  return {paths};
}
// Return a simple path of the requested parity, or null. Odd cycles across a remote cut can be discarded.
function parityPath(A,s,t,want){
  let p=route(A,s,t); ok(p.length,"not connected");
  if((p.length-1)%2===want)return p;
  if(s===t)return null;
  const live=new Set(region(A,s).keys()),allow=i=>live.has(i);
  while(true){
    let par=region(A,s,allow),colors=new Map([[s,0]]),C=null;
    for(const [i,h] of par)if(h!==null)colors.set(i,1-colors.get(h));
    for(const [i] of par){
      let j=A[i].find(x=>colors.get(x)===colors.get(i));
      if(j===undefined)continue;
      let a=[i],b=[j];
      while(last(a)!==last(b)){a.push(par.get(last(a)));b.push(par.get(last(b)));}
      b.pop();C=a.concat(b.reverse());break;
    }
    if(!C)return null;
    let ans=twoLink(A,[s,t],C,allow);
    if(ans.paths){
      let [a,b]=ans.paths.map(z=>z.slice(0,1+z.findIndex(i=>C.includes(i))));
      if(a[0]!==s)[a,b]=[b,a];
      let i=C.indexOf(last(a)),j=C.indexOf(last(b));
      for(let d of [-1,1]){
        let q=a.slice();
        for(let h=(i+d+C.length)%C.length;h!==j;h=(h+d+C.length)%C.length)q.push(C[h]);
        q=q.concat(rev(b));if((q.length-1)%2===want){hit("odd cycle");return q;}
      }
      throw Error("odd cycle has even length");
    }
    let u=C.find(i=>i!==ans.cut);
    for(const i of region(A,u,i=>allow(i)&&i!==ans.cut).keys())live.delete(i);
    hit("remote odd cycle");
  }
}

// 第 3 节，分段拼接。传入段长、行图、目标行，可要求起始份。
// Rows are indexed from zero. Two copies are 2*i and 2*i+1. Gap p before run p is -p.
const rail=(i,j,c)=>walk(i,j).map(u=>2*u+c);
const around=(i,j,c)=>rail(i,j,c).concat(rail(j,i,c^1));
function ladder(lo,hi,i,c,j){
  if(i===j){ok(i===lo||i===hi);return around(i,i===lo?hi:lo,c);}
  if(i>j)return rev(ladder(lo,hi,j,c^1^((i-j)&1),i));
  const q=around(i,lo,c);c^=1;
  for(let h=i+1;h<j;h++){q.push(2*h+c,2*h+(c^1));c^=1;}
  return q.concat(around(j,hi,c));
}
function switchPieces(lo,hi,i,c,j){
  if(i<j)return [rev(ladder(lo,i,i,c,lo)),rev(ladder(i+1,hi,j,c^1,hi))];
  const zig=(list,end)=>list.flatMap((u,k)=>[2*u+(end^((list.length-k)&1)),2*u+(end^((list.length-k-1)&1))]);
  return [zig(up(lo,j-1),c).concat(rail(j,i,c)),zig(rev(up(i+1,hi)),c^1).concat(rail(i,j,c^1))];
}
function quotient(A,pi,n){
  let B=tab(n,()=>[]),lift=tab(n,()=>new Map());
  for(let i=0;i<A.length;i++)for(let j of A[i]){
    let x=pi[i],y=pi[j];if(x===y||lift[x].has(y))continue;
    B[x].push(y); lift[x].set(y,[i,j]);
  }
  return {B,lift};
}
function splice(lens,A,x,{phase=null,W=[],via=null}={}){
  const k=lens.length,lo=[],hi=[],seg=[];
  for(let [p,n] of lens.entries()){ok(n>0);lo.push(seg.length);for(let h=0;h<n;h++)seg.push(p);hi.push(seg.length-1);}
  const m=hi[0],n=last(hi),owners=Array(k).fill(null);
  ok(A.length===n+1&&region(A,0).size===A.length);
  let swap=null,warm=null;
  function reserve(p,i,c,j,d=c){
    ok(!owners[p]&&seg[i]===p&&seg[j]===p,"interval overlap");
    owners[p]={i,c,j,d}; if(c===d)return rail(i,j,c);
    ok(!swap&&p>0&&p<k-1,"invalid switch");swap={p,i,c,j};return ["R"];
  }
  function forward(start){
    let q=[];
    for(let p=start;p<k;p++){
      if(p)q.push(-p);let a=lo[p],b=hi[p],o=owners[p],c=0,r=b+1,u=b;
      if(o){
        if(o.c!==o.d){q.push("F");continue;}
        r=Math.min(o.i,o.j);u=Math.max(o.i,o.j);c=1^o.c^((r-a)&1);
      }else if(warm!==null&&seg[warm]===p)c=1^((warm-a)&1);
      else if(!p&&phase!==null)c=phase;
      for(let i=a;i<=b;i++){
        q.push(2*i+c);
        if(i<r||i>u){c^=1;q.push(2*i+c);}
      }
    }
    return q;
  }
  function finish(q,kind){
    if(swap){
      let {p,i,c,j}=swap,[a,b]=switchPieces(lo[p],hi[p],i,c,j);
      let f=q.indexOf("F"),r=q.indexOf("R");ok(f>=0&&r>=0);
      hit((r<f?"RF":"FR")+(i<j?"<":i===j?"=":">"));
      if(r<f){[r,f]=[f,r];a.reverse();b.reverse();}
      q=q.slice(0,f).concat(a,rev(q.slice(f+1,r)),b,q.slice(r+1));
    }
    ok(q.length===2*(n+1)+k-1&&new Set(q).size===q.length,"duplicates");
    for(let [h,t] of q.entries()){
      ok(Number.isInteger(t)&&t>=1-k&&t<=2*n+1,"token range");
      if(t<0){
        let a=q[h-1],b=q[h+1],p=-t;
        ok(a>=0&&b>=0&&key([a>>1,b>>1].sort((x,y)=>x-y))===key([hi[p-1],lo[p]]),"gap");
      }else if(h&&q[h-1]>=0){
        let u=q[h-1];ok((t^u)===1||((t^u)&1)===0&&A[u>>1].includes(t>>1),"edge "+u+"-"+t);
      }
    }
    if(phase!==null)ok(q[0]===phase||W.includes(q[0]>>1)&&(q[0]&1)===1,"start "+kind);
    if(x!==null)ok(last(q)===2*x,"end "+kind);
    hit(kind);return {q,kind};
  }
  if(x===null)return finish(forward(0),"no seam");
  if(phase===null||x>m||x===0){
    let {B,lift}=quotient(A,seg,k),P=route(B,k-1,seg[x]),part=P.map((p,h)=>[
      p,h?lift[P[h-1]].get(p)[1]:n,h+1<P.length?lift[p].get(P[h+1])[0]:x
    ]);
    let u=part.find(([p])=>p===0),c=0;
    if(u&&phase!==null)c=1^phase^(Math.min(u[1],u[2])&1);
    let back=part.flatMap(([p,i,j],h)=>reserve(p,i,c,j,h===part.length-1?0:c));
    return finish(forward(0).concat(back),"return");
  }
  let pi=ids(A.length).map(i=>i<=m?i:m+seg[i]),N=m+k-1;
  let {B:J,lift}=quotient(A,pi,N+1);
  // In the first run use all rungs, including intervals skipped by the paths.
  function follow(P,c,used,h,flip=null,omitLast=false){
    let q=[];
    for(let p=0;p<P.length-Number(omitLast);p++){
      let i=P[p];
      if(i<=m){
        let b=i;while(b<h&&!used.has(b+1))b++;
        q=q.concat(around(i,b,c));c^=1;
      }else{
        let a=p?lift[P[p-1]].get(i)[1]:n,b=p+1<P.length?lift[i].get(P[p+1])[0]:n;
        let d=c^Number(i===flip);q=q.concat(reserve(i-m,a,c,b,d));c=d;
      }
    }
    return q;
  }
  let result=k===1?{cut:m}:twoLink(J,[0,x],[m,N]);
  if(result.paths){
    let [a,b]=result.paths,used=new Set(a.concat(b));
    if(last(a)!==m)[a,b]=[b,a];
    let left=follow(a,a[0]?0:phase,used,m),right=follow(b,b[0]?0:phase,used,m);
    let q=left.concat(forward(1),rev(right));
    return finish(a[0]?rev(q):q,"two paths");
  }
  let t=result.cut;ok(x<=t&&t<=m);
  function extend(q){
    if(k===1)return q;
    let l=q.findIndex((u,h)=>u>=0&&(u>>1)===t&&q[h+1]===(u^1));
    ok(l>=0,"rung t");
    let c=q[l]&1,D=region(J,N,i=>i>m),b=[...D.keys()].find(i=>J[i].some(j=>j<=m)),a=J[b].find(j=>j<=m);
    ok(a>=t);let P=route(J,N,b,i=>i>m).concat(a);
    let back=follow(P,c^1,null,null,null,true),out=rail(t,a,c);
    for(let i=a+1,d=c;i<=m;i++){out.push(2*i+d,2*i+(d^1));d^=1;}
    hit("insert tail");
    return q.slice(0,l).concat(out,forward(1),back,rail(a,t,c^1),q.slice(l+2));
  }
  function fromPath(p){
    let P=p.map(i=>pi[i]);
    for(let h=0;h<P.length;h++)if(P[h]>m){
      let comp=region(J,P[h],i=>i>m),j=P.length-1;
      while(!comp.has(P[j]))j--;
      let u=route(J,P[h],P[j],i=>i>m);P=P.slice(0,h).concat(u,P.slice(j+1));h+=u.length-1;
    }
    let odd=phase^(P.filter(i=>i<=m).length&1),flip=odd?rev(P).find(i=>i>m):null;
    ok(flip!==undefined,"wrong parity");
    return finish(extend(follow(P,phase,new Set(P),t,flip)),flip===null?"same layer":"chord switch");
  }
  let p=via||parityPath(A,0,x,phase^1);
  if(p)return fromPath(p);
  ok(phase===1,"missing parity");
  let z=A[0].find(i=>i!==x&&W.includes(i));
  if(z!==undefined){
    if(z<=m){ok(z<=t&&(z&1));return finish(extend(ladder(0,t,z,1,x)),"other start");}
    warm=z;let q=extend(ladder(0,t,0,0,x)),h=q.indexOf(2*z+1);ok(q[h+1]===2*z);
    return finish(rev(q.slice(0,h+1)).concat(q.slice(h+1)),"rotate outside");
  }
  if(W.includes(x)&&A[0].includes(x)){
    if(t===x&&k===1)return finish(ladder(0,t,x,1,x),"border");
    if(t>x){
      let P=route(A,0,t,i=>i!==x);
      if(P.length){
        let h=P.findIndex(i=>i>x&&i<=m),g=h-1;while(P[g]>m)g--;
        let i=P[g],j=P[h];ok(i<x&&j<=t);
        if(g+1<h)return fromPath(up(0,i).concat(P.slice(g+1,h),walk(j,x)));
        ok((j-i)&1);
        let q=[2*x+1],c=1;
        for(let v of up(x+1,j).concat(up(i,x-1))){
          q=q.concat(around(v,v===j?t:v===i?0:v,c));c^=1;
        }
        q.push(2*x);return finish(extend(q),"even ring");
      }
    }
    if(k>1&&W.includes(n)){
      warm=n;let q=ladder(0,m,x,0,m).concat(forward(1)); // End of last row must be copy one.
      let gap=q.indexOf(1-k);for(let h=gap+1;h<q.length;h++)q[h]^=1;
      return finish(rev(q),"last start");
    }
  }
  if(k>1)ok(!route(A,0,n,i=>i!==t).length);
  if(A[0].some(i=>W.includes(i)))ok(A[0].filter(i=>W.includes(i)).every(i=>i===x)&&!route(A,0,n,i=>i!==x).length);
  hit("separation");return {q:null,cut:t};
}

// 原弧 ID、树检查、精确行列式与第 6 节的链顺序
function mk(N,r,V,E){
  let A=E.filter(a=>a.x!==a.y&&a.y!==r),inc=tab(N,()=>[]),out=tab(N,()=>[]),by=[];
  for(const a of A){ok(!by[a.id]&&V.includes(a.x)&&V.includes(a.y));inc[a.y].push(a);out[a.x].push(a);by[a.id]=a;}
  return {N,r,V,A,inc,out,by};
}
function digraph(n,E,r=0){return mk(n,r,ids(n),E.map(([x,y],id)=>({x,y,id})));}
const subgraph=(G,A)=>mk(G.N,G.r,G.V,A),blank=G=>tab(G.N,()=>-1);
function assign(q,h,id){let t=q.slice();t[h]=id;return t;}
function partial(G,L){let T=blank(G);for(const id of L){let a=G.by[id];ok(a&&T[a.y]===-1,"repeated head");T[a.y]=id;}return T;}
function pathVertices(G,P){
  let V=[G.r];for(const id of P){let a=G.by[id];ok(a&&a.x===last(V)&&!V.includes(a.y),"non-simple path");V.push(a.y);}
  return V;
}
function treePath(G,T,x){
  let P=[];
  while(x!==G.r){let a=G.by[T[x]];ok(a&&a.y===x&&P.length<G.V.length,"rooting");P.push(a.id);x=a.x;}
  return P.reverse();
}
function reach(G,s=G.r,avoid=new Set()){
  let found=new Map(),todo=[];
  if(!avoid.has(s)){found.set(s,[]);todo.push(s);}
  for(let u of todo)for(let a of G.out[u])if(!found.has(a.y)&&!avoid.has(a.y)){found.set(a.y,found.get(u).concat(a.id));todo.push(a.y);}
  return found;
}
const liveGraph=G=>reach(G).size===G.V.length;
function dependency(G){
  let R=[];for(let v of G.V)if(v!==G.r)R[v]=reach(G,G.r,new Set([v]));return R;
}
function clean(G){let R=dependency(G);return subgraph(G,G.A.filter(a=>R[a.y].has(a.x)));}
function detCount(G){
  let V=G.V.filter(v=>v!==G.r),m=V.length;
  let M=V.map(i=>V.map(j=>BigInt(i===j?G.inc[i].length:-G.inc[i].filter(a=>a.x===j).length)));
  if(!m)return 1n;
  let d=1n,sgn=1n;
  for(let i=0;i<m-1;i++){
    if(!M[i][i]){
      let u=up(i+1,m-1).find(j=>M[j][i]);if(u===undefined)return 0n;
      [M[i],M[u]]=[M[u],M[i]];sgn=-sgn;
    }
    for(let j=i+1;j<m;j++)for(let k=i+1;k<m;k++){
      let z=M[i][i]*M[j][k]-M[j][i]*M[i][k];ok(z%d===0n);M[j][k]=z/d;
    }
    d=M[i][i];
  }
  return sgn*M[m-1][m-1];
}
function verify(G,Q,P=[],label="list"){
  let want=detCount(G);
  ok(want===BigInt(Q.length),label+" count "+Q.length+" versus "+want);
  if(!Q.length)return Q;
  let seen=new Set();
  for(let [h,T] of Q.entries()){
    ok(T.length===G.N&&T[G.r]===-1&&!seen.has(key(T)),label+" duplicate");
    seen.add(key(T));
    for(let i=0;i<G.N;i++){
      if(!G.V.includes(i)||G.r===i)ok(T[i]===-1,label+" phantom");
      else treePath(G,T,i);
    }
    if(h)ok(diff(T,Q[h-1])===1,label+" non-pivot at "+h);
    else for(const id of P)ok(T.includes(id),label+" start");
  }
  return Q;
}
function merge(a,b){return a.map((x,i)=>{ok(x===-1||b[i]===-1,"overlap");return x===-1?b[i]:x;});}
function snake(Q,R){return Q.flatMap((t,i)=>(i%2?rev(R):R).map(u=>merge(t,u)));}
const listed=(T,H)=>T.map((x,i)=>H.includes(i)?x:-1);
function chain(G,H,D,project=a=>a.x){
  let Q=[blank(G)],rank=new Map(H.map((h,i)=>[h,i]));
  for(let i=H.length-1;i>=0;i--){
    let h=H[i],A=G.inc[h].filter(a=>a.id!==D[h]).map(a=>[a.id,rank.get(project(a))]);
    let carry=-1,ext=[];
    for(let row of Q){
      let j=i+1;while(j<H.length&&row[H[j]]===D[H[j]])j++;
      let L=A.filter(([id,x])=>x===undefined||x>=j).map(([id])=>id);
      if(carry!==-1){ok(L.includes(carry),"not monotone");L=[carry].concat(L.filter(id=>id!==carry));}
      for(let id of L){ext.push(assign(row,h,id));carry=id;}
    }
    Q=Q.map(row=>assign(row,h,D[h])).concat(ext.reverse());
  }
  return Q;
}
function branchChain(G,M,U,B,s,t,D,fromB=null){
  const low=M.slice(1,s+1),high=M.slice(s+1),all=low.concat(high),arms=U.concat(B);
  const u=chain(G,U,D).map(q=>merge(q,listed(D,B))),b=chain(G,B,D).map(q=>merge(q,listed(D,U)));
  const V=rev(u).concat(b.slice(1)),A=G.A.filter(a=>arms.includes(a.x)&&low.includes(a.y));
  const head=fromB?fromB.map(q=>listed(q,arms)).concat(u.slice(1)):rev(V);
  ok(head.length===V.length&&key(last(head))===key(V[0]));
  let order=allowed=>chain(G,all,D,a=>arms.includes(a.x)?M[allowed(a.id)?t:s]:a.x);
  let K=order(()=>false),H=chain(G,high,D),j=H.findIndex(q=>high.slice(0,t-s).some(h=>q[h]!==D[h]));
  function done(q){return verify(G,q,fromB?D.filter(x=>x>=0&&all.includes(G.by[x].y)):[],"branches");}
  if(s===0||s===t||j<0){hit("independent");return done(snake(head,K));}
  const J=H.slice(j),tau=new Map(),active=(a,q)=>a.some(h=>q[h]!==D[h]);
  for(let {x,id} of A){
    let relevant=U.includes(x)?q=>!active(U.slice(0,U.indexOf(x)+1),q):q=>active(B.slice(0,B.indexOf(x)+1),q);
    let z=V.findIndex(relevant)+1;
    ok(V.every((v,h)=>relevant(v)===Boolean(z&&h+1>=z)),"threshold");
    if(z)tau.set(id,z);
  }
  if(fromB)ok(j===1);
  let Q=snake(K.slice(0,j),fromB||j%2?head:V);
  for(let h=1;h<=V.length;h++){
    const selected=id=>tau.has(id)&&tau.get(id)<=h&&tau.get(id)%2===h%2;
    let group;
    if(h%2)group=order(selected).slice(j);
    else{
      let L=chain(G,low,D,a=>selected(a.id)?M[0]:low.includes(a.x)?a.x:M[s]).slice(1);
      group=snake(L,J);
      hit(group.length?"even increment":"empty increment");
    }
    Q=Q.concat(group.map(T=>merge(T,V[h-1])));
    if(h<V.length)Q=Q.concat(rev(group).map(T=>merge(T,V[h])));
  }
  hit(fromB?"fixed arm origin":"layer groups");
  if(fromB)ok(key(Q[0])===key(fromB[0]));
  return done(Q);
}

// 第 1、2 节，缩并、乘积、换根、接缝与行的两份
function contract(G,arcs){
  let C=partial(G,arcs),root=ids(G.N);
  for(let v of G.V)while(C[root[v]]>=0)root[v]=G.by[C[root[v]]].x;
  let J=mk(G.N,root[G.r],G.V.filter(v=>C[v]===-1),
    G.A.filter(a=>C[a.y]===-1).map(a=>({...a,x:root[a.x]})));
  return {J,root,lift:q=>merge(q,C),drop:q=>q.map((x,i)=>C[i]===-1?x:-1),project:P=>P.filter(id=>J.by[id])};
}
function splitDominated(G,S,w){
  let I=mk(G.N,w,S,G.A.filter(a=>S.includes(a.y)&&a.y!==w));
  let O=mk(G.N,G.r,G.V.filter(y=>!S.includes(y)||y===w),
    G.A.filter(a=>!S.includes(a.y)||a.y===w).map(a=>S.includes(a.x)?{...a,x:w}:a));
  hit("domination");
  return {I,O};
}
function liftCopy(Q,e,f){
  let revNext=false,out=[];
  for(let q of Q){
    if(q[e.y]===f.id){
      let other=assign(q,e.y,e.id);out.push(...(revNext?[other,q]:[q,other]));revNext=!revNext;
    }else{out.push(q);revNext=false;}
  }
  hit("parallel");return out;
}
function simplifyEdge(G,e){
  return subgraph(G,G.A.filter(a=>a.id!==e.id));
}
function setParent(G,f){
  return subgraph(G,G.A.filter(a=>a.y!==f.y||a.id===f.id));
}
function auxiliary(G,e,f){
  if(f.x===G.r)return null;
  let H=mk(G.N,e.y,G.V,G.A.filter(a=>a.y!==e.y).concat({id:f.id,x:f.x,y:G.r}));
  return liveGraph(H)?H:null;
}
const hardPart=(G,e,Q)=>Q.map(q=>assign(assign(q,G.r,-1),e.y,e.id));
const projected=(hard,f,a)=>assign(assign(hard[0],a.y,a.id),f.y,f.id);
function seam(G,e,f,B){
  let H=auxiliary(G,e,f);
  if(!H)return {hard:[],X:null};
  ok(B&&last(pathVertices(G,B))===f.x);
  let P=reach(H).get(f.x),V=pathVertices(H,P),W=pathVertices(G,B);
  let j=V.findIndex(v=>W.includes(v)),i=W.indexOf(V[j]);ok(i>0&&j>0);
  let path=P.slice(0,j).concat(B.slice(i),f.id,B.slice(0,i-1));
  let hard=hardPart(G,e,solve(H,path));
  hit("seam");return {hard,X:projected(hard,f,G.by[B[i-1]])};
}
function stitch(G,e,f,Q,{hard=[],X=null,phase=null,W=[],drop=null,via=null}={}){
  let lens=[],rows=[],gaps=[[]],inside=false;
  for(let q of Q){
    if(q[e.y]===f.id){
      if(!inside){inside=true;lens.push(0);}
      lens[lens.length-1]++;rows.push(q);
    }else{
      if(inside){inside=false;gaps.push([]);}
      last(gaps).push(q);
    }
  }
  ok(inside&&(!gaps[0].length||phase===null));
  let x=X===null?null:rows.findIndex(t=>key(t)===key(X));ok(x===null||x>=0,"bad seam");
  let A=rowGraph(rows),starts=ids(rows.length).filter(i=>W.every(id=>rows[i].includes(id)));
  let res=splice(lens,A,x,{phase,W:phase===1&&W.length?starts:[],via});
  if(!res.q)return {Q:null,A,rows,lens,cut:rows[res.cut],X,hard,starts};
  let q=res.q,result=gaps[0].slice(),pos=[0];
  for(let len of lens)pos.push(last(pos)+len);
  for(let [i,u] of q.entries()){
    if(u<0){
      let list=gaps[-u];result=result.concat((q[i-1]>>1)===pos[-u]?rev(list):list);
    }else{
      let T=rows[u>>1];result.push((u&1)?T:assign(T,e.y,e.id));
      if(drop&&(u>>1)===rows.length-1&&q[i+1]===(u^1)){result.push(drop);drop=null;hit("insert dropped");}
    }
  }
  ok(!drop);
  if(hard.length)ok(diff(last(result),hard[0])===1,"unmatched seam");
  return {Q:result.concat(hard)};
}
function attempt(G,e,Q,P=[],B=null,drop=null){
  let f=G.by[last(Q)[e.y]],first=Q.find(t=>t[e.y]===f.id);
  let link=seam(G,e,f,B||treePath(G,first,f.x));
  return stitch(G,e,f,Q,{...link,phase:P.includes(f.id)?1:null,W:P,drop});
}
function getBlocks(A){
  let lo=0,hi=0,L=[];
  for(let i=1;i<A.length;i++){
    for(let j of A[i-1])hi=Math.max(hi,j);
    if(hi===i){
      let col=new Map([[lo,0]]),bip=true,todo=[lo];
      for(let u of todo)for(let v of A[u])if(lo<=v&&v<=i){
        if(!col.has(v)){col.set(v,1-col.get(u));todo.push(v);}
        else if(col.get(v)===col.get(u))bip=false;
      }
      L.push({lo,hi,bip});lo=i;
    }
  }
  ok(lo===A.length-1,"block order");return L;
}
const recursion=[Infinity];
function guarded(G,mode,fn){
  let score=2*(G.A.length+G.V.length)+(mode==="circle"?1:mode==="binary"?-1:0);
  ok(score<last(recursion),"induction cycle "+mode);recursion.push(score);hit(mode);
  try{return fn();}finally{recursion.pop();}
}

// 第 4 节，带标记的参考弧归纳
function reference(G,ids){
  let succ=new Map(),heads=new Set(),unused=new Set(G.V);
  for(let id of ids){
    let a=G.by[id];ok(a&&!succ.has(a.x)&&!heads.has(a.y),"bad reference");
    succ.set(a.x,a);heads.add(a.y);
  }
  ok(heads.size+1===G.V.length);
  function trace(v){
    let path=[];
    while(unused.delete(v)&&succ.has(v)){let a=succ.get(v);path.push(a.id);v=a.y;}
    return path;
  }
  let R=trace(G.r),C=[];while(unused.size)C.push(trace(unused.values().next().value));
  return {R,C};
}
function binary(G,L,anchor=G.r){
  return guarded(G,"binary",()=>{
    ok(G.V.every(v=>G.inc[v].length<=2));
    let {R,C}=reference(G,L),W=pathVertices(G,R),h=W.indexOf(anchor);ok(h>=0);
    let Q=binaryStep(G,L,R,C,anchor);
    verify(G,Q,R,"reference");
    let T=Q[0],marked=reach(G,anchor,new Set(W.slice(0,h)));
    for(let c of C){
      ok(c.filter(a=>!T.includes(a)).length===1,"cycle gap");
      for(let id of c){let v=G.by[id].y;if(marked.has(v))ok(pathVertices(G,treePath(G,T,v)).includes(anchor),"marked subtree");}
    }
    return Q;
  });
}
function binaryStep(G,L,R,C,anchor){
  if(G.V.length===1)return [blank(G)];
  let e=G.out[G.r].find(a=>!L.includes(a.id));
  if(!e){
    let c=contract(G,[R[0]]);hit("reference shrink");
    return binary(c.J,c.project(L),c.root[anchor]).map(c.lift);
  }
  let f=G.by[L.find(id=>G.by[id].y===e.y)],D=simplifyEdge(G,e),v=e.y;
  if(f.x===G.r)return liftCopy(binary(D,L,anchor),e,f);
  let good=liveGraph(D),Q=good?binary(D,L,anchor):null,H=auxiliary(G,e,f);
  if(!H){ok(good);return stitch(G,e,f,Q,{phase:1}).Q;}
  let circ=C.find(c=>c.includes(f.id));
  let mark=!circ?H.r:good?G.r:anchor===G.r?H.r:anchor;
  let hard=hardPart(G,e,binary(H,L,mark));
  if(!good){hit("forced circle door");return hard;}
  let a;
  if(!circ){
    a=G.by[R.find(id=>id!==f.id&&!hard[0].includes(id))];hit("reference shortcut");
  }else{
    let vertices=circ.map(id=>G.by[id].y);
    a=G.by[reach(D).get(v).find(id=>vertices.includes(G.by[id].y))];hit("marked circle");
  }
  ok(a&&a.y!==v);
  let X=projected(hard,f,a);ok((diff(X,Q[0])&1)===0);
  let answer=stitch(G,e,f,Q,{phase:1,hard,X});ok(answer.Q,"reference seam");
  return answer.Q;
}

// 第 5 节，单圈端点奇偶调节
const afterGap=(C,id)=>C.slice(C.indexOf(id)+1).concat(C.slice(0,C.indexOf(id)));
const missing=(C,q)=>C.filter(id=>!q.includes(id));
function circle(G,R,C){
  return guarded(G,"circle",()=>{
    ok(pathVertices(G,R).every(v=>G.inc[v].length<=2));
    let Q=circleStep(G,R,C);verify(G,Q,[],"parity");
    ok(missing(C,Q[0]).length===1&&missing(R,Q[0]).length%2===0,"circle endpoint");
    return Q;
  });
}
function circleStep(G,R,C){
  let J=clean(G),gap=C.find(id=>!J.by[id]);
  if(gap!==undefined){
    hit("dead reference");let w=G.by[gap].y,S=C.map(id=>G.by[id].y),{I,O}=splitDominated(G,S,w);
    return snake(solve(I,afterGap(C,gap)),solve(O,R));
  }
  if(J.A.length<G.A.length)return circle(J,R,C);
  if(G.V.every(v=>G.inc[v].length<=2))return binary(G,R.concat(C));
  let W=pathVertices(G,R),e=G.out[G.r].find(a=>W.includes(a.y)&&a.id!==R[0]);
  if(e){
    let D=simplifyEdge(G,e),f=G.by[R.find(id=>G.by[id].y===e.y)];
    if(f.x===G.r)return liftCopy(circle(D,R,C),e,f);
    let link=seam(G,e,f,R.slice(0,R.indexOf(f.id)));
    let entries=D.A.filter(a=>W.includes(a.x)&&!W.includes(a.y));
    function entryPath(a){
      let gap=C.find(id=>G.by[id].y===a.y);
      return R.slice(0,W.indexOf(a.x)).concat(a.id,afterGap(C,gap));
    }
    function join(Q){
      ok(missing(C,Q[0]).length===1);
      let d=missing(R,Q[0]).length%2,via=null;
      if(link.X){
        let j=Q.findIndex(T=>key(T)===key(link.X));ok(j>=0);
        via=parityPath(rowGraph(Q),0,j,d);
        if(!via)return null;
      }
      hit(d?"switch to root shortcut":"keep reference");return stitch(G,e,f,Q,{...link,phase:1^d,via}).Q;
    }
    if(!link.X){hit("empty triangle seam");return join(solve(D,entryPath(entries[0])));}
    let Q=solve(D,[]),blocks=getBlocks(rowGraph(Q));
    if(blocks.length===1){
      let a=missing(C,link.X).length!==1?entries[0]:entries.find(a=>C.some(id=>G.by[id].y===a.y&&link.X.includes(id)));
      ok(a,"two entry points");hit("biconnected triangle");
      let answer=join(solve(D,entryPath(a)));ok(answer);return answer;
    }
    let t=blocks[0].hi,T=Q[t];hit("triangle cut");
    for(let side of [Q.slice(0,t),rev(Q.slice(t+1))]){
      let order;
      if(missing(C,side[0]).length===1)order=side[0]===Q[0]?Q:rev(Q);
      else{
        for(let q of side){
          let lost=missing(C,q);if(lost.length!==1)continue;
          let P=treePath(D,q,D.by[lost[0]].x);
          if(P.some(id=>!T.includes(id))){order=solve(D,P);hit("extreme standard");break;}
        }
      }
      ok(order,"no standard endpoint");let answer=join(order);if(answer)return answer;
    }
    throw Error("missing parity at both ends");
  }
  if(G.out[G.r].length===1&&R.length){
    let c=contract(G,[R[0]]);return circle(c.J,R.slice(1),C).map(c.lift);
  }
  let d=G.out[G.r].find(a=>!W.includes(a.y));ok(d,"no root exit");
  let D=simplifyEdge(G,d),Q=liveGraph(D)?circle(D,R,C):null,f=G.by[C.find(id=>G.by[id].y===d.y)];
  if(Q&&(Q[0][d.y]!==f.id||last(Q)[d.y]!==f.id)){
    hit("arbitrary entry");return attempt(G,d,Q).Q;
  }
  let H=auxiliary(G,d,f),P=afterGap(C,f.id).concat(f.id,R);
  let hard=hardPart(G,d,solve(H,P));if(!Q){hit("only door");return hard;}
  let j=G.by[missing(C,Q[0])[0]].y,a=G.by[Q[0][j]],X=projected(hard,f,a);
  hit("circle seam");let answer=stitch(G,d,f,Q,{phase:1,hard,X});ok(answer.Q,"circle seam");
  return answer.Q;
}

// 第 7、8 节，主归纳。solve(G,P) 是入口。
function cutArms(L,T,P){
  let K=clean(L),c=contract(K,K.V.filter(v=>K.inc[v].length===1).map(v=>K.inc[v][0].id));
  let G=c.J,V=pathVertices(G,c.project(P)),out=G.out.map(l=>l.filter(a=>T[a.y]===a.id).map(a=>a.y));
  function arm(s){
    let list=[s];while(out[last(list)].length){ok(out[last(list)].length===1);list.push(out[last(list)][0]);}
    return list;
  }
  ok(out[G.r].length===2);
  let U=arm(V[1]),B=arm(out[G.r].find(x=>x!==V[1]));
  ok(key(V)===key([G.r].concat(U,B)),"projected arms");
  return {U,B,c};
}
function solve(G,P=[]){
  return guarded(G,"general",()=>{
    ok(liveGraph(G));pathVertices(G,P);
    return verify(G,solveStep(G,P),P,"general");
  });
}
function solveStep(G,P){
  if(G.V.length===1)return [blank(G)];
  let J=clean(G);if(J.A.length<G.A.length){hit("prune");return solve(J,P);}
  for(let a of G.A){
    let b=G.inc[a.y].find(e=>e.id!==a.id&&e.x===a.x);
    if(b){
      let [e,f]=P.includes(a.id)?[b,a]:[a,b];
      return liftCopy(solve(simplifyEdge(G,e),P),e,f);
    }
  }
  let fixed=G.V.filter(v=>G.inc[v].length===1).map(v=>G.inc[v][0].id);
  if(fixed.length){
    hit("compress");let c=contract(G,fixed);return solve(c.J,c.project(P)).map(c.lift);
  }
  let dep=dependency(G);
  for(let w of G.V)if(w!==G.r&&dep[w].size<G.V.length-1){
    let S=G.V.filter(v=>!dep[w].has(v)),{I,O}=splitDominated(G,S,w);
    return snake(solve(I,P.filter(id=>I.by[id])),solve(O,P.filter(id=>O.by[id])));
  }
  let V=pathVertices(G,P);P=P.slice();
  while(true){
    let a=G.out[last(V)].find(e=>!V.includes(e.y));if(!a)break;
    V.push(a.y);P.push(a.id);
  }
  let e=G.out[G.r].find(a=>a.id!==P[0]);ok(e,"no extra root arc");
  let v=e.y,b=V.indexOf(v),D=simplifyEdge(G,e),Q=solve(D,P),f=G.by[last(Q)[v]];
  if(!P.includes(f.id)){hit("single start");return attempt(G,e,Q,P).Q;}
  let first=attempt(G,e,Q,P);if(first.Q){hit("first splice");return first.Q;}
  ok(b>=2&&first.hard.length);
  if(V.length<G.V.length){
    hit("nonspanning obstruction");
    let X=first.X,z=key(treePath(G,X,f.x)),other=first.rows.find(T=>key(treePath(G,T,f.x))!==z);
    if(other){
      hit("other root path");let ans=attempt(G,e,Q,P,treePath(G,other,f.x));ok(ans.Q);return ans.Q;
    }
    if(first.lens.length===1&&P.every(id=>last(Q).includes(id))){
      let ans=stitch(G,e,f,rev(Q),{hard:first.hard,X,phase:1,W:P});
      if(ans.Q){hit("opposite start");return ans.Q;}
    }
    let arms=G.V.filter(h=>!V.includes(h)).sort((a,b)=>V.indexOf(G.by[X[a]].x)-V.indexOf(G.by[X[b]].x));
    ok(arms.length===2&&Q.length===3&&v===last(V),"unresolved nonspanning case");
    let [a,u]=arms,s=V.indexOf(G.by[X[a]].x),t=V.indexOf(G.by[X[u]].x);
    hit("two exterior leaves");return branchChain(G,V,[u],[a],s,t,X);
  }
  hit("spanning obstruction");
  let end=last(Q),j=Q.findIndex(q=>q[v]!==f.id&&diff(q,end)===1);
  if(j>=0){
    if(j===Q.length-2)return attempt(G,e,Q.slice(0,-1),P,null,end).Q;
    hit("rotate end");return attempt(G,e,Q.slice(0,j+1).concat(rev(Q.slice(j+1))),P).Q;
  }
  if(V.slice(b+1).every(h=>G.inc[h].length<=2)){
    hit("binary suffix");
    let H=auxiliary(G,e,f),R=P.slice(b),C=P.slice(0,b-1).concat(f.id);
    let HQ=circle(H,R,C),hard=hardPart(G,e,HQ),a=G.by[missing(C,HQ[0])[0]],X=projected(hard,f,a);
    let ans=stitch(G,e,f,Q,{hard,X,phase:1});ok(ans.Q,"binary seam");return ans.Q;
  }
  let L=setParent(D,f),Q0=solve(L,P),blocks=getBlocks(rowGraph(Q0));
  let nb=blocks.find(c=>!c.bip);ok(nb&&nb.lo>0,"first non-bipartite block");
  let T=Q0[nb.lo],{U,B,c}=cutArms(L,T,P);
  if(U.includes(c.root[v])){
    let row=first.rows.find(q=>treePath(G,q,f.x).some(id=>{
      let a=c.J.by[id];return a&&B.includes(a.x)&&U.includes(a.y);
    }));
    ok(row,"no path through second arm");hit("arm seam");
    let ans=attempt(G,e,Q,P,treePath(G,row,f.x));ok(ans.Q,"arm seam");return ans.Q;
  }
  ok(c.root[v]===G.r,"triangle in bipartite side");
  if(first.lens.length>1){T=first.cut;({U,B,c}=cutArms(L,T,P));hit("second cut");}
  let s=V.indexOf(G.by[T[B[0]]].x),M=V.slice(0,b+1);
  ok(s>=0&&s<b&&G.by[T[U[0]]].x===v);
  if(G.inc[v].length===2){
    hit("rooted arms");return branchChain(G,M,U,B,s,b,T,Q.slice(0,1+Q.findIndex(q=>key(q)===key(T))));
  }
  let ext=M.slice(s+1).concat(U),outside=listed(T,G.V.filter(i=>!ext.includes(i)));
  let tail=chain(D,ext,T).slice(1).map(q=>merge(q,outside));
  let Z=Q0.slice(0,1+Q0.findIndex(q=>key(q)===key(T))).concat(tail);
  verify(D,Z,P,"reordered D");ok(last(Z)[v]!==f.id);hit("extended arm");
  return attempt(G,e,Z,P).Q;
}

// 分段例。仅 trial 的行编号从 1 开始，撇号表示第 1 份。
// Only the specified graphs are tested. Vertices in these calls are one-based.
function trial(name,lens,E,x,W=[],via=null,phase=1,display=false){
  let edges=E.map(e=>e.map(x=>x-1)),n=0;
  for(let len of lens){for(let i=1;i<len;i++)edges.push([n+i-1,n+i]);n+=len;}
  let {q,kind,cut}=splice(lens,graph(n,edges),x===null?null:x-1,{phase,W:W.map(x=>x-1),via:via&&via.map(x=>x-1)});
  let fmt=t=>t<0?"g"+(-t):String(1+(t>>1))+(t&1?"'":"");
  return [name,kind||"cut "+(cut+1),q?.length||0,display?q?.map(fmt).join(" "):""];
}
function testsZip(){return [
 trial("boundary",[1],[],1),
 trial("single",[5],[],5),
 trial("simple cutoff",[5],[],2,[1,2]),
 trial("no seam",[1,2,1],[[1,2],[3,4]],null),
 trial("return through first",[4,3,2],[[8,2],[3,6]],7,[],null,1,true),
 trial("opposite entry",[4,3,2],[[8,2],[3,6]],5,[],null,1,true),
 trial("point switch",[4,1,2],[[6,2],[3,5]],5,[],null,1,true),
 trial("split sources",[4,2,1],[[1,6],[5,7]],2),
 trial("overlap b=m",[2,1],[[1,3]],2),
 trial("hard double chord",[5,4,3,1],[[1,11],[12,4],[3,8],[7,2],[4,13]],2,[],[1,11,12,4,3,8,7,2],1,true),
 trial("swapped double chord",[5,4,3,1],[[1,11],[12,4],[3,7],[8,2],[4,13]],2,[],[1,11,12,4,3,7,8,2],1,true),
 trial("reserve first",[5,3,1],[[1,8],[6,2],[4,9]],2,[],[1,8,7,6,2],1,true),
 trial("same row chord",[5,3,1],[[1,7],[7,2],[4,9]],2,[],[1,7,2],1,true),
 trial("forward chord",[5,3,1],[[1,6],[8,2],[4,9]],2,[],[1,6,7,8,2],1,true),
 trial("non-trivial ear",[7,2,1],[[6,8],[8,10],[1,3]],2),
 trial("shift start",[6,1],[[1,4],[5,7]],2,[1,2,4]),
 trial("outside rotate",[5,3,1],[[1,6],[4,9]],2,[1,6]),
 trial("end border",[4],[[1,4]],4,[1,4]),
 trial("crossing edge",[6,2],[[1,4],[5,7]],2,[1,2]),
 trial("last vertex",[5,3],[[4,6]],2,[1,2,8]),
 trial("triangle behind cut",[5,3],[[4,6],[6,8]],2,[1,2]),
 trial("odd target",[5],[[2,4]],5,[],null,0)
];}

// 支链例。还包括普通额外根弧和支链弧同时进入低段。
function checkLayer(name,p,s,t,a,b,extras,fix=false){
  let M=ids(p+1),U=up(p+1,p+a),B=up(p+a+1,p+a+b);
  const chainEdges=(h,V)=>V.map((j,i)=>[i?V[i-1]:h,j]);
  let base=chainEdges(0,M.slice(1)).concat(chainEdges(t,U),chainEdges(s,B));
  let G=digraph(p+a+b+1,base.concat(extras)),T=partial(G,ids(base.length));
  let fromB=fix?rev(chain(G,B,T)).map(row=>merge(row,listed(T,M.concat(U)))):null;
  if(fix&&Array.isArray(fix))fromB=fix.map(i=>fromB[i]);
  let Q=branchChain(G,M,U,B,s,t,T,fromB);
  ok(M.every(h=>T[h]===Q[0][h]));
  return [name,Q.length,detCount(G).toString(),Q[0].slice(1)];
}
function testsChain(){return [
 checkLayer("low root",3,2,3,1,1,[[0,2],[0,3],[4,5],[5,4],[4,2]]),
 checkLayer("odd and even",4,2,3,2,2,[[0,2],[0,3],[0,4],[4,3],[4,2],[2,1],[8,5],[6,5],[6,7],[8,7],[6,8],[5,1],[6,2],[8,2],[7,1]]),
 checkLayer("high threshold empty",4,2,3,1,1,[[4,1],[0,4],[6,5],[5,6],[5,2]]),
 checkLayer("s=0",3,0,3,1,1,[[0,3],[5,4],[4,5]],true),
 checkLayer("s=t",3,2,2,1,1,[[0,3],[5,4],[4,5],[4,1]]),
 checkLayer("fixed start",3,2,3,1,2,[[0,3],[5,1],[6,4],[4,5],[4,5],[4,6],[6,5],[4,2],[6,2],[3,2],[2,1]],true)
];}

// 指定路径与根弧删去后的接缝例
function obstacle(name,n,E,P,assertHit=null){
  hitCounts.clear();let G=digraph(n,E),Q=solve(G,P);
  let hits=Object.fromEntries(hitCounts);
  if(assertHit)ok(hits[assertHit],"missing "+assertHit);
  return [name,Q.length,Q[0],hits];
}
function obList(){
 let stem=[[0,1],[1,2],[2,3],[3,4],[4,5]];
 let rootArms=stem.concat([[0,2],[4,1],[1,5],[5,3],[5,4],[4,3]]);
 return [
 ["product",6,[[0,5],[5,1],[1,3],[3,2],[0,2],[1,2],[2,1],[1,4],[3,4],[4,3],[4,2],[4,1]],ids(4)],
 ["binary suffix",6,stem.concat([[0,2],[2,4],[4,1],[5,3],[1,5]]),ids(5)],
 ["two exterior leaves",6,[[0,1],[1,2],[2,3],[0,3],[3,2],[4,1],[2,4],[4,5],[5,4],[1,5]],ids(3)],
 ["rooted arms",6,rootArms,ids(5)],
 ["arms and extra",6,rootArms.concat([[3,2]]),ids(5)],
 ["arm seam",6,stem.concat([[0,2],[4,1],[0,5],[5,3],[5,4],[4,3],[5,1]]),ids(5)]
 ];
}

// 把某个小图的解换成另一份通过 verify 的排列，用来检验归纳对端点次序的依赖。
function override(orderG,order,callback){
  const code=G=>JSON.stringify([G.N,G.V,G.r,G.A.map(a=>[a.id,a.x,a.y])]);
  const old=solveStep;let count=0;
  solveStep=function(G,P){
    if(code(G)===code(orderG)){count++;return verify(G,order,P,"injected order");}
    return old(G,P);
  };
  try{let ans=callback();ok(count>0,"no invocation");return ans;}
  finally{solveStep=old;}
}
function nonSpanTest(){
  let [name,n,old,P]=obList()[2],E=old.concat([[2,1]]);
  let G=digraph(n,E),H=auxiliary(G,G.by[3],G.by[2]);
  let path=[[0,6,9],[0,8,9],[10,8,9],[10,6,9],[5,6,9],[5,6,7],[10,6,7],[0,6,7]];
  let Q=path.map(([v,a,b])=>[2,v,4,-1,a,b]);
  return override(H,Q,()=>obstacle(name,n,E,P,"two exterior leaves"));
}
function highTests(){
  let [,n,E,P]=obList()[4],G=digraph(n,E),D=simplifyEdge(G,G.by[5]);
  let codes=["000","010","001","011","021","110","111","121"];
  let T=codes.map(([v,a,b])=>[-1,0,[1,11][v],[2,8,10][a],[3,9][b],7]);
  const run=(name,h)=>override(D,[partial(G,P)].concat(h.map(i=>T[i])),()=>obstacle(name,n,E,P,name));
  return [run("extended arm",[0,1,5,6,7,4,3,2]),run("rotate end",[0,2,4,7,6,5,1,3])];
}

// 参考圈及根路例
function refExamples(){
 const cycle=[[0,1],[1,2],[3,4],[4,5],[5,3]];
 return [
 ["nonbipartite",6,cycle.concat([[0,2],[2,1],[0,3],[2,3],[1,4]]),[0,1],[2,3,4]],
 ["circle on two arms",6,cycle.concat([[0,2],[2,1],[2,3],[1,5],[4,3],[5,4]]),[0,1],[2,3,4]],
 ["circle on one arm",6,[[0,1],[1,2],[2,3],[4,5],[5,4],[0,2],[2,1],[2,4],[5,3],[3,4],[3,5]],[0,1,2],[3,4]],
 ["multiple entries",4,[[1,2],[2,3],[3,1],[0,1],[0,2],[0,3],[3,2]],[],[0,1,2]],
 ["parallel reference",6,cycle.concat([[0,1],[0,3],[2,3],[1,4]]),[0,1],[2,3,4]],
 ["empty hard part",6,cycle.concat([[0,2],[0,3],[2,3],[1,4]]),[0,1],[2,3,4]],
 ];
}
function testRef(){
 let G=digraph(8,[[0,1],[1,2],[3,4],[4,3],[5,6],[6,7],[7,5],[0,2],[0,3],[1,6],[3,7],[7,4],[5,1]]);
 hitCounts.clear();let L=binary(G,ids(7),1);
 let tests=[["marked reference",L.length,L[0],Object.fromEntries(hitCounts)]];
 for(let [name,n,E,R,C] of refExamples()){
   hitCounts.clear();let Q=circle(digraph(n,E),R,C);
   tests.push([name,Q.length,Q[0],Object.fromEntries(hitCounts)]);
 }
 return tests;
}

// 两个强制选择不同块端点的例子
function forcedCircularTests(){
 let tests=[];
 for(let [name,n,E,R,C] of refExamples().slice(1,3)){
   let G=digraph(n,E),D=simplifyEdge(G,G.by[5]),Q=solve(D,[]);
   let orders=R.length===2?[3,2,4,5,1,0]:[5,4,3,2,1,0];
   const custom=orders.map(i=>Q[i]),old=solveStep;let count=0;
   solveStep=function(G,P){
     if(!P.length&&G.r===D.r&&G.N===D.N&&G.A.length===D.A.length&&G.A.every(a=>D.by[a.id]===a)){
       count++;return verify(G,custom,P,"circular test");
     }return old(G,P);
   };
   try{
     hitCounts.clear();let path=circle(G,R,C);ok(count&&hitCounts.has(R.length===2?"extreme standard":"switch to root shortcut"));
     tests.push([name,path.length,path[0],Object.fromEntries(hitCounts)]);
   }finally{solveStep=old;}
 }
 return tests;
}

// 统一执行与断言
// 只运行固定的小例子。每个 full 或 reference 项右侧的数是生成树总数。
function runTests(){
  hitCounts.clear();
  const patterns=testsZip();
  const methods=Object.fromEntries(hitCounts);
  const expect=["return","same layer","cut 5","no seam","return","return","return","two paths","two paths",
    "chord switch","chord switch","chord switch","chord switch","chord switch","same layer","other start",
    "rotate outside","border","even ring","last start","cut 2","same layer"];
  ok(patterns.length===expect.length&&patterns.every((x,i)=>x[1]===expect[i]),"unexpected splice");
  for(let dir of ["FR","RF"])for(let cmp of ["<","=",">"])ok(methods[dir+cmp]>0,"uncovered switch");
  const layer=testsChain(),ref=testRef().concat(forcedCircularTests());
  const full=obList().map(a=>obstacle(...a));
  full.push(nonSpanTest(),...highTests());
  const leaf=digraph(5,[[0,1],[1,2],[2,3],[3,4],[0,4],[4,3],[3,2],[2,1]]);
  let q=solve(leaf,ids(4));ok(q.length===5&&key(rowGraph(q).map(n=>n.length))==="1,2,2,2,1");
  let label=digraph(3,[[1,1],[2,1],[1,2],[2,0],[2,0],[1,0],[0,2]],1);
  let p=solve(label,[2,4]);ok(p[0][0]===4);
  let root=solve(digraph(1,[[0,0]]));ok(root.length===1);
  const counts=x=>x.map(a=>a[1]);
  ok(key(counts(layer))==="14,378,9,6,6,84");
  ok(key(counts(ref))==="22,15,18,18,9,10,10,18,18");
  ok(key(counts(full))==="15,20,11,14,17,33,14,17,17");
  return {splices:patterns.length,branches:counts(layer),reference:counts(ref),
          full:counts(full),boundary:[q.length,p.length,root.length],twoChords:patterns[9][3]};
}
const report=runTests();
if(typeof console==="object"&&console.log)console.log(report);
