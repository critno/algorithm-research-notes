// Recurrence validation, not the asymptotic suffix-tree implementation.
// Run: node test-hook-index.js
let seed=0x271828;const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
function test(S){
 const n=S.length,L=(i,j)=>{let z=0;while(i+z<n&&j+z<n&&S[i+z]===S[j+z])z++;return z}
 const root={dep:0,ch:new Map()},leaves=[]
 for(let i=0;i<n;i++){let a=root;for(let j=i;j<n;j++){let x=S[j];if(!a.ch.has(x))a.ch.set(x,{dep:a.dep+1,ch:new Map()});a=a.ch.get(x)}let z={i,dep:a.dep,ch:new Map()};a.ch.set(-1,z);leaves[i]=z}
 function dfs(a){if(a.i!==undefined){a.ks=[a.i];a.rep=a.i;return}a.ks=[];for(let c of a.ch.values()){dfs(c);a.ks.push(...c.ks);if(!a.hc||c.ks.length>a.hc.ks.length)a.hc=c}a.rep=a.hc.rep}dfs(root)
 function seg(s,q){if(!s||q===0)return null;return s.g.find(g=>g.u<q&&q<=g.v)??null}
 function lift(g,t,limit=-Infinity,budget=Infinity){
   let add=0,y=null;
   for(let j=g.up.length-1;j>=0;j--){let x=g.up[j];if(x&&x.max<=t&&x.min>limit&&x.sum+add<budget){add+=x.sum;y=x.tail;g=x.dest}}
   return {g,add,y}
 }
 function Trace(s,v,t){if(!s)return {v,root:v,depth:0,st:[]};if(t<=s.h)return Trace(s.par,v,t);
 let T=Trace(s.par,v,s.h),r=T.root,d=T.depth,g=seg(s,r);if(!g||r-g.k>t)return T
 let x=lift(g,t);let r2=x.g.r,d2=d+x.add+x.g.w;
 return {v,root:r2,depth:d2,st:[...T.st,{s,t,g,before:r,db:d,after:r2,da:d2}]} }
 function Stop(T,l){if(T.v<=l)return[T.v,0];if(T.root>l)return[T.root,T.depth];let st=T.st.find(x=>x.after<=l);if(!st)throw Error("missing step");let x=lift(st.g,st.t,l),g=x.g,y=x.y??st.before,d=st.db+x.add;if(g.k<=l)return[y,d];if(g.r<=l){let [a,c]=Stop(g.T,l);return[a,d+1+c]}return[g.r,d+g.w]}
 function K(T,k){if(!k)return T.v;if(k>T.depth)return-1;let st=T.st.find(x=>x.da>=k);let rem=k-st.db,x=lift(st.g,st.t,-Infinity,rem),g=x.g;rem-=x.add;if(rem===1)return g.k;if(rem<=g.w)return K(g.T,rem-1);throw Error("bad K")}
 function build(a,par,h){let s={p:a.rep,par,h,g:[]};for(let j=0;j<n;j++){let k=-1;for(let i of a.ks)if(i+h<=j&&j<i+L(a.rep,i))k=Math.max(k,i);if(k<0)continue;let g=s.g.at(-1);if(g&&g.k===k&&g.v===j)g.v++;else s.g.push({u:j,v:j+1,k,up:[]})}
 for(let g of s.g){g.T=Trace(par,g.k,h);g.r=g.T.root;g.w=g.T.depth+1;let nx=seg(s,g.r);if(nx){if(nx.u>=g.u)throw Error("cycle");g.up.push({dest:nx,max:g.r-nx.k,min:g.r,sum:g.w,tail:g.r});for(let z=1;;z++){let a=g.up[z-1],b=a?.dest.up[z-1];if(!b)break;g.up.push({dest:b.dest,max:Math.max(a.max,b.max),min:Math.min(a.min,b.min),sum:a.sum+b.sum,tail:b.tail})}}}
 let c=a;while(c){if(c.i!==undefined){c.stage=s;break};for(let b of c.ch.values())if(b!==c.hc)build(b,s,c.dep);c=c.hc}}
 build(root,null,0)
 function brute(p,v,t){let ch=[v];while(v>0){let k=v-1;while(k>=0&&v-k>Math.min(t,L(p,k)))k--;if(k<0)break;ch.push(k);v=k}return ch}
 for(let it=0;it<1000;it++){let p=rnd()%n,v=rnd()%(n+1),t=rnd()%(n-p+1),l=rnd()%(v+1),s=leaves[p].stage,ch=brute(p,v,t),T=Trace(s,v,t);if(T.root!==ch.at(-1)||T.depth!==ch.length-1)throw Error(JSON.stringify({S,p,v,t,ch,root:T.root,depth:T.depth}));let stop=0;while(stop+1<ch.length&&ch[stop+1]>l)stop++;let z=Stop(T,l);if(z[0]!==ch[stop]||z[1]!==stop)throw Error(JSON.stringify({S,p,v,t,l,ch,z,stop}));let k=rnd()%(ch.length+2),got=K(T,k);if(got!==(ch[k]??-1))throw Error(JSON.stringify({S,p,v,t,k,ch,got}))}
}
for(let n=1;n<=50;n++)for(let i=0;i<10;i++){let a=1+rnd()%6;test(Array.from({length:n},()=>rnd()%a))}
console.log("500,000 optimized binary-lifting+cached-trace tests passed.");
