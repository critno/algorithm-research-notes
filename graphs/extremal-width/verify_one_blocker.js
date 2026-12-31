// Exact-rational global upper bound for the three separator exponents.
const D=1n<<23n, T=256n, B=10n**15n, DD=12n*1000n*D*D, d=7n;
const scale = Number(D);
const assert=p=>{if(!p)throw Error("Certificate did not finish");};
function unit(n,z){
 let a=n-z,b=n+z,ap=a,bp=b,v=0n;
 for(let i=0;i<21;i++){v+=(2n*ap*B)/(bp*BigInt(2*i+1));ap*=a*a;bp*=b*b;}
 return [v,v+22n];
}
const table=Array.from({length:Number(T)+1},(_,i)=>unit(T+BigInt(i),T));
function lg(n,z){
 assert(n>0n&&z>0n);
 let k=0n;
 while(n<z){n*=2n;k--;}
 while(n>=2n*z){z*=2n;k++;}
 let A=T*(n-z),j=A/z,t=A%z;
 let i=Number(j),[al,ah]=table[i],[bl,bh]=table[i+1];
 let low=((z-t)*al+t*bl)/z;
 let high=((z-t)*ah+t*bh+z-1n)/z+(B+8n*T*T-1n)/(8n*T*T);
 const [el,eh]=table[Number(T)];
 return k>=0n?[low+k*el,high+k*eh]:[low+k*eh,high+k*el];
}
const pos=x=>x>0n?x:0n;
function Q(s,u,v){
 let w=D-u-v,L=1000n*D-s;
 return [(3n*v+4n*w)*L,(6n*u+3n*v+4n*w)*L,(6n*(u+v)+4n*w)*L,12n*D*s];
}
function invalid(l,r){
 if(l[1]+l[2]>D||l[3]+l[4]+l[5]>D)return true;
 let sl=317n*D+3n*l[0];
 let qmax=[Q(sl,l[1],l[2])[0],Q(sl,r[1],l[2])[1],Q(sl,r[1],r[2])[2]];
 return qmax.some((x,i)=>x*D<12n*D*sl*l[i+3]);
}
function check(l,r,P,mask){
 let Z=P.slice(0,4).reduce((a,b)=>a+b,0n)+2n*P.slice(4).reduce((a,b)=>a+b,0n);
 let W=P.map(p=>-lg(p,Z)[0]);
 let shift=[0,1,2].map(i=>2n*W[i+4]-W[i]-W[3]);
 let acc=shift.reduce((t,w,i)=>t+w*(w>0n?r[i+3]:l[i+3]),0n);
 let A=pos(D-r[3]-r[4]),C=pos(D-r[3]-r[5]),S=pos(D-r[3]-r[4]-r[5]),U=D**d;
 let F=[A**d+C**d-S**d,A**d+d*r[4]*A**(d-1n),C**d+d*r[5]*C**(d-1n)];
 let logs=F.map(f=>f>=U?null:lg(U-pos(f),U)[1]);
 let vertices=[[l[1],l[2]],[l[1],r[2]],[r[1],l[2]],[r[1],r[2]]];
 for(let u of [l[1],r[1]])if(D-u>=l[2]&&D-u<=r[2])vertices.push([u,D-u]);
 for(let v of [l[2],r[2]])if(D-v>=l[1]&&D-v<=r[1])vertices.push([D-v,v]);
 vertices=vertices.filter(([u,v])=>u+v<=D);
 let fail=0;
 for(let si of [l[0],r[0]]){
  let s=317n*D+3n*si,qS=12n*D*s,M=null;
  for(let [u,v] of vertices){
   let q=Q(s,u,v), val=q.reduce((m,x,i)=>m+(x?x*(7n*W[i]+12n*lg(x,DD)[1]):0n),0n);
   if(M===null||val>M)M=val;
  }
  for(let k=0;k<3;k++)if(mask&(1<<k)&&logs[k]!==null){
   let top=D*M+7n*qS*acc+2n*D*qS*logs[k];
   if(top>=0n)fail|=1<<k;
  }
 }
 return fail;
}
// Floating reference choices only; verifier uses their positive integer rounding.
function witness(l,r){
 let [s,u,v,a,b,c]=l.map((x,i)=>Number(x+r[i])/(2*scale));
 s=.317+.003*s; let w=1-u-v;
 let q=[(v/4+w/3)*(1-s),(u/2+v/4+w/3)*(1-s),((u+v)/2+w/3)*(1-s),s];
 let x=[a,b,c].map((v,i)=>Math.min(v,Math.max(0,q[i]/s)));
 let t=x.reduce((u,v)=>u+v,0);
 if(t>1)x=x.map(v=>v/t);
 return [...x.map((v,i)=>q[i]-s*v),s*(1-x.reduce((u,v)=>u+v,0)),...x.map(v=>s*v)].map(v=>BigInt(Math.max(1,Math.round(v*1e8))));
}
let leaves=0,n=0,depthmax=0;
function visit(l,r,mask,depth){
 n++;
 if(invalid(l,r))return;
 let fail=check(l,r,witness(l,r),mask);
 if(!fail){leaves++;depthmax=Math.max(depthmax,depth);return;}
 assert(depth<90);
 let S=r.map((x,i)=>Number(x-l[i])*[.006,1,.7,1.3,1,1][i]),i=S.indexOf(Math.max(...S));
 let M=(l[i]+r[i])/2n, R=r.slice(), L=l.slice();
 assert(M>l[i]&&M<r[i]);R[i]=M;L[i]=M;
 visit(l,R,fail,depth+1);visit(L,r,fail,depth+1);
}
visit(Array(6).fill(0n),Array(6).fill(D),7,0);
console.log("PASS", {leaves,n,depthmax});
