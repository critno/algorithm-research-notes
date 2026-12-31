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
// At p0=1/50 use a rational upper bound on exp(-75/686).
const p=75n,q=686n, ed=24n*q**4n, eu=ed+24n*p*q**3n+12n*p*p*q*q+4n*p**3n*q+p**4n;
const K=6n*lg(49n,50n)[1]+lg(56n,50n)[1]+(21n*B+1371n)/1372n;
const pos=x=>x>0n?x:0n;
function Q(s,u,v){
 let w=D-u-v,L=1000n*D-s;
 return [(3n*v+4n*w)*L,(6n*u+3n*v+4n*w)*L,(6n*(u+v)+4n*w)*L,12n*D*s];
}
function invalid(l,r){
 if(l[1]+l[2]>D||l[3]+l[4]+l[5]>D)return true;
 let sl=320n*D+l[0];
 let qmax=[Q(sl,l[1],l[2])[0],Q(sl,r[1],l[2])[1],Q(sl,r[1],r[2])[2]];
 return qmax.some((x,i)=>x*D<12n*D*sl*l[i+3]);
}
function check(l,r,P,mask){
 let Z=P.slice(0,4).reduce((a,b)=>a+b,0n)+2n*P.slice(4).reduce((a,b)=>a+b,0n);
 let W=P.map(p=>-lg(p,Z)[0]);
 let shift=[0,1,2].map(i=>2n*W[i+4]-W[i]-W[3]);

 let A=pos(D-r[3]-r[4]),C=pos(D-r[3]-r[5]),S=pos(D-r[3]-r[4]-r[5]),U=D**d;
 let f=A**d+C**d-S**d;
 let F=[eu*f+(eu-ed)*d*r[4]*(A**(d-1n)-S**(d-1n)),eu*f+(eu-ed)*d*r[5]*(C**(d-1n)-S**(d-1n)),eu*(A**d+d*r[4]*A**(d-1n)),eu*(C**d+d*r[5]*C**(d-1n))];
 U*=eu;
 let logs=F.map(f=>f>=U?null:lg(U-pos(f),U)[1]);
 let zz=pos(D-l[3]-l[4]-l[5]), L=eu-ed, z5=zz**5n,z6=zz**6n;
 let a5=A**5n,a6=A**6n,c5=C**5n,c6=C**6n;
 let xa=pos(a6-z6),xc=pos(c6-z6);
 let pA=42n*L*l[4]*pos(a5-z5),pC=42n*L*l[5]*pos(c5-z5);
 let rates=[
  [7n*eu*pos(a6+c6-z6)+pA,7n*ed*xa+pA,pos(7n*eu*(c6-z6)-42n*L*r[4]*z5)],
  [7n*eu*pos(a6+c6-z6)+pC,pos(7n*eu*(a6-z6)-42n*L*r[5]*z5),7n*ed*xc+pC],
  [eu*(7n*a6+42n*l[4]*a5),eu*42n*l[4]*a5,0n],
  [eu*(7n*c6+42n*l[5]*c5),0n,eu*42n*l[5]*c5]
 ];
 let acc=rates.map((row,k)=>logs[k]===null?0n:row.reduce((t,num,i)=>{
   let m=num*D*B/(U-F[k]), slope=7n*shift[i]+2n*m;
   return t+slope*(slope>0n?r[i+3]:l[i+3])-2n*m*r[i+3];
 },0n));
 let vertices=[[l[1],l[2]],[l[1],r[2]],[r[1],l[2]],[r[1],r[2]]];
 for(let u of [l[1],r[1]])if(D-u>=l[2]&&D-u<=r[2])vertices.push([u,D-u]);
 for(let v of [l[2],r[2]])if(D-v>=l[1]&&D-v<=r[1])vertices.push([D-v,v]);
 vertices=vertices.filter(([u,v])=>u+v<=D);
 let fail=0;
 for(let si of [l[0],r[0]]){
  let s=320n*D+si,qS=12n*D*s,M=null;
  for(let [u,v] of vertices){
   let q=Q(s,u,v), val=q.reduce((m,x,i)=>m+(x?x*(7n*W[i]+12n*lg(x,DD)[1]):0n),0n);
   if(M===null||val>M)M=val;
  }
  for(let k=0;k<4;k++)if(mask&(1<<k)&&logs[k]!==null){
   let penalty=k===0?Q(s,r[1],l[2])[1]:k===1?Q(s,r[1],r[2])[2]:0n;
   let top=D*M+qS*acc[k]+2n*D*(qS*logs[k]+penalty*K);
   if(top>=0n)fail|=1<<k;
  }
 }
 return fail;
}
// Floating reference choices only; verifier uses their positive integer rounding.
function witness(l,r){
 let [s,u,v,a,b,c]=l.map((x,i)=>Number(x+r[i])/(2*scale));
 s=.320+.001*s; let w=1-u-v;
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
 if(depth>=80||n>=2200000){console.log({n,depth,mask,fail,l:l.map(String),r:r.map(String)});throw Error('Verification budget exhausted');}
 let S=r.map((x,i)=>Number(x-l[i])*[.002,1,.7,1.3,1,1][i]),i=S.indexOf(Math.max(...S));
 let M=(l[i]+r[i])/2n, R=r.slice(), L=l.slice();
 assert(M>l[i]&&M<r[i]);R[i]=M;L[i]=M;
 visit(l,R,fail,depth+1);visit(L,r,fail,depth+1);
}
visit(Array(6).fill(0n),Array(6).fill(D),15,0);
console.log("PASS", {leaves,n,depthmax});
