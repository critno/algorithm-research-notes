// Exact-rational global upper bound for the six Hall separator exponents with connected-smallest-group constraint.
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

function tay(gp,gq){
 let den=24n*gq**4n, num=den+24n*gp*gq**3n+12n*gp**2n*gq**2n+4n*gp**3n*gq+gp**4n;
 return {num,den};
}
const hi=tay(75n,686n),lo=tay(1061n,3430n);
const K=6n*lg(49n,50n)[1]+lg(56n,50n)[1]+(21n*B+1371n)/1372n;
const Klo=K+(196n*B+9999n)/10000n;
const pos=x=>x>0n?x:0n;
const weights=[
 {den:hi.num*40000n,l1:(hi.num-hi.den)*40000n,l2:hi.num*289n,K},
 {den:lo.num,l1:lo.num-lo.den,l2:0n,K:Klo}
];
assert(weights.every(w=>w.den>=w.l1&&w.l1>=w.l2));
// q_mark >= 17/200 for K/(7bn)>=7/500, apart from O(1/n),
// with strict margin  (6*7/500)/(1-7/500)=42/493>17/200.
assert(42n*200n>17n*493n);
function Q(s,u,v){
 let w=D-u-v,L=1000n*D-s;
 return [(3n*v+4n*w)*L,(6n*u+3n*v+4n*w)*L,(6n*(u+v)+4n*w)*L,12n*D*s];
}
function invalid(l,r){
 if(l[1]+l[2]>D||l[3]+l[4]+l[5]>D)return true;
 let sl=322n*D+l[0];
 let qmax=[Q(sl,l[1],l[2])[0],Q(sl,r[1],l[2])[1],Q(sl,r[1],r[2])[2]];
 return qmax.some((x,i)=>(i===0?5n*x*D<7n*12n*D*sl*l[i+3]:x*D<12n*D*sl*l[i+3]));
}

function check(l,r,P,mask,domain){
 let Z=P.slice(0,4).reduce((a,b)=>a+b,0n)+2n*P.slice(4).reduce((a,b)=>a+b,0n);
 let W=P.map(p=>-lg(p,Z)[0]);
 let shift=[0,1,2].map(i=>2n*W[i+4]-W[i]-W[3]);
 let A=pos(D-r[3]-r[4]),C=pos(D-r[3]-r[5]),S=pos(D-r[3]-r[4]-r[5]),UU=D**d;
 let f=A**d+C**d-S**d;
 let zHi=pos(D-l[3]-l[4]-l[5]), z4=zHi**4n,z5=zHi**5n,z6=zHi**6n;
 let a4=A**4n,a5=A**5n,a6=A**6n,c4=C**4n,c5=C**5n,c6=C**6n;
 let specs=[];
 for(let w of weights) for(let side=0;side<2;side++){
   let k=4+side, wden=w.den,L1=w.l1,L2=w.l2,rd=r[k],ld=l[k];
   let [x,y,x4,x5,x6,y6]=side===0?[A,C,a4,a5,a6,c6]:[C,A,c4,c5,c6,a6];
   let Ft=wden*f+L1*7n*rd*(x6-S**6n)+L2*21n*rd*rd*(x5-S**5n);
   let xx4=pos(x4-z4),xx5=pos(x5-z5),xx6=pos(x6-z6);
   let da=7n*wden*pos(a6+c6-z6)+42n*L1*ld*xx5+105n*L2*ld*ld*xx4;
   let dt=7n*(wden-L1)*xx6+42n*(L1-L2)*ld*xx5+105n*L2*ld*ld*xx4;
   let doo=pos(7n*wden*(y6-z6)-42n*L1*rd*z5-105n*L2*rd*rd*z4);
   specs.push({F:Ft,U:UU*wden,rates:side===0?[da,dt,doo]:[da,doo,dt],K:w.K,side});
 }
 specs.push({F:A**d+d*r[4]*a6,U:UU,rates:[7n*a6+42n*l[4]*a5,42n*l[4]*a5,0n],K:0n,side:0});
 specs.push({F:C**d+d*r[5]*c6,U:UU,rates:[7n*c6+42n*l[5]*c5,0n,42n*l[5]*c5],K:0n,side:1});
 let logs=specs.map(w=>w.F>=w.U?null:lg(w.U-pos(w.F),w.U)[1]);

 let ms=specs.map((w,k)=>logs[k]===null?[0n,0n,0n]:w.rates.map(num=>num*D*B/(w.U-w.F)));
 let slopes=ms.map(row=>row.map((m,i)=>7n*shift[i]+2n*m));
 let constTerm=ms.map(row=>row.reduce((t,m,i)=>t-2n*m*r[i+3],0n));
 let vertices=[[l[1],l[2]],[l[1],r[2]],[r[1],l[2]],[r[1],r[2]]];
 for(let u of [l[1],r[1]])if(D-u>=l[2]&&D-u<=r[2])vertices.push([u,D-u]);
 for(let v of [l[2],r[2]])if(D-v>=l[1]&&D-v<=r[1])vertices.push([D-v,v]);
 vertices=domain===2?[[l[1],D-l[1]],[r[1],D-r[1]]]:vertices.filter(([u,v])=>u+v<=D);
 let qs=[l[0],r[0]].map(si=>{
   let s=322n*D+si,qS=12n*D*s;
   let vals=vertices.map(([u,v])=>{
      let q=Q(s,u,v),val=q.reduce((m,x,i)=>m+(x?x*(7n*W[i]+12n*lg(x,DD)[1]):0n),0n);
      return [q,val];
   });
   return {s,qS,vals,bmax:Q(s,r[1],l[2])[1],cmax:Q(s,r[1],r[2])[2]};
 });
 let fail=0;
 for(let k=0;k<6;k++)if(mask&(1<<k)&&logs[k]!==null){
   let w=specs[k],sig=slopes[k],pass=false;
   // Use sr_i <= q_i for any selected positive slope. Each subset yields
   // a valid affine majorant, and is checked at every convex endpoint.
   let posmask=sig.reduce((v,x,i)=>x>0n?v|(1<<i):v,0);
   let taus=[0n,...sig.filter(x=>x>0n)];
   for(let tau of taus){
     let zsig=sig.map(x=>x-tau),pm=zsig.reduce((v,x,i)=>x>0n?v|(1<<i):v,0);
     for(let subset=pm;;subset=(subset-1)&pm){
       let acc=constTerm[k]+tau*D;
       for(let i=0;i<3;i++)if(!(subset&(1<<i)))acc+=zsig[i]*(zsig[i]>0n?r[i+3]:l[i+3]);
       let okay=true;
       for(let {s,qS,vals,bmax,cmax} of qs){
         let M=null;
         for(let [q,val] of vals){
           let v=val;
           for(let i=0;i<3;i++)if(subset&(1<<i))v+=i===0?(5n*zsig[i]*q[i]+6n)/7n:zsig[i]*q[i];
           if(M===null||v>M)M=v;
         }
         let penalty=w.K===0n?0n:w.side===0?bmax:cmax;
         let top=D*M+qS*acc+2n*D*(qS*logs[k]+penalty*w.K);
         if(top>=0n){okay=false;break}
       }
       if(okay){pass=true;break}
       if(subset===0)break;
     }
     if(pass)break;
   }
   if(!pass)fail|=1<<k;
 }
 return fail;
}
// Floating reference choices only; verifier uses their positive integer rounding.
function witness(l,r){
 let [s,u,v,a,b,c]=l.map((x,i)=>Number(x+r[i])/(2*scale));
 s=.322+.001*s; let w=1-u-v;
 let q=[(v/4+w/3)*(1-s),(u/2+v/4+w/3)*(1-s),((u+v)/2+w/3)*(1-s),s];
 let x=[a,b,c].map((v,i)=>Math.min(v,Math.max(0,q[i]/s)));
 let t=x.reduce((u,v)=>u+v,0);
 if(t>1)x=x.map(v=>v/t);
 return [...x.map((v,i)=>q[i]-s*v),s*(1-x.reduce((u,v)=>u+v,0)),...x.map(v=>s*v)].map(v=>BigInt(Math.max(1,Math.round(v*1e8))));
}
let leaves=0,n=0,depthmax=0;
function visit(l,r,mask,depth,domain){
 l=l.slice();r=r.slice();
 if(domain===2){l[2]=D-r[1];r[2]=D-l[1];}
 n++;
 if(n%200000===0)console.log('progress',n,leaves,depth);
 if(invalid(l,r))return;
 // Tighten r upper endpoints using the necessary q_i>=s r_i and simplex.
 let sl=322n*D+l[0],qS=12n*D*sl;
 let qmax=[Q(sl,l[1],l[2])[0],Q(sl,r[1],l[2])[1],Q(sl,r[1],r[2])[2]];
 r=r.slice();
 for(let i=0;i<3;i++){
  let num=(i===0?5n:1n)*qmax[i]*D, den=(i===0?7n:1n)*qS;
  let z=(num+den-1n)/den, w=D-l[3+(i+1)%3]-l[3+(i+2)%3];
  if(z<r[i+3])r[i+3]=z;if(w<r[i+3])r[i+3]=w;
  if(r[i+3]<l[i+3])return;
 }
 // Domain 3/4: nonconvex region on side B/C, necessary 5q_i<=12sr_i.
 if(domain>=3){let k=domain-2,su=322n*D+r[0],qSU=12n*D*su,
   qmin=k===1?Q(su,l[1],r[2])[1]:Q(su,l[1],l[2])[2];
   if(5n*D*qmin>12n*qSU*r[k+3])return;
   let low=5n*D*qmin/(12n*qSU);if(low>l[k+3])l[k+3]=low;
   if(l[k+3]>r[k+3])return;}
 let fail=check(l,r,witness(l,r),mask,domain);
 if(!fail){leaves++;depthmax=Math.max(depthmax,depth);return;}
 if(depth>=88||n>=5000000){console.log({n,depth,mask,fail,l:l.map(String),r:r.map(String)});throw Error('Verification budget exhausted');}
 let S=r.map((x,i)=>(domain===2&&i===2)?0:Number(x-l[i])*[.002,1,.7,1.3,1,1][i]),i=S.indexOf(Math.max(...S));
 let M=(l[i]+r[i])/2n, R=r.slice(), L=l.slice();
 assert(M>l[i]&&M<r[i]);R[i]=M;L[i]=M;
 visit(l,R,fail,depth+1,domain);visit(L,r,fail,depth+1,domain);
}
// Every global maximum lies on one of the three triangle edges, or in
// at least one of the two nonconvex ratio regions.
for(let domain=0;domain<5;domain++){
 let l=Array(6).fill(0n),r=Array(6).fill(D);r[0]=D/2n;
 if(domain===0)r[1]=0n; if(domain===1)r[2]=0n;
 visit(l,r,63,0,domain);console.log('domain finished',domain,{leaves,n,depthmax});
}
console.log("PASS", {leaves,n,depthmax});
