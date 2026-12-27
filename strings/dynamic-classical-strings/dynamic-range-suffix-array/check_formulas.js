// Finite structural checks; no dynamic parser/range tree implementation.
function makeRng(seed) {
    return n => (seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
}
function cmp(a,b) {
    for(let i=0;i<Math.min(a.length,b.length);i++) if(a[i]!==b[i]) return Math.sign(a[i]-b[i]);
    return Math.sign(a.length-b.length);
}
function data(T,tau) {
    let n=T.length,w=3*tau-1,j=0,rr=[],rs=[];
    function pmin(j) {
        for(let p=1;p<=Math.floor(tau/3);p++){
            if(j+w>n) break;
            let yes=true;
            for(let k=p;k<w;k++) if(T[j+k]!==T[j+k-p]) {yes=false;break;}
            if(yes)return p;
        }
        return 0;
    }
    while(j<n){
        let p=pmin(j);
        if(!p){j++;continue;}
        let a=j,e=j+w;
        while(e<n&&T[e]===T[e-p])e++;
        let b=e-w,H=T.slice(a,a+p),h=0;
        for(let k=1;k<p;k++){
            let R=T.slice(a+k,a+k+p);
            if(cmp(R,H)<0){H=R;h=k;}
        }
        let E=e-((e-a-h)%p),r=e-E,type=T[e]<T[e-p]?-1:1;
        let rec={a,b,p,H:H.join(','),E,r,type};
        rr.push(rec); for(let x=a;x<=b;x++)rs[x]=rec;
        j=b+1;
    }
    return [rr,rs];
}
function F(v,s,K,p){
    if(K<0||v<0)return 0;
    let q=Math.floor(v/p),u=v%p;
    return q<=K?q+(u>=s?1:0):K+1;
}
{
let rnd=makeRng(123456),tests=0,bands=0,formula=0,periodic=0,partial=0;
for(let z=0;z<1600;z++){
    let n=40+rnd(120),T=[];
    while(T.length<n-1){
        let p=1+rnd(7),A=Array.from({length:p},()=>1+rnd(5)),d=3+rnd(50);
        for(let k=0;k<d&&T.length<n-1;k++)T.push(A[k%p]);
    }
    T.push(0);
    const pref=(i,d)=>Array.from({length:d},(_,k)=>T[(i+k)%n]);
    for(let L of [16,32,64]){
        if(L>n)continue;
        let tau=Math.floor(L/3),[rr,rs]=data(T,tau);
        for(let j=0;j<n;j++){
            if(!rs[j])continue;
            periodic++;
            let J=rs[j],s=(J.E-j)%J.p,t=J.E-j+J.r,p=J.p,lo=rnd(n),hi=lo+rnd(n-lo),D=[];
            for(let d of [L,2*L]){
                let sum=0;
                for(let R of rr){
                    if(R.H!==J.H)continue;
                    let a=Math.max(lo,R.a),b=Math.min(hi,R.b);
                    if(a>b)continue;
                    if(a!==R.a||b!==R.b)partial++;
                    let A=R.E-b,B=R.E-a;
                    let S=K=>F(B,s,K,p)-F(A-1,s,K,p),total=S(n),cnt=0;
                    let cutoff=Math.floor(((d<=t?d:t)-1-s-R.r)/p);
                    if(R.type<0)cnt+=S(cutoff);
                    if(d>t){
                        let k=Math.floor((t-s-R.r)/p),le=S(k);
                        if(J.type>0)cnt+=total-le;
                        let X=t-R.r;
                        if(X>=A&&X<=B&&X%p===s && cmp(pref(R.E,d-X),pref(J.E,d-X))<0)cnt++;
                    }
                    let brute=0;
                    for(let i=a;i<=b;i++)if((R.E-i)%p===s&&cmp(pref(i,d),pref(j,d))<0)brute++;
                    if(brute!==cnt)throw JSON.stringify({T,L,j,d,J,R,a,b,s,t,cnt,brute});
                    formula++;sum+=cnt;
                }
                D.push(sum); tests++;
            }
            let brute=0;for(let i=lo;i<=hi;i++)if(cmp(pref(i,L),pref(j,L))===0&&cmp(pref(i,2*L),pref(j,2*L))<0)brute++;
            if(D[1]-D[0]!==brute)throw JSON.stringify({T,L,j,J,lo,hi,D,brute});
            bands++;
        }
    }
}
console.log({periodicPrefixChecks:tests,perRunChecks:formula,bandChecks:bands,periodicReferences:periodic,partialRunIncidences:partial});
}
{
let rnd=makeRng(719),z=0;
for(let q=0;q<150000;q++){
    let p=1+rnd(29),s=rnd(p),v=rnd(p),w=rnd(200),D=rnd(300)-30;
    const F=x=>Math.max(0,Math.floor((x-s)/p)+1),Y=w+v,Q=Math.floor((D-s)/p),R=((D-s)%p+p)%p;
    let a=Y<=D?Math.floor(w/p)+(w%p>=s):Math.max(0,Q+(v<=R));
    let b=F(Math.min(w,D-v));
    if(a!==b)throw JSON.stringify({p,s,v,w,D,a,b});
    z++;
}
console.log({thresholdEndpointChecks:z});
}
{
let rnd=makeRng(191),orderChecks=0,filters=0;
for(let z=0;z<3000;z++){
    let n=2+rnd(100),T=Array.from({length:n},()=>1+rnd(4));T.push(0);
    let l=rnd(n),r=l+rnd(n-l),m=r-l+1;
    let ids=Array.from({length:n+1},(_,i)=>i),P=ids.slice(0,l).concat(ids.slice(r+1,n),ids.slice(l,r+1),[n]),S=P.map(i=>T[i]),a=n-m,b=n-1;
    let q1=Array.from({length:m},(_,i)=>a+i).sort((x,y)=>cmp(S.slice(x),S.slice(y))).map(i=>P[i]);
    let q2=Array.from({length:m},(_,i)=>l+i).sort((x,y)=>cmp(T.slice(x,r+1),T.slice(y,r+1)));
    if(cmp(q1,q2)!==0)throw "substring order";
    orderChecks++;
    for(let d=0;d<Math.min(16,m+2);d++){
        let A=a+d,la=A<=b?P[A]:r+1;
        for(let k=0;k<n;k++){
            if(k-d<a||k-d>b||k>b){if(la<=P[k]&&P[k]<=r)throw "extra";}
            else if(!(la<=P[k]&&P[k]<=r))throw "missing";
            filters++;
        }
    }
}
console.log({substringOrderChecks:orderChecks,oldCoordinateFilterChecks:filters});
}
