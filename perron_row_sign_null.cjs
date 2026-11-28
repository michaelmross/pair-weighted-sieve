"use strict";
// Expected covariance under independent symmetric signs reused at every occurrence of an integer.
const {primeList}=require("./three_band_semiprime_audit.cjs");
function expected(primes) {
  const known=new Set(primes);let roots=0,tt=0,ss=0,ts=0;
  for(const P of primes) {
    if(P<100000 || P>=110000 || !known.has(P+2))continue;
    const X=P*P,B=(P+2)**2,L=B-X,z=P**0.25,C=P**0.90;
    const A=L/(2*Math.log(P)), logY=.98*Math.log(P), den=3-Math.log(B)/logY;
    const blocked=new Uint8Array(L), tag=new Float64Array(L);
    for(const r of primes) {
      if(r>C)break;
      const first=(r-(X+1)%r)%r;
      if(r<=z) {for(let i=first;i<L;i+=r)blocked[i]=1;}
      else {const w=(1-Math.log(r)/logY)/den;for(let i=first;i<L;i+=r)if(!blocked[i])tag[i]+=w;}
    }
    let terms=0,sum=0,square=0;
    for(const d of tag)if(d>0){++terms;sum+=d;square+=d*d;}
    tt+=square/(A*A);ss+=terms/(A*A);ts-=sum/(A*A);++roots;
  }
  return {roots,expected_covariance:ts/roots,expected_T_variance:tt/roots,
    expected_S_variance:ss/roots,correlation_from_expected_covariance_matrix:ts/Math.sqrt(tt*ss)};
}
if(require.main===module)console.log(JSON.stringify(expected(primeList(110002)),null,2));
