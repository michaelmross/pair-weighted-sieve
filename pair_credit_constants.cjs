"use strict";
function atLevel(num,den){
const SCALE = 10n ** 24n;
function floorDiv(x, y) {
  if (y <= 0n) throw Error("Expected a positive denominator");
  return x >= 0n ? x / y : -((-x + y - 1n) / y);
}
function ceilDiv(x, y) { return -floorDiv(-x, y); }
function frac(n, d=1) {
  const p=BigInt(n)*SCALE, q=BigInt(d);
  return [floorDiv(p,q),ceilDiv(p,q)];
}
function add(x,y) { return [x[0]+y[0],x[1]+y[1]]; }
function sub(x,y) { return [x[0]-y[1],x[1]-y[0]]; }
function mul(x,y) {
  if (x[0]>=0n && y[0]>=0n) return [floorDiv(x[0]*y[0],SCALE),ceilDiv(x[1]*y[1],SCALE)];
  const z=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]];
  return [floorDiv(z.reduce((a,b)=>a<b?a:b),SCALE),ceilDiv(z.reduce((a,b)=>a>b?a:b),SCALE)];
}
function div(x,y) {
  if(y[0]<=0n) throw Error("Divisor interval meets zero");
  return mul(x,[floorDiv(SCALE*SCALE,y[1]),ceilDiv(SCALE*SCALE,y[0])]);
}
const zero=frac(0), one=frac(1), two=frac(2), three=frac(3), four=frac(4);
const a=frac(4,15), g=frac(num,den), fourOverG=frac(4*den,num);
const square=x=>mul(x,x), cube=x=>mul(square(x),x);
const positive=x=>[x[0]>0n?x[0]:0n,x[1]>0n?x[1]:0n];
function logAboveOne(x) {
  if(x[1]<SCALE) throw Error("Log series expects x>=1");
  const v=positive(div(sub(x,one),add(x,one))), v2=square(v);
  let term=v, sum=zero;
  for(let j=0;j<100;j++) {
    sum=add(sum,div(term,frac(2*j+1)));
    term=mul(term,v2);
  }
  const tail=div(term,mul(frac(201),sub(one,v2)));
  return [2n*sum[0],2n*(sum[1]+tail[1])];
}

// With w=v/(2+v), I(3+v) has coefficient
// (2/k) * sum_{odd j<k} 1/j at w^k. These coefficients lie in [0,1].
// J(v)=integral_0^v I(3+t)/(3+t) dt uses the product of that series
// and 1/(1-w) - 1/(3-w), followed by integration. Its coefficients
// also lie in [0,1], giving the same geometric tail bound.
const order=40, icoeff=Array.from({length:order+1},()=>zero);
const jcoeff=Array.from({length:order+1},()=>zero);
let oddHarmonic=zero;
for(let k=2;k<=order;k++) {
  if(k%2===0) oddHarmonic=add(oddHarmonic,frac(1,k-1));
  icoeff[k]=mul(frac(2,k),oddHarmonic);
}
for(let k=3;k<=order;k++) {
  let sum=zero;
  for(let i=2;i<k;i++) sum=add(sum,mul(icoeff[i],sub(one,frac(1,3n**BigInt(k-i)))));
  jcoeff[k]=div(sum,frac(k));
}
function series(coef,v) {
  if(v[1]===0n) return zero;
  if(v[0]<0n || v[1]>SCALE) throw Error("Series requires 0<=v<=1");
  const w=div(v,add(two,v));
  let p=coef[order];
  for(let i=order-1;i>=0;i--) p=add(mul(w,p),coef[i]);
  let power=one;
  for(let i=0;i<=order;i++) power=mul(power,w);
  return [p[0],p[1]+div(power,sub(one,w))[1]];
}
const s=div(g,a);
const roughBase=mul(fourOverG,add(logAboveOne(sub(s,one)),series(jcoeff,positive(sub(s,four)))));
const untaggedMean=logAboveOne(div(sub(two,a),a));
const baseline=sub(roughBase,untaggedMean);
function costDensity(u) {
  const gap=sub(g,u), v=positive(sub(div(gap,a),three));
  return sub(div(mul(four,add(one,series(icoeff,v))),mul(u,gap)),div(two,mul(u,sub(two,u))));
}
// An upper bound on c'' on [l,r]. For phi=(4/g)(1/u+1/(g-u))
// and v=((g-u)/a-3)_+, the extra term is phi I(3+v).
// I<=v²/4, I_v<=v/2 and I_vv<=1/2; the latter is nonnegative here.
// c and c' are continuous at v=0, so cells may cross the breakpoint.
function curvature(l,r) {
  const left=div(one,l), right=div(one,sub(g,r));
  let bound=mul(two,add(mul(sub(fourOverG,one),cube(left)),mul(fourOverG,cube(right))));
  const v=positive(sub(div(sub(g,l),a),three));
  if(v[1]===0n) return bound;
  const phi=mul(fourOverG,add(left,right));
  const first=mul(fourOverG,add(square(left),square(right)));
  const second=mul(mul(two,fourOverG),add(cube(left),cube(right)));
  return add(bound,add(mul(second,div(square(v),four)),add(div(mul(first,v),a),div(phi,mul(two,square(a))))));
}
function decimal(bound,upper,places=9) {
  const unit=10n**BigInt(places);
  const k=(upper?ceilDiv:floorDiv)(bound*unit,SCALE);
  const sign=k<0n?"-":"", abs=k<0n?-k:k;
  return sign+String(abs/unit)+"."+String(abs%unit).padStart(places,"0");
}
function affine(bNum,bDen,panels=12000) {
  const b=frac(bNum,bDen), h=div(sub(b,a),frac(panels));
  const den=sub(mul(three,b),two);
  function tag(u){return div(positive(sub(b,u)),den);}
  const loweredMean=div(add(mul(b,logAboveOne(div(b,a))),
    mul(sub(b,two),logAboveOne(div(sub(two,a),sub(two,b))))),den);
  const mean=sub(untaggedMean,loweredMean);
  let left=a, cl=costDensity(left), tl=tag(left), cost=zero, interpLoss=zero;
  for(let i=1;i<=panels;i++) {
    const right=add(a,mul(frac(i),h)), cr=costDensity(right), tr=tag(right);
    const integrand=add(mul(add(mul(two,tl),tr),cl),mul(add(tl,mul(two,tr)),cr));
    cost=add(cost,div(mul(h,integrand),frac(6)));
    interpLoss=add(interpLoss,div(mul(mul(cube(h),curvature(left,right)),add(tl,tr)),frac(16)));
    left=right;cl=cr;tl=tr;
  }
  // c is convex: c0''>0. On its nonzero range phi and I are both
  // decreasing, nonnegative and convex, and their product is convex.
  const margin=sub(baseline,[cost[0]-interpLoss[1],cost[1]]);
  const k=add(mean,margin);
  return {cutoff:bNum+"/"+bDen,K:[decimal(k[0],false),decimal(k[1],true)],
    mean:[decimal(mean[0],false),decimal(mean[1],true)],
    margin:[decimal(margin[0],false),decimal(margin[1],true)]};
}


function certifiedPair(N){
 const right=frac(1,2),step=div(sub(right,a),frac(N));
 const pts=Array.from({length:N+1},(_,i)=>add(a,mul(step,frac(i))));
 const mass=Array.from({length:N},(_,i)=>logAboveOne(div(pts[i+1],pts[i])));
 const kernels=Array.from({length:2*N+1},(_,n)=>{
   const e=add(mul(two,a),mul(frac(n),step)),q=sub(g,e),eta=sub(div(q,a),one);
   if(eta[1]<=SCALE)return zero;
   if(eta[0]<SCALE)return [0n,div(mul(four,logAboveOne([SCALE,eta[1]])),q)[1]];
   return div(mul(four,logAboveOne(eta)),q);
 });
 let low=0n,high=0n;
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
   const w=mul(mass[i],mass[j]);
   low+=mul(w,kernels[i+j+2])[0];
   high+=mul(w,kernels[i+j])[1];
 }
 const out=div(mul(two,[low,high]),frac(21));return [decimal(out[0],false,9),decimal(out[1],true,9)];
}
return {g:num+'/'+den,additive:affine(9999,10000),pairBonus:certifiedPair(512)};
}
console.log(JSON.stringify([[9,7],[31,24],[109,84]].map(([n,d])=>atLevel(n,d)), null, 2));
