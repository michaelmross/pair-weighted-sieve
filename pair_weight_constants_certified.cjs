// Pair-weight optimized constants. The additive enclosure is adapted from the
// standalone checker accompanying sharp_interval_pair_credit.md.
'use strict';

// Exact enclosures for the unordered-pair credit with a=4/15, d=1/2 and
// u+v<=77/100. Run node pair_credit_integral.cjs or pass g_num g_den [panels].
// All quadrature operations, including rounding and the error estimate, use BigInt.
const fixed = 10n ** 30n;
function ceilDiv(n, d) {
  if (n < 0n || d <= 0n) throw Error('ceilDiv expects a nonnegative quotient');
  return (n + d - 1n) / d;
}
function gcd(a, b) {
  while (b !== 0n) [a, b] = [b, a % b];
  return a;
}
function lcm(a, b) { return (a / gcd(a, b)) * b; }
function min(a, b) { return a < b ? a : b; }

// log(n/d)=2*atanh(t), t=(n-d)/(n+d) in [0,1/2]. After 64 terms
// the atanh tail is bounded above by (4/3)*t^129/129.
function logRatio(n, d) {
  if (d <= 0n || n < d || n > 3n * d) throw Error('logRatio outside [1,3]');
  if (n === d) return [0n, 0n];
  const numerator = (n - d) * fixed, denominator = n + d;
  let lowerPower = numerator / denominator, upperPower = ceilDiv(numerator, denominator);
  const lowerSquare = lowerPower * lowerPower / fixed;
  const upperSquare = ceilDiv(upperPower * upperPower, fixed);
  let sumLo = 0n, sumHi = 0n;
  for (let k = 1n; k <= 127n; k += 2n) {
    sumLo += lowerPower / k;
    sumHi += ceilDiv(upperPower, k);
    lowerPower = lowerPower * lowerSquare / fixed;
    upperPower = ceilDiv(upperPower * upperSquare, fixed);
  }
  sumHi += ceilDiv(4n * upperPower, 3n * 129n);
  return [2n * sumLo, 2n * sumHi];
}

// At w=u+v the permitted section is [l,w-l], l=max(a,w-d). Its integral
// of 1/(u*(w-u)) is (2/w)*log((w-l)/l). The other log comes from the
// lower sieve, f(s)=(2*exp(gamma)/s)*log(s-1) for 2<=s<=4.
function gammaEnclosure(numerator, denominator, panels = 1024) {
  const gn = BigInt(numerator), gd = BigInt(denominator), N = BigInt(panels);
  if (gn <= 0n || gd <= 0n || !Number.isSafeInteger(panels) || panels < 2 || panels % 2)
    throw Error('Use positive g and an even positive panel count');
  if (5n * gn > 8n * gd) throw Error('This proof uses g<=8/5 to keep s<=4');
  const D = lcm(300n, gd), a = 4n * D / 15n, d = D / 2n;
  const g = gn * (D / gd), left = 2n * a;
  const right = min(g - 2n * a, 77n * D / 100n);
  if (right <= left) return [0n, 0n];
  const sections = left < a + d && a + d < right ? [left, a+d, right] : [left, right];
  const Q = D * N, aQ = a * N, dQ = d * N;
  let totalLo = 0n, totalHi = 0n;
  for (let j = 1; j < sections.length; ++j) {
    const l = sections[j-1], r = sections[j], span = r - l;
    let sumLo = 0n, sumHi = 0n;
    for (let i = 0; i <= panels; ++i) {
      const W = l * N + BigInt(i) * span, V = g * N - W;
      const sectionLo = W - dQ > aQ ? W - dQ : aQ;
      const [tLo, tHi] = logRatio(V - aQ, aQ);
      const [uLo, uHi] = logRatio(W - sectionLo, sectionLo);
      const num = 16n * Q * Q;
      const den = 21n * fixed * W * V;
      const weight = i === 0 || i === panels ? 1n : i % 2 === 0 ? 2n : 4n;
      sumLo += weight * (num * tLo * uLo / den);
      sumHi += weight * ceilDiv(num * tHi * uHi, den);
    }
    // Each of the four factors log((g-w-a)/a), log((w-l)/l), 1/w,
    // 1/(g-w), on either smooth section, has |f^(j)|<=2*j!*4^j for
    // 0<=j<=4: log arguments lie in [1,3], and all differentiated
    // denominators are >=a>1/4. For reciprocals w and g-w are >=2a>1/2.
    // Leibniz gives |integrand''''| <= 2^4 * 4! * 4^4 * C(7,3)
    // = 3,440,640 after also using 16/21<1. Composite Simpson error
    // <= that bound * section_length^5 / (180*N^4).
    const error = ceilDiv(3440640n * span ** 5n * fixed, 180n * D ** 5n * N ** 4n);
    totalLo += sumLo * span / (3n * Q) - error;
    totalHi += ceilDiv(sumHi * span, 3n * Q) + error;
  }
  return [totalLo < 0n ? 0n : totalLo, totalHi];
}
function display(x) {
  return (x / fixed).toString() + '.' + (x % fixed).toString().padStart(30, '0');
}
"use strict";
function additiveEnclosure(num,den,panels=24000){
if (!Number.isSafeInteger(num) || !Number.isSafeInteger(den) || num <= 0 || den<=0 || 4*num<=5*den || 3*num>4*den) throw Error("The additive enclosure is implemented for 5/4<g<=4/3");
if (!Number.isSafeInteger(panels) || panels < 1) throw Error("Positive integer panel count required");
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
  if(v[0]<0n || v[0]>SCALE) throw Error("Series requires 0<=v<=1");
  // At g=4/3, both series arguments are mathematically <=1 since g/a<=5.
  // Intersect away outward rounding from rational subtraction and division.
  if(v[1]>SCALE) v=[v[0],SCALE];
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
function decimal(bound,upper,places=12) {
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


return affine(9999,10000,panels);
}
function allConstants(num, den) {
  const additive = additiveEnclosure(num, den);
  const pair = gammaEnclosure(num, den);
  return {g:num+'/'+den, K1:additive.K, mu:additive.mean, K1_minus_mu:additive.margin,
    Gamma:pair.map(display)};
}
if (typeof module !== 'undefined') {
  module.exports = {allConstants, additiveEnclosure, gammaEnclosure, display};
  if (require.main === module) {
    const args = process.argv.slice(2);
    if (args.length !== 0 && args.length !== 2) throw Error("Usage: node pair_weight_constants_certified.cjs [g_num g_den]");
    const levels=args.length ? [args.map(Number)] : [[9,7], [31,24], [109,84], [26367,20216], [4,3]];
    console.log(JSON.stringify(levels.map(([p,q]) => allConstants(p,q)), null, 2));
  }
}
