"use strict";
/*
Measurable additive Richert tags on the remaining roughness interval.
Run: node richert_nonconvex_refinement.cjs
Complete global check with the previous file alongside this one:
  node richert_nonconvex_refinement.cjs --global
No dependencies. Runtime depends on the Node.js version and CPU.

For the labelled g=9/7 cost write B(x)=L_g(x)-log((2-x)/x),
c_x(u)=[4(1+I((g-u)/x))/(g-u)-2/(2-u)]/u, and
Q_x(t)=B(x)-integral_x^1 c_x(u)t(u)du. Maximize over measurable
0<=t<=1, vanishing at and above b<=1, and satisfying the pointwise
sum >=1 on each exponent triple of sum 2 with entries >=x. We enlarge
the feasible set to b=1. All intervals below lie in [23/93,25/89].
The earlier checkpoint gives 0.038248371 outside this whole interval.

The endpoint packing uses the simplex, reflected simplex, and complementary
pairs with third exponent exactly 1 from richert_weight_optimization.cjs.
Within a bin the component densities are affine. Their combined values at
both ends are dominated by an interval-certified chord minorant of c_x.
Consequently each integer unit of packed mass is a lower bound on
integral c_x t for EVERY admissible measurable tag. Floating point supplies
candidate edge weights only. The final capacities and edge usage are checked
in integers. The power series for I and its integral use w=v/(2+v).
Their coefficients lie in [0,1]; the geometric tail bound applies on the
entire interval used here, including v>1.

The derivative for a fixed measurable tag extended to the full strip
holds at almost every x by absolute continuity and the sieve delay equation:
 Q'_x=-(1-t(x))c_x(x)
      +4/x^2 integral_x^(g-3x) t(u)H((g-u)/x)du/u,
where H(3+y)=log(1+y)/(2+y). To compare with a left endpoint l, first
extend a tag at x to [l,x) by t=1, which preserves all triple inequalities.
To compare with a right endpoint r, simply restrict it. If T(l),T(r)
bound the endpoint suprema, every subinterval satisfies
 Q_x <= min{T(l)+Dplus*(x-l), T(r)+Dminus*(r-x)}.
Both inequalities apply to the supremum even if the optimizing tags differ.

For Dplus set x=l in the positive integral and use t<=1. For Dminus
use t(x)>=1/2 on x<=1/2 from (x,x,2-2x), so the first contribution to
-Q'_x is at most c_l(l)/2. The function c_s(s) decreases on our range:
the I factor decreases, and the rational uncorrected part
(4/g-1)/s+(4/g)/(g-s)-1/(2-s) has negative derivative there. The
positive integral is at least its value with t=1/2 at x=r integrated up
to min(1/2,g-3r). The nonnegative H is increasing on this whole range.
For y=(g-u)/x-3>=0, 2y/(2+y)^2 <= H(3+y) <= y/[2(1+y)].
Both bounds are increasing for the y used (0<=y<2), from elementary
logarithm inequalities. Left (upper) and right (lower) rectangle sums
with 128 cells therefore enclose the integrals. Combining the two lines
by a positive weighted average cancels x and bounds Q_x throughout the
strip. The alternative right-end integral bound reproduced from the checkpoint
is also valid and the code retains whichever upper bound is smaller.

This is a bound on the leading coefficient of the weight criterion.
The pointwise semiprime excess estimate in the prime-square application is open.
*/
function packAt(num,md,iter){
const SCALE = 10n ** 24n;
const MASS_UNIT = 10n ** 12n;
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
const a=frac(num,md), g=frac(9,7), fourOverG=frac(28,9);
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
  if(v[0]<0n || v[1]>2n*SCALE) throw Error("Series requires 0<=v<=1");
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
function continuumUpper(bNum,bDen,mesh,iterations=1050) {
  const start=num*mesh/md, end=bNum*mesh/bDen, cells=end-start;
  if(!Number.isInteger(start)||!Number.isInteger(end)||cells<=0) throw Error("Cutoffs must be mesh points");
  const h=frac(1,mesh), nodes=2*cells, caps=[];
  const values=Array.from({length:cells+1},(_,i)=>costDensity(frac(start+i,mesh)));
  for(let i=0;i<cells;i++) {
    const error=div(mul(curvature(frac(start+i,mesh),frac(start+i+1,mesh)),square(h)),frac(8));
    for(const endpoint of [values[i],values[i+1]]) {
      caps.push(floorDiv(mul(h,sub(endpoint,error))[0]*MASS_UNIT,SCALE));
    }
  }
  if(caps.some(x=>x<=0n)) throw Error("The mesh gives a nonpositive capacity");
  const edgeRows=[], offsets=[0];
  function edge(...nodes){edgeRows.push(...nodes);offsets.push(edgeRows.length);}
  for(let i=0;i<cells;i++) for(let j=i;j<cells;j++) for(let side=0;side<=1;side++) {
    const k=2*mesh-3*start-1-side-i-j;
    if(k>=j&&k<cells) edge(2*i+side,2*j+side,2*k+side);
  }
  for(let i=0;i<cells;i++) {
    const j=2*mesh-2*start-end-1-i;
    if(j<i||j>=cells)continue;
    edge(2*i,2*j+1);
    if(i!==j)edge(2*i+1,2*j);
  }
  const rows=Int32Array.from(edgeRows), pos=Int32Array.from(offsets);

  const edges=pos.length-1, proposal=new Float64Array(edges).fill(3/edges);
  const used=new Float64Array(nodes), adjust=new Float64Array(nodes+1);
  const approx=caps.map(n=>Number(n)/Number(MASS_UNIT));
  const ii=new Int32Array(edges), jj=new Int32Array(edges), kk=new Int32Array(edges);
  for(let e=0;e<edges;e++){ii[e]=rows[pos[e]];jj[e]=rows[pos[e]+1];kk[e]=pos[e+1]-pos[e]===3?rows[pos[e]+2]:nodes;}
  const usedDummy=new Float64Array(nodes+1);
  function aggregate(){
    usedDummy.fill(0);for(let e=0;e<edges;e++){const v=2*proposal[e];usedDummy[ii[e]]+=v;usedDummy[jj[e]]+=v;usedDummy[kk[e]]+=v;}
    used.set(usedDummy.subarray(0,nodes));
  }
  adjust[nodes]=1; const momentum=new Float64Array(nodes);
  for(let it=0;it<iterations;it++){
    aggregate();
    for(let i=0;i<nodes;i++){
  momentum[i]=.82*momentum[i]+.53*Math.log(approx[i]/used[i]);
  adjust[i]=Math.exp(momentum[i]);
}
    for(let e=0;e<edges;e++)proposal[e]*=adjust[ii[e]]*adjust[jj[e]]*adjust[kk[e]];
  }
  aggregate();let factor=1;
  for(let i=0;i<nodes;i++)factor=Math.max(factor,used[i]/approx[i]);
  const integerUse=Array(nodes).fill(0n);
  let packed=0n;
  for(let e=0;e<edges;e++) {
    const weight=BigInt(Math.floor(proposal[e]*Number(MASS_UNIT)/(factor*(1+1e-9))));
    if(weight<0n)throw Error("Negative certificate mass");
    packed+=weight;
    for(let j=pos[e];j<pos[e+1];j++)integerUse[rows[j]]+=2n*weight;
  }
  for(let i=0;i<nodes;i++)if(integerUse[i]>caps[i])throw Error("Capacity exceeded at node "+i);
  return {cutoff:bNum+"/"+bDen,mesh,cells,edges,integerMass:packed.toString(),
    unit:MASS_UNIT.toString(),marginUpper:decimal(sub(baseline,frac(packed,MASS_UNIT))[1],true)};
}

  const ans=continuumUpper(1,1,md,iter),mass=frac(BigInt(ans.integerMass),MASS_UNIT);
  const minD=sub(div(sub(div(frac(112291,100000),a),one),a),div(one,sub(two,a)));

  function stripCeiling(lNum,lDen){
    const step=frac(num*lDen-lNum*md,md*lDen),l=frac(lNum,lDen),sL=div(g,l);
    const BL=sub(mul(fourOverG,add(logAboveOne(sub(sL,one)),series(jcoeff,positive(sub(sL,four))))),logAboveOne(div(sub(two,l),l)));
    const bound=sub(sub(BL,mass),div(mul(step,minD),two));
    return bound[1];

  }

  function slopes(lNum,lDen){
  // Estimates on the full strip [l,r]. At l the positive derivative is largest.
  const l=frac(lNum,lDen),r=a;
  function quadrature(x,isUpper) {
    const cap=sub(g,mul(three,x)),half=frac(1,2);
    const vtop=isUpper?cap:[cap[0]<half[0]?cap[0]:half[0],cap[1]<half[1]?cap[1]:half[1]];
    const width=div(sub(vtop,x),frac(128));
    let tot=zero;
    for(let j=0;j<128;j++) {
      const u=add(x,mul(frac(j+(isUpper?0:1)),width));
      const y=positive(sub(div(sub(g,u),x),three));
      const h=isUpper?div(y,mul(two,add(one,y))):div(mul(two,y),square(add(two,y)));
      tot=add(tot,div(h,u));
    }
    return div(mul(mul(frac(isUpper?4:2),width),tot),square(x));
  }
  const gap=sub(g,l),v=positive(sub(div(gap,l),three));
  const cl=sub(div(mul(four,add(one,series(icoeff,v))),mul(l,gap)),div(two,mul(l,sub(two,l))));
  return [quadrature(l,true)[1],sub(div(cl,two),quadrature(r,false))[1]];

  }
  function combine(lNum,lDen,leftTop){
    const [lp,rm]=slopes(lNum,lDen);
    if(lp<=0n || rm<=0n)throw Error("invalid Lipschitz constants");
    const h=frac(num*lDen-lNum*md,md*lDen), rightTop=stripCeiling(num,md);
    const L=[lp,lp],R=[rm,rm];
    const cone=div(add(add(mul(R,[leftTop,leftTop]),mul(L,[rightTop,rightTop])),mul(mul(L,R),h)),add(L,R));
    const old=stripCeiling(lNum,lDen);return cone[1]<old?cone[1]:old;
  }
  return {combine,stripCeiling};
}

function verifyRefinement() {
  // Each entry gives the roughness numerator and the exponent mesh denominator.
  const grid = [[46,186],[37,148],[40,158],[42,165],[40,156],[40,155],[42,162],[39,150],[38,146],[42,161],[68,260],[66,252],[64,244],[78,297],[82,312],[65,247],[98,372],[68,258],[72,273],[76,288],[66,250],[70,265],[74,280],[69,261],[64,242],[100,378],[63,238],[98,370],[93,351],[66,249],[70,264],[122,460],[65,245],[86,324],[90,339],[94,354],[68,256],[76,286],[63,237],[92,346],[75,282],[87,327],[66,248],[74,278],[98,368],[69,259],[97,364],[137,514],[64,240],[155,581],[111,416],[79,296],[110,412],[78,292],[93,348],[81,303],[69,258],[76,284],[68,254],[75,280],[78,291],[74,276],[66,246],[87,324],[72,268],[64,238],[70,260],[76,282],[72,267],[68,252],[70,259],[65,240],[64,236],[75,276],[42,154],[40,146],[42,153],[40,145],[45,162],[50,178]];
  let previous = null, previousUpper = 0n, largest = 0n, worst = null;
  for (const [k,m] of grid) {
    const pack = packAt(k,m,256);
    if (previous) {
      const [l,d] = previous;
      if (l*m >= k*d) throw Error("The strips must be contiguous and ordered");
      const ceiling = pack.combine(l,d,previousUpper);
      if (ceiling > largest) { largest=ceiling; worst=[l,d,k,m]; }
    }
    previousUpper = pack.stripCeiling(k,m);
    previous = [k,m];
  }
  if (grid[0][0]*93 !== 23*grid[0][1] || previous[0]*89 !== 25*previous[1]) {
    throw Error("Incorrect outer endpoints");
  }
  const upperNanounits = (largest+10n**15n-1n)/10n**15n;
  if (upperNanounits > 40785656n) throw Error("The published ceiling was exceeded");
  return {strips:grid.length-1,interiorUpper:Number(upperNanounits)/1e9,
    maximizingCertificateStrip:worst, exteriorReference:"sharp_shell_checkpoint.cjs --all-tags"};
}
if (typeof module!=="undefined" && typeof require!=="undefined") {
  module.exports={verifyRefinement};
  if (require.main===module) {
    const result=verifyRefinement();
    if(process.argv.includes("--global")) {
      const exterior=require("./sharp_shell_checkpoint.cjs").verifyAllTags();
      if(!exterior.verified || exterior.outside_candidate_upper > .038248371 ||
         exterior.roughness_candidate_interval.join(",") !== "23/93,25/89") {
        throw Error("Exterior certificate does not join to these strips");
      }
      result.globalUpper=Math.max(result.interiorUpper,exterior.outside_candidate_upper);
    }
    console.log(JSON.stringify(result,null,2));
  }
}

