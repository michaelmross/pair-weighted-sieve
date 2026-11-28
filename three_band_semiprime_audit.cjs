"use strict";
// Regenerate the right-closed twin-square audit at a=4/15, b=0.9999.
// Node.js 18+, no packages. --check compares every column of the supplied table.
const FIELDS = ["P","A","prime_count","rough_semiprimes","terminal_semiprimes","Sw_over_A",
  "Sw_fixed_over_A","Sw_open_over_A","control_b099_over_A","control_b099_open_over_A",
  "discrete_prime_model_over_A"];
const BANDS = [[10000,15000],[100000,110000],[3995000,4000000]];
function primeList(limit) {
  const composite = new Uint8Array(limit + 1);
  for (let r=2; r*r<=limit; ++r) if (!composite[r]) {
    for(let m=r*r; m<=limit; m+=r) composite[m]=1;
  }
  const primes=[];
  for(let r=2;r<=limit;++r) if (!composite[r]) primes.push(r);
  return primes;
}
function audit(P, primes) {
  const first=P*P+2, upper=(P+2)*(P+2);
  const length=upper-P*P, logP=Math.log(P), A=length/(2*logP);
  const minFactor=Math.pow(P,4/15), terminal=Math.pow(P,0.90);
  const b=0.9999, ctrl=0.99, nu=2*Math.log(P+2)/logP;
  const count=new Uint32Array(P+1), blockSize=1<<18;
  let nPrimes=0;
  for(let start=first;start<=upper;start+=2*blockSize) {
    const size=Math.min(blockSize,1+Math.floor((upper-start)/2));
    const marks=new Int32Array(size);
    for(const r of primes) {
      if(r===2) continue;
      if(r>P) break;
      let gap=(r-start%r)%r;
      if(gap%2) gap+=r;
      for(let i=gap/2;i<size;i+=r) marks[i]=marks[i]===0?r:-1;
    }
    for(let i=0;i<size;++i) {
      const r=marks[i], n=start+2*i;
      if(r===0) { if(n!==upper) ++nPrimes; }
      else if(r>minFactor && n%(r*r)!==0) ++count[r];
    }
  }
  // A zero-mark composite is exactly (P+2)^2. With precisely one marked
  // prime r, the cofactor is prime iff r^2 does not divide n. Any further
  // distinct cofactor prime <=P would already have marked the same row.
  let rough=1, tail=1, sw=1, fixed=1, ctl=1, model=0;
  for(const r of primes) {
    if(r>P) break;
    if(r<=minFactor) continue;
    const u=Math.log(r)/logP, k=count[r];
    const w=1-Math.max(0,b-u)/(3*b-nu);
    rough+=k; if(r>terminal) tail+=k;
    sw+=k*w; fixed+=k*(1-Math.max(0,b-u)/(3*b-2));
    ctl+=k*(1-Math.max(0,ctrl-u)/(3*ctrl-nu));
    model+=2*w/(r*(2-u));
  }
  return [P,A,nPrimes,rough,tail,sw/A,fixed/A,(sw-1)/A,ctl/A,(ctl-1)/A,model];
}
function main(argv) {
  const fs=require("node:fs"), path=require("node:path");
  if (argv.length>1 || argv.length===1 && !["--check","--help"].includes(argv[0])) {
    throw Error("Use --check to compare all 191 rows, or no option to write CSV.");
  }
  if(argv[0]==="--help") { console.log("node three_band_semiprime_audit.cjs [--check]"); return; }
  const check=argv[0]==="--check", primes=primeList(4000002), known=new Set(primes);
  const reference=check?fs.readFileSync(path.join(__dirname,"richert_semiprime_three_bands_191.csv"),"utf8").trim().split(/\r?\n/):[];
  if(check && reference.shift()!==FIELDS.join(","))throw Error("Reference header differs");
  if(!check) console.log(FIELDS.join(","));
  let checked=0, maxError=0;
  for(const [lo,hi] of BANDS) {
    for(const p of primes) {
      if(p<lo)continue; if(p>=hi)break;
      if(!known.has(p+2))continue;
      const actual=audit(p,primes);
      if(check){
        const wanted=(reference[checked]||"").split(",").map(Number);
        if(wanted.length!==FIELDS.length || wanted[0]!==p)throw Error("Root mismatch at "+p);
        for(let i=0;i<FIELDS.length;++i) {
          const err=Math.abs(actual[i]-wanted[i]);
          const tol=i===1?1e-8:i>=5?2e-10:0;
          if(!(err<=tol))throw Error(p+" "+FIELDS[i]+": error "+err);
          if(i>=5)maxError=Math.max(maxError,err);
        }
      } else console.log(actual.join(","));
      ++checked;
    }
  }
  if(checked!==191 || check && reference.length!==191) throw Error("Row count differs from 191");
  if(check)console.log(JSON.stringify({verified:checked,max_normalized_error:maxError},null,2));
}
if(typeof module!=="undefined") {
  module.exports={primeList,audit,BANDS,FIELDS};
  if(require.main===module)main(process.argv.slice(2));
}
