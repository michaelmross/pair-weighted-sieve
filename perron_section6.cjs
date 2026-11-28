#!/usr/bin/env node
/*
 * Gaussian Perron audit for Section 6, c=.90, a=.25, b=.98.
 * Node.js 18+; no npm packages. Run with --help for commands and output.
 * All four columns use the same Gaussian in log n, with both integer endpoints
 * moved right by 1/2. No zeta evaluations or oscillatory quadrature are needed
 * for the production sums. Self-test independently integrates a Perron kernel.
 */
"use strict";
const FIELDS = ["T", "S", "F_C", "R", "Z_direct"];
const REFERENCE = ["sum_t_p_D_z_over_A", "minus_sum_D_pminus_over_A",
    "D_C_over_A", "repeated_prime_correction_over_A", "Z_le_090_direct_over_A"];
const DEFAULT = {root:104309, cohort:false, scales:[1,2,4,8,16,32,64,128,256,512],
    halo:9, height:9, reference:null, outDir:"perron_audit", selfTest:false};
const HELP = [
    "Gaussian Perron audit (Node.js 18+, no packages)",
    "  node perron_section6.cjs --self-test",
    "  node perron_section6.cjs --root 104309 --out-dir pilot",
    "  node perron_section6.cjs --cohort --reference richert_buchstab_brackets_96.csv --out-dir cohort",
    "  Options: --scales 1,2,4,8,16,32,64,128,256,512   --halo 9   --height 9",
    "  --cohort enumerates all twin lower primes 100000 <= P < 110000 (96 roots).",
    "  --root accepts one integer P >= 101. c=.90 throughout. Progress goes to stderr.",
    "  tau=X/L; scale k has width h=1/(k*tau) in log n. Each row is normalized by A.",
    "  lowpasses.csv: Gaussian full-series sums, physical halo and vertical tail bounds.",
    "  bands.csv: first low-pass, finer minus coarser low-passes, sharp minus finest.",
    "  checks.csv: sharp sums, edge corrections, reconstruction and optional archive checks.",
    "  covariance.csv: full sample Cov(T_i,S_j) matrix including the sharp residual (cohort only).",
    "  summary.json: conventions, covariance closure, sample size and numerical error indicators.",
    "  Output files are replaced in --out-dir. The cohort scans each expanded interval separately.",
    "  Halo and height bounds are analytic truncation bounds, excluding floating-point rounding.",
    "  The production calculation sums inverse-Mellin kernels over integers. It integrates",
    "  all frequencies analytically; --height controls the reported bound at V=height/h.",
    "  Band differences have overlapping Gaussian responses. The sharp residual has no",
    "  finite upper frequency cutoff. The default root is a smoke test, not a covariance sample."
].join("\n");

function must(condition, message) { if (!condition) throw new Error(message); }
function near(x,y,tol,what) { must(Math.abs(x-y)<=tol, what+" discrepancy: "+(x-y)); }
function sum(xs) { return xs.reduce((a,b)=>a+b,0); }
function sieve(n) {
    const marked=new Uint8Array(n+1), primes=[];
    for(let p=2;p<=n;p++) if(!marked[p]) {
        primes.push(p);
        for(let k=p*p;k<=n;k+=p) marked[k]=1;
    }
    return primes;
}
function twinRoots() {
    const ps=sieve(110001), set=new Set(ps);
    return ps.filter(p=>p>=100000 && p<110000 && set.has(p+2));
}
function options(argv) {
    const o={...DEFAULT}, seen=new Set();
    for(let j=0;j<argv.length;j++) {
        const flag=argv[j]; must(!seen.has(flag),"Duplicate option "+flag); seen.add(flag);
        if(flag==="--help"||flag==="-h") { o.help=true; continue; }
        if(flag==="--cohort") { o.cohort=true; continue; }
        if(flag==="--self-test") { o.selfTest=true; continue; }
        must(["--root","--scales","--halo","--height","--reference","--out-dir"].includes(flag),"Unknown option "+flag);
        const val=argv[++j]; must(val && !val.startsWith("--"),"Missing value for "+flag);
        if(flag==="--root") o.root=Number(val);
        if(flag==="--scales") o.scales=val.split(",").map(Number);
        if(flag==="--halo") o.halo=Number(val);
        if(flag==="--height") o.height=Number(val);
        if(flag==="--reference") o.reference=val;
        if(flag==="--out-dir") o.outDir=val;
    }
    must(!(o.cohort&&seen.has("--root")),"Choose a root or the cohort.");
    must(Number.isSafeInteger(o.root) && o.root>=101 && o.root<=16000000,"Root outside supported range [101,16000000].");
    must(o.scales.length>0 && o.scales.every((v,i)=>Number.isFinite(v)&&v>=0.25&&v<=1e9&&(!i||v>o.scales[i-1])),
         "Scales must increase strictly in [0.25,1e9].");
    for(const key of ["halo","height"]) must(Number.isFinite(o[key])&&o[key]>=4&&o[key]<=16,key+" must be in [4,16].");
    return o;
}

// Normal upper-tail values on a fine grid. Integrate phi backwards from 12
// using a local Taylor antiderivative, avoiding subtraction from 1 in the tails.
const STEP=1/256, GRID=12*256, density=new Float64Array(GRID+1),
    tail=new Float64Array(GRID+1), INV_SQRT_2PI=1/Math.sqrt(2*Math.PI);
function phi(x) { return Math.exp(-0.5*x*x)*INV_SQRT_2PI; }
function localIntegral(x,d,f) {
    const x2=x*x;
    return f*d*(1+d*(-x/2+d*((x2-1)/6+d*(x*(3-x2)/24+d*((x2*x2-6*x2+3)/120))))); 
}
for(let i=GRID;i>=0;i--) {
    const x=i*STEP; density[i]=phi(x);
    tail[i]=i===GRID?density[i]/x*(1-1/(x*x)+3/x**4):
        tail[i+1]+localIntegral(x,STEP,density[i]);
}
function qpos(x) {
    if(x>=12) return x<38?phi(x)/x*(1-1/(x*x)+3/x**4):0;
    const i=Math.round(x/STEP), a=i*STEP;
    return tail[i]-localIntegral(a,x-a,density[i]);
}
function gaussianWindow(lo,hi) {
    if(lo>=0) return qpos(lo)-qpos(hi);
    if(hi<=0) return qpos(-hi)-qpos(-lo);
    return 1-qpos(-lo)-qpos(hi);
}
class Accumulator {
    constructor(){this.value=new Float64Array(FIELDS.length);this.carry=new Float64Array(FIELDS.length);}
    add(coeff,w){for(let i=0;i<FIELDS.length;i++){
        const y=coeff[i]*w-this.carry[i], next=this.value[i]+y;
        this.carry[i]=(next-this.value[i])-y; this.value[i]=next;
    }}
    normalized(A){return Array.from(this.value,v=>v/A);}
}
function bounds(x,b,L,A,z,tMax,absSeries,sigma,h,K,kHeight) {
    // Outside the physical halo there are contributions only at |N(0,1)|>K.
    // A shifted interval contains <= L exp(h|v|)+1 integers; v_p costs are
    // bounded by tMax log(n)/log(z) on rough rows. Mills gives Q(w)<=phi(w)/w.
    const d=h*tMax/Math.log(z), base=1+tMax*Math.log(b)/Math.log(z), w=K-h;
    must(w>0,"Halo too small for this log width.");
    const haloBound=2*(L+1)*Math.exp(h*h/2)*phi(w)*((base+d*h)/w+d)/A;
    // Both tails of the vertical integral, using absolute convergence at sigma.
    const heightBound=(b**sigma+x**sigma)*absSeries*Math.exp((h*sigma)**2/2-kHeight**2/2)
        /(Math.PI*kHeight**2*A);
    return {halo_bound_over_A:haloBound,T_cut:kHeight/h,height_bound_over_A:heightBound};
}
function audit(P,opt) {
    const X=P*P,B=(P+2)**2,L=B-X,x=X+0.5,b=B+0.5,A=L/Math.log(X),tau=X/L;
    const widths=opt.scales.map(k=>1/(k*tau)), haloH=widths[0]*opt.halo;
    const first=Math.max(1,Math.floor(x*Math.exp(-haloH))-1), last=Math.ceil(b*Math.exp(haloH))+1;
    must(Number.isSafeInteger(last) && last<2**51,"Expanded support exceeds safe endpoint precision.");
    const ps=sieve(Math.ceil(Math.sqrt(last))+1), z=P**.25,C=P**.90,logY=.98*Math.log(P);
    const kappa=3-Math.log(B)/logY,sigma=1+1/Math.log(X), tag=new Float64Array(Math.floor(C)+1);
    // C<P and last>B, so ps includes all possible tagged primes.
    let tMax=0,tagNorm=0;
    for(const p of ps) if(p>z && p<=C) {
        tag[p]=(1-Math.log(p)/logY)/kappa; tMax=Math.max(tMax,tag[p]);
        tagNorm+=tag[p]/Math.expm1(sigma*Math.log(p));
    }
    const norm=(1+1/(sigma-1))*(1+tagNorm);
    const acc=widths.map(()=>new Accumulator()), sharp=new Accumulator();
    const block=131072,omSign=new Int8Array(block),rem=new Float64Array(block),
        distinct=new Float64Array(block),extra=new Float64Array(block),coeff=new Float64Array(5);
    for(let start=first;start<=last;start+=block) {
        const end=Math.min(start+block-1,last), count=end-start+1;
        omSign.fill(1,0,count);distinct.fill(0,0,count);extra.fill(0,0,count);
        for(const p of ps) {
            if(p>z) break;
            for(let i=(p-start%p)%p;i<count;i+=p) omSign[i]=0;
        }
        for(let i=0;i<count;i++) rem[i]=start+i;
        for(const p of ps) {
            if(p*p>end) break;
            if(p<=z) continue;
            const wt=p<=C?tag[p]:0;
            for(let i=(p-start%p)%p;i<count;i+=p) {
                if(!omSign[i])continue;
                let r=rem[i], v=0;
                do { r/=p; v++; } while(r%p===0);
                rem[i]=r;
                if(v%2)omSign[i]=-omSign[i];
                if(wt) { distinct[i]+=wt; extra[i]+=(v-1)*wt; }
            }
        }
        for(let i=0;i<count;i++) {
            let sign=omSign[i]; if(!sign)continue;
            let distinctWeight=distinct[i];const left=rem[i];
            if(left>1) {sign=-sign;if(left<=C)distinctWeight+=tag[left];}
            const n=start+i, terminal=distinctWeight===0;
            coeff[0]=-sign*distinctWeight;
            coeff[1]=terminal?0:sign;
            coeff[2]=terminal?sign:0;
            coeff[3]=-sign*extra[i];
            coeff[4]=sign*(1-(distinctWeight+extra[i]));
            if(n>X && n<=B) sharp.add(coeff,1);
            const ux=Math.log1p((x-n)/n), ub=Math.log1p((b-n)/n);
            for(let j=0;j<widths.length;j++) {
                const h=widths[j], w=gaussianWindow(ux/h,ub/h);
                if(w)acc[j].add(coeff,w);
            }
        }
    }
    const low=acc.map(q=>q.normalized(A)), direct=sharp.normalized(A);
    const budgets=widths.map(h=>bounds(x,b,L,A,z,tMax,norm,sigma,h,opt.halo,opt.height));
    const bands=low.map((row,j)=>row.map((v,i)=>j?v-low[j-1][i]:v));
    bands.push(direct.map((v,i)=>v-low[low.length-1][i]));
    const addError=Math.max(...[...low,direct].map(row=>Math.abs(sum(row.slice(0,4))-row[4])));
    const closure=Math.max(...direct.map((v,i)=>Math.abs(sum(bands.map(row=>row[i]))-v)));
    must(addError<2e-10 && closure<2e-10,"Numerical reconstruction failed for root "+P);
    return {P,A,tau,widths,low,direct,bands,budgets,addError,closure,first,last};
}

function kernelByQuadrature(n,x,b,sigma,h) {
    // Independent finite-height contour check (small non-oscillatory test case).
    const pieces=16384,end=12,delta=end/pieces,a=sigma*h;
    const lo=Math.log(x/n)/h,hi=Math.log(b/n)/h;
    function real(v) {
        const er=Math.exp(a*hi),el=Math.exp(a*lo);
        const re=er*Math.cos(v*hi)-el*Math.cos(v*lo);
        const im=er*Math.sin(v*hi)-el*Math.sin(v*lo);
        const co=Math.cos(a*v),si=Math.sin(a*v);
        return Math.exp((a*a-v*v)/2)*(a*(re*co-im*si)+v*(im*co+re*si))/(a*a+v*v);
    }
    let total=real(0)+real(end);
    for(let i=1;i<pieces;i++)total+=(i%2?4:2)*real(i*delta);
    return total*delta/(3*Math.PI);
}
function covariance(x,y) {
    const n=x.length,mx=sum(x)/n,my=sum(y)/n;
    return sum(x.map((v,i)=>(v-mx)*(y[i]-my)))/(n-1);
}
function correlation(x,y){const denom=Math.sqrt(covariance(x,x)*covariance(y,y));return denom?covariance(x,y)/denom:null;}
function bandNames(scales){return scales.map((s,j)=>j?"detail_"+scales[j-1]+"_to_"+s:"low_"+s).concat("sharp_edge");}
function covarianceTable(roots,names) {
    if(roots.length<2)return {rows:[],sharp_cov:null,sharp_corr:null,covariance_sum:null,closure:null};
    const t=roots.map(r=>r.direct[0]),s=roots.map(r=>r.direct[1]),sc=covariance(t,s);
    const rows=[];
    for(let i=0;i<names.length;i++)for(let j=0;j<names.length;j++) {
        const v=covariance(roots.map(r=>r.bands[i][0]),roots.map(r=>r.bands[j][1]));
        rows.push([names[i],names[j],v,sc?v/sc:null]);
    }
    const recon=sum(rows.map(row=>row[2])), closure=Math.abs(sc-recon);
    must(closure<1e-12*Math.max(1,Math.abs(sc)),"Cross-band covariance failed to close.");
    return {rows,sharp_cov:sc,sharp_corr:correlation(t,s),covariance_sum:recon,closure};
}
function selfTest(){
    near(qpos(0),.5,4e-14,"normal Q(0)");
    near(qpos(1),.15865525393145705,2e-14,"normal Q(1)");
    near(qpos(5),2.866515718791933e-7,4e-18,"normal Q(5)");
    for(const n of [98,102,106,110]){
        const x=100.5,b=107.5,h=.025,sigma=1.1;
        near(kernelByQuadrature(n,x,b,sigma,h),gaussianWindow(Math.log(x/n)/h,Math.log(b/n)/h),
            1e-11,"Gaussian versus vertical contour at n="+n);
    }
    const o={...DEFAULT,scales:[1,8],halo:9};
    const a=audit(104309,o);
    const expectedSharp=[.013043836702449,.793603959425811,-.783467895454920,-.000554180832266,.022625719841074];
    const expectedLow=[[.002882078173559,.790866158764615,-.796448007044608,.000424989156968],
                       [.012995317419657,.791667222572934,-.785525217834806,-.000519441631182]];
    a.direct.forEach((v,i)=>near(v,expectedSharp[i],4e-12,"sharp "+FIELDS[i]));
    a.low.forEach((row,j)=>expectedLow[j].forEach((v,i)=>near(row[i],v,5e-10,"lowpass "+FIELDS[i])));
    // A sample with known cross-band terms, so a diagonal-only computation fails.
    const mock=[1,2,4].map(k=>({bands:[[k,2*k],[3*k,-k]],direct:[4*k,k]}));
    near(covarianceTable(mock,["a","b"]).sharp_corr,1,1e-15,"covariance correlation");
    return a;
}
function referenceMap(source) {
    const lines=source.trim().replace(/^\uFEFF/,"").split(/\r?\n/);
    const start=lines.findIndex(l=>l.split(",").includes("D_C_over_A"));
    must(start>=0,"Reference CSV has no known header.");
    const header=lines[start].split(","),id=header.indexOf("P"),ix=REFERENCE.map(k=>header.indexOf(k));
    must(id>=0 && ix.every(n=>n>=0),"Reference CSV is missing required Buchstab columns.");
    const refs=new Map();
    for(const line of lines.slice(start+1)){if(!line.trim())continue;const col=line.split(","),p=Number(col[id]);
        const vals=ix.map(k=>col[k] && col[k].trim()!==""?Number(col[k]):NaN);
        must(Number.isInteger(p)&&p>0&&!refs.has(p)&&vals.every(Number.isFinite),"Malformed or duplicate reference row.");
        refs.set(p,vals);}
    return refs;
}
function csvCell(v){if(v==null)return "";const s=String(v);return /[",\r\n]/.test(s)?'"'+s.replace(/"/g,'""')+'"':s;}
function saveResults(fs,path,dir,roots,opt,cov){
    fs.mkdirSync(dir,{recursive:true});
    function write(name,header,rows) {
        fs.writeFileSync(path.join(dir,name),[header,...rows].map(row=>row.map(csvCell).join(",")).join("\n")+"\n","utf8");
    }
    const names=bandNames(opt.scales);
    write("lowpasses.csv",["P","scale","h","tau",...FIELDS,"halo_bound_over_A","T_cut","height_bound_over_A"],
        roots.flatMap(r=>r.low.map((v,j)=>{const e=r.budgets[j];return [r.P,opt.scales[j],r.widths[j],r.tau,...v,e.halo_bound_over_A,e.T_cut,e.height_bound_over_A];})));
    write("bands.csv",["P","band",...FIELDS],roots.flatMap(r=>r.bands.map((v,j)=>[r.P,names[j],...v])));
    write("checks.csv",["P","A","first_scanned","last_scanned",...FIELDS.map(k=>"sharp_"+k),...FIELDS.map(k=>"sharp_minus_finest_"+k),
        "max_component_sum_error","max_band_closure_error","max_reference_error"],
        roots.map(r=>[r.P,r.A,r.first,r.last,...r.direct,...r.bands[r.bands.length-1],r.addError,r.closure,r.refError]));
    write("covariance.csv",["T_band","S_band","sample_covariance","share_of_sharp_covariance"],cov.rows);
    const summary={roots:roots.length,scales:opt.scales,halo_sigma:opt.halo,vertical_height_times_h:opt.height,
        normalization:"Each value divided by that root's L/log(X); covariance uses n-1.",
        filters:"Gaussian log-endpoint shifts. Detail = finer minus coarser. Final row = measured sharp minus finest.",
        truncation:"Bounds per component in units of A. The finite-height result differs from the reported physical low-pass by at most halo_bound + height_bound, apart from floating point. Difference bands add the two scale bounds.",
        edge:"Sharp-minus-finest is measured, not assumed small. Closure alone is bookkeeping; compare checks.csv with the external sharp reference.",
        validation:"--self-test checks the Gaussian inverse against vertical quadrature, and two P=104309 low-passes against independent numbers.",
        sharp_cov_T_S:cov.sharp_cov,sharp_corr_T_S:cov.sharp_corr,band_cov_sum:cov.covariance_sum,covariance_closure:cov.closure,
        reference_used:opt.reference,peak_component_error:Math.max(...roots.map(r=>r.addError))};
    fs.writeFileSync(path.join(dir,"summary.json"),JSON.stringify(summary,null,2)+"\n","utf8");
    return summary;
}
function main(argv,fs,path,log,progress){
    const opt=options(argv);
    if(opt.help){log(HELP);return;}
    if(opt.selfTest){selfTest();log("PASS: four vertical kernel tests, sharp and smoothed root checks, covariance closure.");return;}
    const refs=opt.reference?referenceMap(fs.readFileSync(opt.reference,"utf8")):null;
    const roots=opt.cohort?twinRoots():[opt.root];
    if(opt.cohort)must(roots.length===96,"Twin-root enumeration failed.");
    if(refs)for(const p of roots)must(refs.has(p),"Root missing from reference: "+p);
    const results=[];
    for(let j=0;j<roots.length;j++){
        const p=roots[j],r=audit(p,opt);
        if(refs){r.refError=Math.max(...refs.get(p).map((v,i)=>Math.abs(v-r.direct[i])));
            must(r.refError<2e-10,"Archived sharp columns disagree at P="+p+": "+r.refError);}
        results.push(r);progress("Root "+(j+1)+"/"+roots.length+"  P="+p);
    }
    const cov=covarianceTable(results,bandNames(opt.scales));
    saveResults(fs,path,opt.outDir,results,opt,cov);
    log("Saved "+results.length+" root(s) to "+opt.outDir+
        (cov.sharp_corr==null?"":". Sharp Corr(T,S) = "+cov.sharp_corr.toFixed(8)));
}
if(require.main===module){
    try{main(process.argv.slice(2),require("node:fs"),require("node:path"),console.log,console.error);}
    catch(err){console.error("perron_section6: "+err.message);process.exitCode=1;}
}
module.exports={audit,options,twinRoots,covarianceTable,bandNames,selfTest,main,gaussianWindow,kernelByQuadrature};
