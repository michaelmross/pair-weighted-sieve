"use strict";
function table(text) {
  const lines=text.trim().split(/\r?\n/), fields=lines.shift().split(",");
  return lines.map(l=>Object.fromEntries(l.split(",").map((v,i)=>[fields[i],Number(v)])));
}
function mean(v){return v.reduce((a,b)=>a+b,0)/v.length;}
function cov(a,b){const ma=mean(a),mb=mean(b);return a.reduce((s,v,i)=>s+(v-ma)*(b[i]-mb),0)/(a.length-1);}
function corr(a,b){return cov(a,b)/Math.sqrt(cov(a,a)*cov(b,b));}
function summary(main,perron) {
  const out=[];
  for(const [lo,hi] of [[10000,15000],[100000,110000],[3995000,4000000]]) {
    const d=main.filter(r=>lo<=r.P && r.P<hi), p=perron.filter(r=>lo<=r.P && r.P<hi);
    if(d.length!==p.length || p.some((r,i)=>r.P!==d[i].P || r.sharp_prime_count!==d[i].prime_count || r.sweep_prime_count!==d[i].prime_count || Math.round(r.terminal_semiprimes_sharp_over_A*d[i].A)!==d[i].terminal_semiprimes)) throw Error("Archived counts disagree on "+lo);
    const pick=k=>p.map(r=>r[k]), sm=d.map(r=>r.Sw_over_A), mod=d.map(r=>r.discrete_prime_model_over_A);
    const T=pick("T_sharp_over_A"),S=pick("S_sharp_over_A"),T8=pick("T_8tau_over_A"),S8=pick("S_8tau_over_A");
    const Z=pick("Z_le_090_sharp_over_A"),Z8=pick("Z_le_090_8tau_over_A"),h=pick("H_sharp_over_A"),h8=pick("H_8tau_over_A"),dc=pick("D_C_sharp_over_A"),dc8=pick("D_C_8tau_over_A");
    const hiValue=Math.max(...sm);
    out.push({root_band:[lo,hi],roots:d.length,Sw_min:Math.min(...sm),Sw_mean:mean(sm),Sw_max:hiValue,root_of_max:d[sm.indexOf(hiValue)].P,discrete_model_mean:mean(mod),sharp_TS_correlation:corr(T,S),eight_tau_TS_correlation:corr(T8,S8),TS_covariance_retained:cov(T8,S8)/cov(T,S),DC_H_covariance_retained:cov(dc8,h8)/cov(dc,h),Z_variance_retained:cov(Z8,Z8)/cov(Z,Z),Z_correlation:corr(Z,Z8),edge_rms_times_sqrt_meanA:Math.sqrt(mean(Z.map((v,i)=>(v-Z8[i])**2))*mean(d.map(r=>r.A)))});
  }
  if(out.map(r=>r.roots).join(",")!=="67,96,28")throw Error("Incomplete cohort");
  return out;
}
if(typeof module!=="undefined") {
  module.exports={table,summary};if(require.main===module){
    const fs=require("node:fs"),path=require("node:path");
    const read=name=>table(fs.readFileSync(path.join(__dirname,name),"utf8"));
    console.log(JSON.stringify(summary(read("richert_semiprime_three_bands_191.csv"),read("perron_8tau_three_bands_191.csv")),null,2));
  }
}
