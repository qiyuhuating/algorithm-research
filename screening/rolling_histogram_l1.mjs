// Node.js: node screening/rolling_histogram_l1.mjs flights-2k.json seattle-weather.csv
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
function screen(seq,W){
 const n=seq.length-W+1,counts=new Map(),ev=new Map(),snapshot=[];
 if(n<2)throw Error("window exceeds input");
 for(let i=0;i<W;i++)counts.set(seq[i],(counts.get(seq[i])||0)+1);
 snapshot.push(new Map(counts));
 const flip=(key,t,i)=>{const id=JSON.stringify([key,t]);if(!ev.has(id))ev.set(id,[]);ev.get(id).push(i)};
 for(let i=1;i<n;i++){const a=seq[i-1],b=seq[i+W-1];if(a!==b){let ca=counts.get(a),cb=counts.get(b)||0;flip(a,ca,i);flip(b,cb+1,i);if(ca===1)counts.delete(a);else counts.set(a,ca-1);counts.set(b,cb+1)}snapshot.push(new Map(counts))}
 const P=n*(n-1)/2,d=ev.size,words=Math.ceil(d/32),bits=new Uint32Array(n*words),toggles=Array.from({length:n},()=>[]);
 let k=0,E=0,S=0;const off=i=>i*(i-1)/2,out=new Int32Array(P);
 for(const f of ev.values()){E+=f.length;S+=f.length*(f.length-1)/2;for(let a=0;a<f.length;a++){const row=off(f[a]);out[row]+=a%2?-1:1;toggles[f[a]].push(k);for(let b=0;b<a;b++)out[row+f[b]]+=a%2===b%2?-2:2}k++}
 for(let i=1;i<n;i++){const row=off(i),prev=off(i-1);let run=0;for(let j=0;j<i-1;j++){run+=out[row+j];out[row+j]=run+out[prev+j]}out[row+i-1]+=run;bits.copyWithin(i*words,(i-1)*words,i*words);for(const j of toggles[i])bits[i*words+(j>>>5)]^=1<<(j&31)}
 const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
 let checks=0;for(let i=1;i<n;i++)for(let j=0;j<i;j++){let h=0;for(let w=0;w<words;w++)h+=pop(bits[i*words+w]^bits[j*words+w]);if(out[off(i)+j]!==h)throw Error("bitset mismatch");checks++}
 let oracle=0;for(let t=0;t<Math.min(P,4096);t++){let i=1+(t*97%(n-1)),j=(t*313+17)%i;const a=snapshot[i],b=snapshot[j];let h=0;for(const [key,v] of a)h+=Math.abs(v-(b.get(key)||0));for(const [key,v] of b)if(!a.has(key))h+=v;if(h!==out[off(i)+j])throw Error("histogram mismatch");oracle++}
 const base=P*(Math.ceil(d/64)+1),delta=P+E+S;
 return {window:W,versions:n,categories:new Set(seq).size,variable_threshold_features:d,flip_events:E,pair_updates:S,output_pairs:P,baseline_64bit_proxy:base,delta_proxy:delta,proxy_ratio:+(base/delta).toFixed(4),full_unary_bitset_checks:checks,direct_histogram_checks:oracle,correct:true}
}
const inputs=[
{path:process.argv[2],sha:"d9221dc7cd477209bf87e680be3c881d8fee53cd",parse:s=>JSON.parse(s).map((x,i)=>({...x,i})).sort((a,b)=>a.date.localeCompare(b.date)||a.i-b.i).map(x=>x.origin+"-"+x.destination)},
{path:process.argv[3],sha:"0f38b53bdc1c42c5e5d484f33b9d4d7b229e0e59",parse:s=>s.trim().split(/\r?\n/).slice(1).map(x=>x.split(",")).sort((a,b)=>a[0].localeCompare(b[0])).map(a=>a[5])}
];
for(const {path,sha,parse} of inputs){
 if(!path)throw Error("Provide both dataset files");
 const raw=readFileSync(path);
 const actual=createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
 if(actual!==sha)throw Error("Git blob mismatch: "+path);
 const seq=parse(raw.toString("utf8"));
 console.log(JSON.stringify({path,records:seq.length,results:[64,256,1024].map(w=>screen(seq,w))},null,2));
}
