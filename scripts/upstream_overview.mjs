// Generate the bilingual PR #18 comparison from archived summaries, not new timings.
import { readFileSync, writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { resolve } from "node:path";
const root=fileURLToPath(new URL("../",import.meta.url));
const read=p=>JSON.parse(readFileSync(resolve(root,p),"utf8"));
function collect(m4,ry,tm,tr){
  const key=x=>[x.n,x.bits,x.cpu,x.algorithm,x.direction].join("/");
  const m=new Map(tm.cases.map(x=>[key(x),x])), r=new Map(tr.cases.map(x=>[key(x),x]));
  const frozen=tm.cases.filter(x=>x.source_wins===2&&x.source_speedup>1.05).map(x=>{const y=r.get(key(x));if(!y||y.source_speedup!==x.source_speedup||y.first!==x.first||y.second!==x.second||y.layout!==x.layout)throw Error("Transfer mismatch");return {x,y}});
  const pass=x=>x.target_speedup>1.05&&x.target_speedups.every(v=>v>1);
  const get=(s,n,b,d,f)=>{const a=s.selected.filter(x=>x.n===n&&x.bits===b&&x.direction===d&&x.family===f&&x.suite===(d==="circular"?"filter":"complex"));if(a.length!==1)throw Error("Missing selected row");return a[0]};
  const rows=[];
  for(const n of [96,120,1008])for(const b of [32,64])rows.push({n,b,dirs:["forward","inverse"],m:["forward","inverse"].map(d=>get(m4,n,b,d,"good_thomas")),r:["forward","inverse"].map(d=>get(ry,n,b,d,"columns"))});
  for(const n of [120,1008])for(const b of [32,64])rows.push({n,b,dirs:["circular"],m:[get(m4,n,b,"circular","internal")],r:[get(ry,n,b,"circular","columns")]});
  const rr=rows.flatMap(x=>x.r),mm=rows.flatMap(x=>x.m);
  if(frozen.length!==10||frozen.filter(z=>pass(z.x)).length!==4||frozen.filter(z=>pass(z.y)).length!==6||rr.length!==16||rr.filter(x=>x.previous_process_speedups.every(v=>v>1)).length!==16||rr.filter(x=>x.previous_speedup>1.05).length!==14||mm.length!==16||rr.some(x=>x.wins!==4))throw Error("Headline evidence changed");
  return {rows,frozen,pass,rr,mm};
}
function render(data,ja){
  const {rows,frozen,pass,rr}=data;
  const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const t=(x,y,s,opt="")=>`<text x="${x}" y="${y}" ${opt}>${esc(s)}</text>`;
  const rect=(x,y,w,h,fill,rx=10)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${rx}" fill="${fill}"/>`;
  const title=ja?"上流FFT最適化：CPUごとに異なる勝ち筋":"Upstream FFT: different winning paths";
  const subtitle=ja?"PR #18 · 同じCPU内の既存対照 ÷ 候補（1より大きいほど高速）":"PR #18 · Selected ordinary control / candidate on each host (>1 is faster)";
  const items=[];
  items.push(`<svg xmlns="http://www.w3.org/2000/svg" width="960" height="782" viewBox="0 0 960 782" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(subtitle)}. ${esc(ja?"EPYCで選択した10候補のうちMacで4、Ryzenで6が再現。複素FFTと固定フィルタ全16条件を比較。":"Four of ten frozen EPYC choices replicated on M4 and six on Ryzen. All 16 complex FFT and filter cases shown.")}</desc><g font-family="system-ui, -apple-system, sans-serif" fill="#172b3a">`,rect(0,0,960,782,"#f7f9fc",16));
  items.push(t(32,47,title,'font-size="31" font-weight="750"'),t(32,76,subtitle,'font-size="17" fill="#40566a"'));
  const cards=[{x:32,w:284,v:"4 / 10",a:"M4 Pro",b:ja?"EPYC候補を再現":"Frozen EPYC wins replicated"},{x:338,w:284,v:"6 / 10",a:"Ryzen 5825U",b:ja?"EPYC候補を再現":"Frozen EPYC wins replicated"},{x:644,w:284,v:"16 / 16",a:ja?"Ryzen 列変換":"Ryzen in-place columns",b:ja?"従来最速に全評価で勝利":"Beat best previous method in all trials"}];
  for(const c of cards){items.push(rect(c.x,98,c.w,111,"#e5edf6"),t(c.x+15,123,c.a,'font-size="17" font-weight="650"'),t(c.x+15,164,c.v,'font-size="35" font-weight="800" fill="#125d75"'),t(c.x+15,190,c.b,'font-size="13" fill="#38536b"'))}
  items.push(t(32,242,ja?"全変換の速度比（各CPUで候補を選択）":"Full-transform speedups (locally selected candidates)",'font-size="22" font-weight="700"'));
  items.push(t(37,273,ja?"変換・精度":"Transform / precision",'font-size="16" font-weight="650"'),t(476,273,"M4 Pro",'font-size="18" text-anchor="middle" font-weight="700"'),t(789,273,"Ryzen 5825U",'font-size="18" text-anchor="middle" font-weight="700"'));
  items.push(t(476,294,ja?"従来のGood–Thomas配置":"Earlier Good–Thomas layouts",'font-size="13" fill="#506579" text-anchor="middle"'),t(789,294,ja?"新しい列変換":"New in-place columns",'font-size="13" fill="#506579" text-anchor="middle"'));
  function val(x,y,w,v){const good=v>1.05,slow=v<0.95;return rect(x,y,w,31,good?"#d9eee5":slow?"#fae4de":"#e8edf2",6)+t(x+w/2,y+21,v.toFixed(3)+"×",`font-size="18" font-weight="700" text-anchor="middle" fill="${good?"#145c43":slow?"#943b2b":"#425568"}"`)}
  let y=304;
  for(let i=0;i<rows.length;i++){const q=rows[i];if(i===6){items.push(`<path d="M32 ${y+1}H928" stroke="#c4d0dc"/>`);y+=10}
    if(i%2===0)items.push(rect(32,y,896,38,"#eff3f8",5));
    const lab=(q.dirs.length===2?(ja?"複素FFT ":"Complex FFT "):(ja?"固定フィルタ ":"Prepared filter "))+q.n.toLocaleString("en-US")+" · f"+q.b;
    items.push(t(43,y+25,lab,'font-size="18" font-weight="600"'));
    for(const [a,x] of [[q.m,332],[q.r,644]]){if(a.length===2){items.push(val(x,y+3,140,a[0].speedup),val(x+148,y+3,140,a[1].speedup))}else items.push(val(x,y+3,288,a[0].speedup))}
    y+=40;
  }
  items.push(t(32,733,ja?"複素FFTは左が順変換・右が逆変換。固定フィルタはFFT＋積＋IFFT。":"Complex FFT: forward / inverse. Prepared filter: FFT + product + IFFT.",'font-size="15" fill="#3f5568"'));
  items.push(t(32,755,ja?"各ホストの比較は4評価プロセス。Macでは新しい列変換を未計測。外部ライブラリ比較ではない。":"Four held-out processes per host; new columns not timed on M4. No external-library comparison.",'font-size="14" fill="#3f5568"'));
  items.push("</g></svg>\n");return items.join("\n");
}
const data=collect(read("results/raw/upstream-pipeline-m4-pro-20261129/summary.json"),read("results/raw/upstream-pipeline-ryzen-5825u-20261129/summary.json"),read("results/derived/upstream/epyc-to-m4.json"),read("results/derived/upstream/epyc-to-ryzen-5825u.json"));
const check=process.argv.includes("--check");
for(const ja of [false,true]){const path=resolve(root,"docs/figures/upstream-comparison"+(ja?".ja":"")+".svg"), svg=render(data,ja);if(check){if(readFileSync(path,"utf8")!==svg)throw Error("Stale figure: "+path);}else writeFileSync(path,svg,"utf8");console.log((check?"Verified ":"Wrote ")+path);}
