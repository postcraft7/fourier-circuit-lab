// Public overview of the latest dataflow benchmarks, generated from archived raw samples.
export function buildLaunchFigures(forwardCsv, appsJsonl, latencyJsonl) {
  const check=(x,m)=>{if(!x)throw Error(m)};
  const median=xs=>{check(xs.length>0,"empty timing group");const x=xs.slice().sort((a,b)=>a-b),m=Math.floor(x.length/2);return x.length%2?x[m]:(x[m-1]+x[m])/2};
  const q99=xs=>xs.slice().sort((a,b)=>a-b)[Math.ceil(.99*xs.length)-1];
  const records=s=>s.trim().split(/\r?\n/).map(JSON.parse);
  const csv=forwardCsv.trim().split(/\r?\n/),header=csv.shift();
  check(header==="trial,build,n,method,round,reps,elapsed_ns,relative_l2,max_abs_error","unexpected forward CSV schema");
  const f=csv.map(s=>{const [trial,build,n,method,round,reps,ns]=s.split(",");return{trial:+trial,build,n:+n,method,round:+round,reps:+reps,ns:+ns}});
  const apps=records(appsJsonl),lat=records(latencyJsonl);
  check(apps.shift().trials===4&&lat.shift().trials===16,"unexpected trial counts");
  const forward=(n,method,build="optimized")=>{
    const rows=f.filter(x=>x.n===n&&x.method===method&&x.build===build);
    check(rows.length===96&&rows.every(x=>x.reps>0&&x.ns>0),"invalid forward samples");
    return {median:median(rows.map(x=>x.ns/x.reps)),process:Array.from({length:4},(_,i)=>{const xs=rows.filter(x=>x.trial===i);check(xs.length===24&&new Set(xs.map(x=>x.round)).size===24,"incomplete process");return median(xs.map(x=>x.ns/x.reps))})};
  };
  const app=(workload,args,build="optimized")=>{
    const rows=apps.filter(x=>x.workload===workload&&x.build===build&&x.args.join("/")===args.join("/")).sort((a,b)=>a.trial-b.trial);
    check(rows.length===4&&new Set(rows.map(x=>x.trial)).size===4,"missing app process");
    const groups=rows.map(x=>x.data.blocks_ns??x.data.samples_ns);
    check(groups.every(x=>x.length&&x.every(v=>Number.isFinite(v)&&v>0)),"invalid app samples");
    return {median:median(groups.flat()),p99:q99(groups.flat()),process:groups.map(median)};
  };
  const follow=(args)=>{
    const rows=lat.filter(x=>x.build==="optimized"&&x.args.join("/")===args.join("/")).sort((a,b)=>a.trial-b.trial);
    check(rows.length===16&&new Set(rows.map(x=>x.trial)).size===16,"missing follow-up process");
    const groups=rows.map(x=>x.samples_ns);check(groups.every(x=>x.length&&x.every(v=>Number.isFinite(v)&&v>0)),"invalid follow-up samples");
    return {median:median(groups.flat()),p99:q99(groups.flat()),process:groups.map(median)};
  };
  const base=forward(2048,"newton8","main"),v=forward(2048,"vdsp"),n=forward(2048,"newton8"),cl=forward(2048,"classical"),rf=forward(2048,"realfft");
  const small=forward(256,"newton8"),sv=forward(256,"vdsp"),big=forward(8192,"newton8"),bv=forward(8192,"vdsp");
  const wins=(x,y)=>x.process.filter((v,i)=>v<y.process[i]).length;
  const aud=app("audio",["p5-newton8","64","2048","32"]),av=app("audio",["vdsp","64","2048","32"]),ac=app("audio",["p5-radix2","64","2048","32"]);
  const img=app("image",["v4-newton8","1024","63","256"]),iv=app("image",["vdsp","1024","63","256"]),ic=app("image",["v4-radix2","1024","63","256"]),ir=app("image",["realfft","1024","63","256"]);
  const w=follow(["wht","v4","contracted"]),wc=follow(["wht","v4","classical"]);
  const out={};
  const C={ink:"#172b41",muted:"#526477",grid:"#dce5ed",teal:"#087d79",blue:"#4777b9",orange:"#bb633d",gray:"#8e9eb0",pale:"#e1f3ef",light:"#edf3f8"};
  const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const text=(x,y,s,size=20,weight=400,fill=C.ink,anchor="start")=>`<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}" fill="${fill}" text-anchor="${anchor}">${esc(s)}</text>`;
  const rect=(x,y,w,h,fill,rx=4)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${rx}" fill="${fill}"/>`;
  const line=(x,y,x2,y2)=>`<line x1="${x}" y1="${y}" x2="${x2}" y2="${y2}" stroke="${C.grid}"/>`;
  const put=(name,ja,h,title,desc,body)=>{out[`docs/figures/${name}${ja?".ja":""}.svg`]=`<svg xmlns="http://www.w3.org/2000/svg" width="960" height="${h}" viewBox="0 0 960 ${h}" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(desc)}</desc><rect width="960" height="${h}" rx="12" fill="#fff"/><g font-family="system-ui,-apple-system,BlinkMacSystemFont,'Hiragino Sans','Noto Sans CJK JP','Yu Gothic',sans-serif">${body.join("\n")}</g></svg>\n`};
  const us=x=>(x/1000).toFixed(3), pct=(x,y)=>100*(1-x/y);
  for(const ja of [false,true]){
    const L=(en,jp)=>ja?jp:en;
    const title=L("Real FFT in 2.07 µs","実数FFTを 2.07 µs で");
    let b=[text(30,47,title,36,750),text(30,78,L("2,048 real samples · float64 · Apple M4 Pro · 1 thread","2,048実数サンプル・倍精度・Apple M4 Pro・1スレッド"),19,500,C.muted),text(930,47,L("Research snapshot · 2026-11-28","研究スナップショット・2026-11-28"),15,500,C.muted,"end")];
    const rows=[[L("Earlier Newton-8","以前のNewton-8"),base,C.gray],["RealFFT 3.5",rf,C.gray],["Accelerate/vDSP",v,C.blue],[L("Rust · Newton-derived","Rust・Newton由来"),n,C.teal],[L("Rust · classical","Rust・通常FFT"),cl,C.teal]];
    const x0=270,w0=540,max=Math.ceil(Math.max(...rows.map(x=>x[1].median/1000)));
    for(let k=0;k<=max;k++){let x=x0+w0*k/max;b.push(line(x,110,x,344),text(x,365,String(k),16,400,C.muted,"middle"))}
    rows.forEach(([label,d,color],i)=>{let y=122+i*45,ms=d.median/1000;b.push(text(30,y+22,label,19,600),rect(x0,y,w0*ms/max,27,color),text(x0+w0*ms/max+10,y+21,us(d.median),19,700))});
    b.push(text(930,365,L("µs/transform","µs/変換"),16,450,C.muted,"end"),line(30,384,930,384));
    const metrics=[[(base.median/n.median).toFixed(2)+"×",L("speed vs previous Newton","以前のNewton比の速度")],[pct(n.median,v.median).toFixed(1)+"%",L("less time vs vDSP","vDSP比の時間短縮")],[`${wins(n,v)}/4`,L("process medians won","独立プロセス中央値で優位")]];
    metrics.forEach(([value,label],i)=>{let x=30+i*310;b.push(text(x,427,value,33,750,C.teal),text(x,454,label,17,550,C.muted))});
    b.push(text(30,492,L("Same read-only input and natural-order, caller-owned output; reused plans.","読み取り専用入力・自然順の呼び出し側出力を共通化。計画再利用時。"),17,500,C.muted),text(30,516,L("The factored Newton leaf is a known DIF FFT8, not a new asymptotic algorithm.","簡約したNewton葉は既知のDIF FFT8。新しい漸近アルゴリズムではない。"),17,500,C.muted));
    put("launch-fft",ja,540,title,L("Latest real forward FFT timings with identical caller buffers, including the matched optimized classical path.","共通入出力での最新実数順変換計時。最適化済み通常FFTも比較。"),b);
    const title2=L("Application results | measured, not projected","実用処理 | 実測結果");
    b=[text(30,43,title2,30,750),text(30,75,L("Apple M4 Pro · reused plans · 1 thread · smaller time is better","Apple M4 Pro・計画再利用・1スレッド・短いほど良い"),18,400,C.muted)];
    // Each panel uses its own reference and unit; never compare bar lengths across panels.
    const panels=[
      {title:L("Audio · 32 channels","音声・32チャンネル"),sub:L("Full 512-sample hop, sequential channels","512サンプルのホップ全体・ch逐次"),unit:"µs",div:1000,places:2,rows:[["vDSP",av,C.blue],[L("Rust classical","Rust通常"),ac,C.teal],[L("Newton-derived","Newton由来"),aud,C.teal]],note:L("Median / p99 both improve vs vDSP in this run.","この測定では中央値・p99ともvDSPより短い。")},
      {title:L("Images · tiled convolution","画像・タイル畳み込み"),sub:L("1,024² image, 63² kernel, 256² tiles, float32","1,024四方・63四方カーネル・256四方タイル・単精度"),unit:"ms",div:1e6,places:3,rows:[["vDSP",iv,C.blue],[L("Rust classical","Rust通常"),ic,C.teal],[L("Newton-derived","Newton由来"),img,C.orange],["RealFFT",ir,C.gray]],note:L("vDSP still leads; the optimized Rust path is close.","vDSPが最速。最適化Rustは近い水準。")},
      {title:L("Exact WHT · 512 × 256","厳密WHT・512 × 256"),sub:L("16 additional process pairs, modular transform","追加16プロセス対・有限体変換"),unit:"µs",div:1000,places:2,rows:[[L("Classical axes","通常の軸順"),wc,C.blue],[L("Contracted axes","経路相殺由来"),w,C.teal]],note:L(`${wins(w,wc)}/16 paired medians won; pooled p99 ties.`,`${wins(w,wc)}/16プロセス対で優位。全標本p99は同値。`)}
    ];
    let y=112;
    panels.forEach(p=>{
      b.push(text(30,y,p.title,22,750),text(930,y,p.unit,L(17,17),500,C.muted,"end"),text(30,y+25,p.sub,16,400,C.muted));
      const max=Math.max(...p.rows.map(x=>x[1].median)),bx=270,bw=510;
      p.rows.forEach(([label,d,color],i)=>{let yy=y+37+i*34;b.push(text(30,yy+19,label,18,550),rect(bx,yy,bw*d.median/max,22,color),text(930,yy+19,(d.median/p.div).toFixed(p.places),18,650,C.ink,"end"))});
      y+=37+p.rows.length*34;b.push(text(30,y+18,p.note,17,500,C.muted),line(30,y+35,930,y+35));y+=63;
    });
    b.push(text(30,y,L("Each panel has its own linear scale. FFTW/AVX2 native hardware retest is still pending.","各パネルは別の線形目盛。最新AVX2版のWindows実機再計測は未実施。"),17,450,C.muted));
    put("launch-apps",ja,y+24,title2,L("End-to-end audio and image results, and a separate repeated exact-WHT benchmark.","音声・画像全体と、追加反復の厳密WHT比較。"),b);
  }
  return out;
}
