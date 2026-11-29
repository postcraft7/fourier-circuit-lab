// Generate the PR #15 Mac and PR #16 Windows CPU comparison from raw samples.
export function buildGeneralFigures(macPower,macOther,winRaw,macCsv,winCsv,env){
  const assert=(v,m)=>{if(!v)throw Error(m)};
  const med=xs=>{assert(xs.length,"empty sample");const a=xs.slice().sort((a,b)=>a-b),k=a.length>>1;return a.length%2?a[k]:(a[k-1]+a[k])/2};
  const parse=inputs=>{
    const map=new Map(),sizes=new Set();
    for(const s of inputs){
      const [h,...rows]=s.trim().split(/\r?\n/).map(JSON.parse);
      assert(h.trials===4&&h.rounds===8,"unexpected trial protocol");
      h.sizes.forEach(n=>sizes.add(n));
      for(const x of rows){if(!x.batches_ns)continue;assert(x.batches_ns.length===8&&x.reps>0&&x.batches_ns.every(v=>Number.isFinite(v)&&v>0),"invalid timing");const k=[x.n,x.bits,x.direction,x.method,x.build].join("/");if(!map.has(k))map.set(k,[]);map.get(k).push({trial:x.trial,us:med(x.batches_ns)/x.reps/1000})}
    }
    const group=(n,b,d,m,build="candidate")=>{const a=map.get([n,b,d,m,build].join("/"));if(!a)return null;assert(a.length===4&&new Set(a.map(x=>x.trial)).size===4,"missing/duplicate process");return a.slice().sort((x,y)=>x.trial-y.trial).map(x=>x.us)};
    return {sizes:[...sizes].sort((a,b)=>a-b),group,get(...args){const a=group(...args);return a?med(a):null}};
  };
  const mac=parse([macPower,macOther]),win=parse([winRaw]);
  assert(mac.sizes.length===37&&mac.sizes.join()===win.sizes.join(),"size grids differ");
  const modes=[[32,"forward"],[32,"inverse"],[64,"forward"],[64,"inverse"]];
  const hosts=[{id:"mac",name:"Apple M4 Pro",rev:"4f24d9b",pr:15,data:mac,ext:["realfft","vdsp"],extNames:["RealFFT","vDSP"]},{id:"win",name:"AMD Ryzen 7 5825U",rev:"4a027c6",pr:16,data:win,ext:["realfft","fftw-measure"],extNames:["RealFFT","FFTW MEASURE"]}];
  const pow=n=>(n&(n-1))===0;
  const pows=mac.sizes.filter(pow),other=mac.sizes.filter(n=>!pow(n));
  assert(pows.length===18&&other.length===19,"unexpected length split");
  const extValues=(h,n,b,d)=>h.ext.map(k=>h.data.get(n,b,d,k)).filter(v=>v!==null);
  const value=(h,n,b,d)=>h.data.get(n,b,d,"newton8");
  const ratio=(h,n,b,d)=>Math.min(...extValues(h,n,b,d))/value(h,n,b,d);
  const stats=h=>{let prior=0,external=0,all=0,per=[0,0],fasterEach=[0,0];for(const n of h.data.sizes)for(const [b,d] of modes){
    const v=value(h,n,b,d),old=h.data.get(n,b,d,"newton8","baseline");assert(v!==null&&old!==null,"missing own sample");if(v<old)prior++;
    const ex=extValues(h,n,b,d);assert(ex.length>0,"no comparator");h.ext.forEach((m,i)=>{const z=h.data.get(n,b,d,m);if(z!==null&&v<z)fasterEach[i]++});
    if(v<Math.min(...ex)){external++;per[pow(n)?0:1]++}
    const vals=h.data.group(n,b,d,"newton8"),controls=h.ext.map(m=>h.data.group(n,b,d,m)).filter(Boolean);
    if(vals.every((z,i)=>controls.every(a=>z<a[i])))all++;
  }return{prior,external,all,per,fasterEach}};
  const summary=hosts.map(stats);
  // Verify all displayed medians against the archived CSV (rounded to 6 decimal places).
  for(const [i,csv] of [macCsv,winCsv].entries()){
    const h=hosts[i],lines=csv.trim().split(/\r?\n/),cols=lines.shift().split(",");
    assert(lines.length===148,"unexpected CSV length");
    const seen=new Set();for(const line of lines){const row=Object.fromEntries(line.split(",").map((v,j)=>[cols[j],v]));const n=+row.points,b=+row.bits,d=row.direction,k=[n,b,d].join("/");assert(!seen.has(k),"duplicate CSV row");seen.add(k);
      for(const [col,m,build] of [["baseline_newton8_us","newton8","baseline"],["newton8_us","newton8","candidate"],["classical_us","classical","candidate"],["realfft_us","realfft","candidate"],[i?"fftw_measure_us":"vdsp_us",h.ext[1],"candidate"]]){
        const v=h.data.get(n,b,d,m,build);assert(v===null?row[col]==="":Math.abs(v-Number(row[col]))<=0.00000051,"CSV mismatch "+k+" "+col);
      }
    }
  }
  const count=(h,ns,b,d)=>ns.filter(n=>ratio(h,n,b,d)>1).length;
  assert(summary[0].prior===125&&summary[0].external===93&&summary[1].prior===131&&summary[1].external===63&&summary[1].all===54&&summary[1].fasterEach.join()==="84,81","summary mismatch");
  const C={ink:"#142a3c",muted:"#526779",grid:"#dbe5eb",teal:"#087d79",pale:"#e1f3ef",orange:"#a84d24",warm:"#f8e7df",blue:"#456baf",gray:"#91a1b2",light:"#eff4f8"};
  const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const t=(x,y,s,sz=20,w=500,f=C.ink,a="start")=>`<text x="${x}" y="${y}" font-size="${sz}" font-weight="${w}" fill="${f}" text-anchor="${a}">${esc(s)}</text>`;
  const rect=(x,y,w,h,f,r=5)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${f}" rx="${r}"/>`;
  const line=(x,y,x2,y2)=>`<line x1="${x}" y1="${y}" x2="${x2}" y2="${y2}" stroke="${C.grid}"/>`;
  const fmt=(x,n=3)=>x.toFixed(n),num=n=>n.toLocaleString("en-US");
  const out={};const put=(name,ja,w,h,title,desc,b)=>{out[`docs/figures/general-${name}${ja?".ja":""}.svg`]=`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(desc)}</desc><rect width="${w}" height="${h}" rx="12" fill="#ffffff"/><g font-family="system-ui,-apple-system,BlinkMacSystemFont,'Hiragino Sans','Noto Sans CJK JP','Yu Gothic',sans-serif">${b.join("\n")}</g></svg>\n`};
  const calls=Object.values(env.baseline.symbols.find(s=>s.symbol.includes("short_real::f16")).callsites).reduce((a,b)=>a+b,0);
  const candidateCalls=Object.entries(env.candidate.symbols.find(s=>s.symbol.endsWith("folded_forward")).callsites).filter(([k])=>k.includes("core_arch::x86")).reduce((a,[k,v])=>a+v,0);
  assert(calls===86&&candidateCalls===0,"unexpected assembly count");
  for(const ja of [false,true]){
    const L=(en,jp)=>ja?jp:en;
    let title=L("Fast real FFTs on ARM and x86","ARMとx86、両実機で高速な実数FFT");
    let b=[t(28,45,title,32,750),t(28,76,L("37 lengths · f32 / f64 · forward / inverse · one thread per measurement","37サイズ・単精度／倍精度・順／逆変換・各計測1スレッド"),18,450,C.muted)];
    hosts.forEach((h,i)=>{
      let x=28+i*470,st=summary[i],prec=i?32:64,ns=count(h,pows,prec,"forward");
      b.push(rect(x,95,444,166,C.light,8),t(x+16,124,h.name,22,750),t(x+428,123,`#${h.pr} · ${h.rev}`,14,500,C.muted,"end"),
        t(x+16,180,`${ns}/18`,42,750,C.teal),t(x+164,156,L(`${prec===32?"float32":"float64"} forward · powers of two`,`${prec===32?"単精度":"倍精度"}順・2冪`),17,650),t(x+164,179,L("Faster than both controls","外部2方式より短い中央値"),16,450,C.muted),
        t(x+16,216,`${st.external}/148`,24,750),t(x+140,216,L("vs fastest measured external","外部最速との比較で優位"),17,500,C.muted),t(x+16,244,`${st.prior}/148`,23,750),t(x+140,244,L("vs own previous build","旧自作版より高速"),17,500,C.muted));
    });
    b.push(t(28,294,L("Representative real transforms (µs / transform)","代表的な実数変換（µs/変換）"),22,750));
    const cases=[[hosts[0],32768,64,"forward"],[hosts[1],1024,32,"inverse"]];
    cases.forEach(([h,n,bits,d],i)=>{
      const x=28+i*470,labels=["Rust Newton8",...h.extNames],vals=[value(h,n,bits,d),...extValues(h,n,bits,d)],max=Math.max(...vals);
      b.push(t(x,328,`${h.id==="mac"?"M4 Pro":"Ryzen"} · ${num(n)} · f${bits} ${L(d==="forward"?"FFT":"IFFT",d==="forward"?"順":"逆")}`,19,700));
      vals.forEach((v,j)=>{let y=345+j*34;b.push(t(x,y+18,labels[j],15,600),rect(x+147,y,222*v/max,22,j===0?C.teal:j===1?C.blue:C.gray,3),t(x+429,y+18,fmt(v),16,700,C.ink,"end"))});
    });
    b.push(line(28,462,932,462),t(28,488,L("Separate native studies: Mac #15 vs vDSP/RealFFT; Ryzen #16 vs FFTW MEASURE/RealFFT.","別々の実機計測：Mac #15はvDSP/RealFFT、Ryzen #16はFFTW MEASURE/RealFFT。"),16,550,C.muted),
      t(28,513,L("Warm plans, immutable input, caller-owned output; not a universal win or a new asymptotic FFT.","計画再利用・入力保存・呼び出し側出力。全条件の勝利や漸近計算量改善ではない。"),16,450,C.muted));
    put("overview",ja,960,535,title,L("Highlights from independent Mac and Windows studies and selected timings; each panel has its own scale.","MacとWindowsの独立した測定の代表値。棒の目盛はパネルごとに異なる。"),b);
    for(const [ns,name] of [[pows,"powers"],[other,"irregular"]]){
      title=name==="powers"?L("Power-of-two real FFTs · all measured cases","2冪の実数FFT：全測定条件"):L("Composite / prime lengths · all measured cases","非2冪の実数FFT：合成数・素数の全条件");
      b=[t(28,44,title,30,750),t(28,74,L("Speed ratio = fastest available external median / Rust Newton8 median","速度比＝計測した外部最速の中央値 ÷ 自作Newton8の中央値"),18,500,C.muted),rect(28,92,16,16,C.pale),t(51,105,L(">1: Rust faster","1超：自作が速い"),17,600,C.teal),rect(270,92,16,16,C.warm),t(293,105,L("<1: external faster","1未満：外部が速い"),17,600,C.orange)];
      const x0=116,cw=46,w=1080;
      ns.forEach((n,i)=>{let l=name==="powers"?(n<1024?String(n):n===1048576?"1M":`${n/1024}K`):String(n);b.push(t(x0+cw*i+cw/2,139,l,l.length>5?12:14,650,C.muted,"middle"))});
      b.push(t(1052,139,L("Wins","勝数"),16,700,C.muted,"end"));
      hosts.forEach((h,i)=>{const y0=158+i*198;const extLabel=h.id==="mac"?(name==="powers"?"RealFFT / vDSP":"RealFFT"):"RealFFT / FFTW MEASURE";
        b.push(t(28,y0+18,`${h.name} · #${h.pr} · ${extLabel}`,20,750));
        modes.forEach(([bits,d],j)=>{let y=y0+30+j*36;b.push(t(28,y+22,`f${bits} ${L(d==="forward"?"FWD":"INV",d==="forward"?"順":"逆")}`,16,650));
          ns.forEach((n,k)=>{const v=ratio(h,n,bits,d);b.push(rect(x0+cw*k+1,y,cw-2,31,v>1?C.pale:v<1?C.warm:C.light,3),t(x0+cw*k+cw/2,y+21,fmt(v,2),14,700,v>1?C.teal:v<1?C.orange:C.ink,"middle"))});
          b.push(t(1052,y+22,`${count(h,ns,bits,d)}/${ns.length}`,17,750,C.ink,"end"));
        });
      });
      b.push(line(28,541,1052,541),t(28,567,L("Each cell: median of four process medians, eight batches per process. K = 1,024; M = 1,048,576.","各セル：4プロセス中央値の中央値、各8バッチ。K＝1,024、M＝1,048,576。"),16,450,C.muted),t(28,591,L("Color and wins use unrounded values. A rounded 1.00 may still be a narrow win/loss.","色と勝数は丸め前の値で判定。1.00でも僅差の勝敗があり得る。"),16,450,C.muted));
      put(name,ja,w,613,title,L("All measured real FFT performance ratios on both CPUs, including slower cases.","両CPUの実数FFT全速度比。負けた条件も含む。"),b);
    }
    title=L("Ryzen AVX2: what changed, what remains","Ryzen AVX2：改善した点と残る課題");
    b=[t(28,44,title,30,750),t(28,75,L("Native Windows #16 · same buffers, one thread, warm plans","Windows実機 #16・同じ入出力・1スレッド・計画再利用"),18,500,C.muted),
      rect(28,95,904,75,C.pale,8),t(43,140,`${calls} → ${candidateCalls}`,34,750,C.teal),t(229,123,L("Static SIMD-helper call sites: old inner f16 vs new folded entry","SIMD補助関数の静的呼出箇所：旧f16内部 → 新folded入口"),17,650),t(229,148,L("Direct inlining within the AVX2/FMA-enabled region; not a dynamic instruction count.","AVX2/FMA有効区間に直接展開。動的な命令実行回数ではない。"),15,450,C.muted)];
    const rows=[[64,64,"forward"],[1024,32,"inverse"],[1048576,64,"inverse"],[960,64,"inverse"]];
    rows.forEach(([n,bits,d],i)=>{
      const h=hosts[1],x=28+(i%2)*470,y=199+Math.floor(i/2)*182;
      const labs=["PR #15","Rust Newton8","RealFFT","FFTW MEASURE"],vs=[h.data.get(n,bits,d,"newton8","baseline"),value(h,n,bits,d),...extValues(h,n,bits,d)],max=Math.max(...vs);
      b.push(t(x,y,`${num(n)} · f${bits} ${L(d==="forward"?"FFT":"IFFT",d==="forward"?"順":"逆")}`,20,750),t(x+427,y,`${fmt(vs[0]/vs[1],2)}× ${L("vs old","旧版比")}`,18,750,C.teal,"end"));
      vs.forEach((v,j)=>{let yy=y+14+j*32;let c=j===0?C.gray:j===1?(v<Math.min(vs[2],vs[3])?C.teal:C.orange):C.blue;b.push(t(x,yy+17,labs[j],15,600),rect(x+144,yy,210*v/max,20,c,3),t(x+428,yy+17,fmt(v,3),16,700,C.ink,"end"))});
    });
    b.push(line(28,554,932,554),t(28,581,L("µs/transform; independent scales. 960-point inverse is still much slower than both controls.","µs/変換。各パネルは独立目盛。960点逆はなお外部2方式より大幅に遅い。"),17,500,C.muted),t(28,607,L("Read-only input, caller-owned output, inverse normalization included; FFTW planning excluded.","入力保存・呼び出し側出力・逆の正規化込み。FFTWの計画時間は計時外。"),16,450,C.muted));
    put("avx2",ja,960,629,title,L("Selected wins and a remaining loss, with static instruction-site evidence.","代表的な改善と残る負け、静的命令箇所の証拠。"),b);
  }
  return out;
}
