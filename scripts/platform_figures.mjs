// Cross-platform summaries of archived metrics. No hardware execution.
export function buildPlatformFigures(macAudio, macWork, win, evidence) {
  const out={};
  const C={ink:"#172b41",muted:"#526477",grid:"#dce5ed",teal:"#087d79",blue:"#4777b9",orange:"#bb633d",gray:"#8e9eb0",pale:"#e1f3ef"};
  const esc=v=>String(v).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const t=(x,y,v,size=20,weight=400,fill=C.ink,anchor="start")=>`<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}" fill="${fill}" text-anchor="${anchor}">${esc(v)}</text>`;
  const rect=(x,y,w,h,fill,rx=4)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${rx}" fill="${fill}"/>`;
  const line=(x,y,x2,y2)=>`<line x1="${x}" y1="${y}" x2="${x2}" y2="${y2}" stroke="${C.grid}"/>`;
  const fmt=(v,d=3)=>v.toFixed(d);
  const one=(rows,p)=>{const m=rows.filter(p);if(m.length!==1)throw Error("Missing or duplicate chart data");return m[0]};
  const put=(name,ja,h,title,desc,b)=>{out[`docs/figures/platform-${name}${ja?".ja":""}.svg`]=`<svg xmlns="http://www.w3.org/2000/svg" width="960" height="${h}" viewBox="0 0 960 ${h}" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(desc)}</desc><rect width="960" height="${h}" rx="8" fill="#ffffff"/><g font-family="system-ui,-apple-system,BlinkMacSystemFont,'Hiragino Sans','Noto Sans CJK JP','Yu Gothic',sans-serif">${b.join("\n")}</g></svg>\n`;};
  const aud=(d,m)=>one(d.statistics,x=>x.n===2048&&x.bits===64&&x.channels===32&&x.method===m);
  const audSets=[["vdsp","radix2","newton8"].map(m=>aud(macAudio,m)),["fftw","radix2","newton8"].map(m=>aud(win.audio,m))];
  const hosts=["macOS · M4 Pro","Windows · Ryzen 7 5825U"];
  const audCoverage=[macAudio,win.audio].map(d=>({passed:d.qualified_configurations,checked:d.checked_configurations,blocks:d.statistics.reduce((s,x)=>s+x.blocks,0),missed:d.statistics.reduce((s,x)=>s+x.over_budget,0)}));
  const images=[{rows:macWork.images,methods:["spatial","vimage","vdsp2d"],labels:["C++ loop","vImage","vDSP FFT"]},{rows:win.images,methods:["spatial","filter2d","opencv_dft"],labels:["C++ loop","filter2D","OpenCV DFT"]}];
  const flagSets=[macWork.flags.groups,win.flags.groups],groups=["tiny","short_uniform","dense","eight_masks"],fm=["pairs","support","wht","path_cancellation"];
  const whtSets=[evidence.matched_finite_field_wht.cases,win.wht];
  for(const ja of [false,true]){
    const L=(en,jp)=>ja?jp:en;
    let title=L("Audio | same workload, different native backends","音声 | 同じ処理要件を2つの環境で比較");
    let b=[t(30,40,title,29,750),t(30,70,L("48 kHz · 2,048 points · 32 channels · float64 · 1 thread","48 kHz・2,048点・32チャンネル・倍精度・1スレッド"),18,400,C.muted),rect(30,89,15,15,C.teal),t(53,102,L("Fastest p50","最速のp50"),17,650),rect(200,89,15,15,C.blue),t(223,102,L("Other p50","その他のp50"),17,550),rect(380,89,15,15,C.gray),t(403,102,"p99",17,550),t(930,102,L("ms/block · lower is better","ms/ブロック・短いほど良い"),17,500,C.muted,"end")];
    const x0=235,w=595,step=.5,scale=Math.max(3.2,Math.ceil(Math.max(...audSets.flat().map(a=>a.p99_ns/1e6))*2)/2);
    for(let tick=0;tick<=scale;tick+=step){const x=x0+w*tick/scale;b.push(line(x,134,x,542),t(x,563,String(tick),16,400,C.muted,"middle"))}
    audSets.forEach((rows,p)=>{
      const top=140+p*211,labels=[p===0?"vDSP":"FFTW","Rust radix-2","Newton-8"],min=Math.min(...rows.map(a=>a.p50_ns));
      b.push(t(30,top,hosts[p],21,750));
      rows.forEach((a,i)=>{const y=top+14+i*53,m=a.p50_ns/1e6,q=a.p99_ns/1e6;b.push(t(30,y+27,labels[i],19,600),rect(x0,y,w*m/scale,18,a.p50_ns===min?C.teal:C.blue),rect(x0,y+22,w*q/scale,18,C.gray),t(x0+w*m/scale+8,y+15,fmt(m),17,650),t(x0+w*q/scale+8,y+37,fmt(q),17,500))});
    });
    const coverage=audCoverage.map(a=>`${a.passed}/${a.checked}`),miss=audCoverage.map(a=>`${a.missed}/${a.blocks.toLocaleString("en-US")}`);
    b.push(line(30,585,930,585),t(30,612,L(`Accuracy: ${coverage.join(" and ")} · deadline misses ${miss.join(" and ")}`,`精度合格 ${coverage.join("・")} ／ 処理期限超過 ${miss.join("・")}回`),18,600),t(30,639,L("In-memory, unpaced blocks. No device latency or maximum channel-capacity measurement.","待ち時間なしのメモリ上処理。実機遅延・最大チャンネル数は未計測。"),17,400,C.muted),t(30,662,L("CPU, OS, compiler and FFT library differ; not an isolated hardware comparison.","CPU・OS・コンパイラ・ライブラリが異なるため、CPU単体の性能比較ではない。"),17,400,C.muted));
    put("audio",ja,686,title,L("Median and p99 block times on a common linear scale, with the fastest median on each platform highlighted.","共通の線形目盛で中央値とp99を比較し、各環境の最速を強調。"),b);
    title=L("Images | original whole-image baseline","画像 | 初回の全画面方式比較");
    b=[t(30,40,title,29,750),t(30,70,L("1,024 × 1,024 · float32 · reused kernel · median ms/image","1,024 × 1,024・単精度・カーネル再利用・中央値 ms/枚"),18,400,C.muted),t(30,98,L("Green = lowest median within each platform and kernel","緑 = 各環境・各カーネル内の最小中央値"),17,500,C.muted)];
    for(const [col,k] of [[0,7],[1,63]]){
      const x=30+col*460,bx=x+138,bw=205,sets=images.map(set=>set.methods.map(m=>one(set.rows,q=>q.side===1024&&q.kernel===k&&q.method===m)));
      const unit=k===7?10:50,max=Math.ceil(Math.max(...sets.flat().map(q=>q.reuse_ns/1e6))/unit)*unit;
      b.push(t(x,136,`${k} × ${k}`,23,750),t(x+422,136,L(`0–${max} ms`,`0〜${max} ms`),17,500,C.muted,"end"));
      sets.forEach((rows,p)=>{const top=173+p*148,min=Math.min(...rows.map(q=>q.reuse_ns));b.push(t(x,top,hosts[p],18,700));rows.forEach((q,i)=>{const y=top+12+i*34,ms=q.reuse_ns/1e6;b.push(t(x,y+19,images[p].labels[i],17,500),rect(bx,y,bw*ms/max,23,q.reuse_ns===min?C.teal:C.gray),t(x+422,y+18,fmt(ms),17,650,q.reuse_ns===min?C.teal:C.ink,"end"))})});
      b.push(line(bx,445,bx+bw,445),t(bx,468,"0",15,400,C.muted,"middle"),t(bx+bw,468,String(max),15,400,C.muted,"middle"));
    }
    b.push(line(480,120,480,471),line(30,490,930,490),t(30,519,L("filter2D may use DFT internally. Windows includes Python dispatch; Mac is native C++.","filter2Dは内部でDFTを使う場合がある。WindowsはPython呼び出しを含み、MacはC++。"),17,500,C.muted),t(30,545,L("Different scales for 7² and 63². No Windows tiled Newton measurement.","7²と63²の目盛は異なる。WindowsのタイルNewtonは未計測。"),17,500,C.muted),t(30,571,L("Mac's later tiled-real study is a separate session, not matched to these timings.","Macの後続タイル実数FFT実験は別セッション。同一の計測として混ぜない。"),17,400,C.muted));
    put("image",ja,595,title,L("Three original whole-image methods per platform, at two filter widths.","初回の全画面方式を環境・カーネルごとに比較。"),b);
    title=L("Flags | same decision on both machines","フラグ集計 | 2つの環境で選択が一致");
    b=[t(30,40,title,29,750),t(30,70,L("Exact 256-bin XOR counts · fastest median per fixture (µs/call)","厳密なXOR差分256セル・各入力条件の最速中央値（µs/回）"),18,400,C.muted)];
    const desc=[["4 × 5",L("Tiny","極小")],["32 × 48",L("Short","小規模")],["1,024 × 768",L("Dense","密")],["1,024 × 768",L("8 masks each","各8マスク")]],names=[L("Direct pairs","総当たり"),L("Sparse counts","疎集計"),L("Classical WHT","通常WHT"),L("Path cancellation","経路相殺")],fx=226,cw=174;
    desc.forEach(([s,d],i)=>{const x=fx+i*cw+cw/2;b.push(t(x,108,s,18,700,C.ink,"middle"),t(x,130,d,17,400,C.muted,"middle"))});
    flagSets.forEach((rows,p)=>{const y=145+p*91;b.push(t(30,y+31,p===0?"macOS":"Windows",21,700),t(30,y+55,p===0?"M4 Pro":"Ryzen 7 5825U",16,450,C.muted));groups.forEach((g,i)=>{const vals=fm.map(m=>one(rows,q=>q.case.join("/")===["xor256",g,m].join("/")).median_ns/1000),min=Math.min(...vals),x=fx+i*cw;b.push(rect(x+4,y,cw-8,74,C.pale,6),t(x+cw/2,y+29,names[vals.indexOf(min)],17,650,C.teal,"middle"),t(x+cw/2,y+55,fmt(min),23,750,C.ink,"middle"))})});
    b.push(line(30,336,930,336),t(30,365,L("Small cohorts → direct · dense → WHT · few occupied masks → sparse counts","小規模 → 総当たり・密 → WHT・占有マスク少数 → 疎集計"),18,650),t(30,393,L("Measured fixtures only; crossover sizes are not known.","測定した入力条件のみ。順位が切り替わる正確な件数は未測定。"),17,400,C.muted));
    put("flags",ja,416,title,L("Best algorithm and median for four exact XOR workloads per platform.","両環境の4入力条件における最速方式と中央値。"),b);
    title=L("Exact WHT | cancellation remains slower","厳密WHT | 両環境で経路相殺は遅い");
    b=[t(30,40,title,29,750),t(30,70,L("512 rows × 256 points · 1 thread · median reuse time (µs/batch)","512行 × 256点・1スレッド・再利用時の中央値（µs/バッチ）"),18,400,C.muted),rect(30,88,15,15,C.teal),t(53,101,L("Classical","通常WHT"),18,600),rect(210,88,15,15,C.orange),t(233,101,L("Path cancellation","経路相殺"),18,600)];
    const wx=248,ww=545,wmax=Math.ceil(Math.max(...whtSets.flatMap(s=>Object.values(s).map(q=>q.transform.median_ns/1000)))/100)*100;
    for(let v=0;v<=wmax;v+=100){const x=wx+ww*v/wmax;b.push(line(x,120,x,427),t(x,447,String(v),15,400,C.muted,"middle"))}
    whtSets.forEach((set,p)=>{const y0=128+p*153;b.push(t(30,y0+15,hosts[p],20,750));["rust","cpp"].forEach((lang,i)=>{const y=y0+28+i*60,a=set[lang+"_classical"].transform.median_ns/1000,d=set[lang+"_contracted"].transform.median_ns/1000;b.push(t(30,y+25,lang==="rust"?"Rust":"C++20",20,600),rect(wx,y,ww*a/wmax,19,C.teal),rect(wx,y+23,ww*d/wmax,19,C.orange),t(wx+ww*a/wmax+7,y+16,fmt(a,1),17,600),t(wx+ww*d/wmax+7,y+39,fmt(d,1),17,600),t(930,y+25,fmt(d/a,2)+"×",21,750,C.orange,"end"))})});
    b.push(line(30,464,930,464),t(30,493,L("All 131,072 fixture outputs matched; ratios = cancellation / classical time.","固定131,072出力は厳密一致。倍率 = 経路相殺時間 ÷ 通常WHT時間。"),17,550,C.muted),t(30,518,L("Comparison within each language and machine; not a language or CPU ranking.","同じ言語・環境内での方式比較。言語やCPUの一般的な優劣ではない。"),17,400,C.muted));
    put("wht",ja,542,title,L("Classical and contracted WHT on both platforms, with same-language time ratios.","両環境の通常WHTと経路相殺の時間、および同じ言語内の時間比。"),b);
  }
  return out;
}
