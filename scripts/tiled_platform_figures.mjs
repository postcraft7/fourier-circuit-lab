// Cross-platform tiled image comparisons from archived measurements. No timing runs.
export function buildTiledPlatformFigures(mac,win) {
  const out={};
  const C={ink:"#172b41",muted:"#526477",grid:"#dce5ed",teal:"#087d79",blue:"#4777b9",orange:"#bb633d",gray:"#8e9eb0",pale:"#e1f3ef"};
  const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const t=(x,y,s,size=20,weight=400,fill=C.ink,anchor="start")=>`<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}" fill="${fill}" text-anchor="${anchor}">${esc(s)}</text>`;
  const rect=(x,y,w,h,fill,rx=4)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${rx}" fill="${fill}"/>`;
  const line=(x,y,x2,y2)=>`<line x1="${x}" y1="${y}" x2="${x2}" y2="${y2}" stroke="${C.grid}"/>`;
  const put=(name,ja,h,title,desc,body)=>{out[`docs/figures/${name}${ja?".ja":""}.svg`]=`<svg xmlns="http://www.w3.org/2000/svg" width="960" height="${h}" viewBox="0 0 960 ${h}" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(desc)}</desc><rect width="960" height="${h}" rx="8" fill="#ffffff"/><g font-family="system-ui,-apple-system,BlinkMacSystemFont,'Hiragino Sans','Noto Sans CJK JP','Yu Gothic',sans-serif">${body.join("\n")}</g></svg>\n`};
  const get=(d,side,k,fft,method)=>{const a=d.measurements.filter(q=>q.side===side&&q.kernel===k&&q.fft_side===fft&&q.method===method);if(a.length!==1)throw Error("Missing or duplicate image observation");return a[0]};
  const data=[mac,win],natives=["vdsp_real","fftw_real"],hosts=["macOS · M4 Pro","Windows · Ryzen 7 5825U"],nativeNames=["vDSP real","FFTW real"];
  const rows=data.map((d,i)=>[natives[i],"radix2","newton8"].map(m=>get(d,1024,63,256,m)));
  const pairStats=data.map(d=>{
    const hybrids=d.measurements.filter(q=>q.method==="newton8");
    let slower=0;
    for(const q of hybrids)if(q.reuse_ns>get(d,q.side,q.kernel,q.fft_side,"radix2").reuse_ns)slower++;
    return {total:hybrids.length,slower};
  });
  const choiceStats=data.map((d,i)=>{
    const ch=d.choices.filter(q=>q.side===1024).sort((a,b)=>a.kernel-b.kernel);
    const pos=ch.findIndex(q=>q.best_reuse.method===natives[i]);
    if(pos<=0)throw Error("No bracketed native FFT crossover");
    return {a:ch[pos-1].kernel,b:ch[pos].kernel,prior:ch[pos-1].best_reuse.method};
  });
  const padding=data.map((d,i)=>[2048,256].map(fft=>get(d,963,63,fft,natives[i])));
  for(const ja of [false,true]){
    const L=(en,jp)=>ja?jp:en;
    let title=L("Tiled 2D FFT | same layout, both platforms","タイル2D FFT | 同じ構成で両環境を比較");
    let b=[t(30,40,title,29,750),t(30,70,L("1,024² image · 63² kernel · 256² FFT tiles · float32 · 1 thread","1,024四方・63四方カーネル・256四方FFTタイル・単精度・1スレッド"),18,400,C.muted),
      t(930,100,L("Warm median (ms/image) · lower is better","再利用時の中央値 (ms/枚)・短いほど良い"),17,500,C.muted,"end")];
    const x0=250,w=560,max=Math.ceil(Math.max(...rows.flat().map(r=>r.reuse_ns/1e6))/10)*10;
    for(let tick=0;tick<=max;tick+=10){let x=x0+w*tick/max;b.push(line(x,123,x,371),t(x,393,String(tick),16,400,C.muted,"middle"))}
    rows.forEach((a,i)=>{let top=130+i*130;b.push(t(30,top,hosts[i],20,750));a.forEach((r,j)=>{let y=top+11+j*32,ms=r.reuse_ns/1e6;b.push(t(30,y+19,[nativeNames[i],"Rust radix-2","Newton-8"][j],19,600),rect(x0,y,w*ms/max,23,[C.teal,C.blue,C.orange][j]),t(x0+w*ms/max+8,y+18,ms.toFixed(2),18,650))})});
    b.push(line(30,413,930,413),t(30,441,L("What changes the choice?","方式選択の境界はどこか？"),21,750));
    choiceStats.forEach((s,i)=>{
      let x=30+i*463, label=i===0?"vImage → vDSP":"filter2D → FFTW";
      b.push(rect(x,456,437,82,C.pale,6),t(x+16,483,hosts[i],18,600),t(x+16,517,`${s.a}–${s.b} px`,27,750,C.teal),t(x+421,517,label,18,650,C.ink,"end"));
    });
    b.push(t(30,562,L("First observed switch using each method's best measured layout, not a continuous threshold.","方式ごとの最速構成で観測した最初の切替区間。連続的な閾値ではない。"),17,400,C.muted),
      t(30,592,L(`Newton-8 slower than matched radix-2: ${pairStats[0].slower}/${pairStats[0].total} Mac, ${pairStats[1].slower}/${pairStats[1].total} Windows.`,`Newton-8は同条件のradix-2より遅い：Mac ${pairStats[0].slower}/${pairStats[0].total}、Windows ${pairStats[1].slower}/${pairStats[1].total}条件。`),18,650,C.ink),
      t(30,619,L("Warm medians only; CPU, toolchain and native libraries differ between machines.","再利用時の中央値。CPU・ツールチェーン・ネイティブライブラリの差を含む。"),17,400,C.muted));
    put("platform-tiled-image",ja,644,title,L("Matched 256-square FFT tiles with all three backends, plus the first measured best-layout crossover on each platform.","同じ256四方タイルによる3方式の比較と、各環境の最初の最速方式切替区間。"),b);
    title=L("Padding | tiling cuts work and storage","パディング | タイル分割で時間とメモリを削減");
    b=[t(30,40,title,29,750),t(30,70,L("963² image · 63² kernel · float32 · same native real FFT on each machine","963四方・63四方カーネル・単精度・各環境で同じ実数FFTを使用"),18,400,C.muted),
      t(30,98,L("Whole-image padding: 2,048²  →  overlap-save tiles: 256²","全画面パディング2,048四方 → overlap-saveの256四方タイル"),19,650)];
    for(const [i,metric,label] of [[0,"reuse_ns",L("Warm time (ms/image)","再利用時間 (ms/枚)")],[1,"explicit_bytes",L("Known numerical data (MiB)","明示的な数値データ (MiB)")]]){
      let x=30+i*463,bx=x+122,bw=225,scale=Math.ceil(Math.max(...padding.flat().map(q=>q[metric]/(i===0?1e6:1048576)))/10)*10;
      b.push(t(x,141,label,20,750),t(x+420,165,`0–${scale}`,16,500,C.muted,"end"));
      padding.forEach((a,j)=>{
        let top=181+j*112;b.push(t(x,top,j===0?"Mac · vDSP":"Windows · FFTW",18,700));
        a.forEach((r,k)=>{let y=top+10+k*33,v=r[metric]/(i===0?1e6:1048576);b.push(t(x,y+18,k===0?"2,048²":"256²",18,600),rect(bx,y,bw*v/scale,22,k===0?C.gray:C.teal),t(x+420,y+18,v.toFixed(i===0?2:3),18,650,k===0?C.ink:C.teal,"end"))});
      });
      b.push(line(bx,380,bx+bw,380),t(bx,400,"0",16,400,C.muted,"middle"),t(bx+bw,400,String(scale),16,400,C.muted,"middle"));
    }
    b.push(line(480,121,480,405),line(30,420,930,420),t(30,451,L("Same engine, different tile size: isolates the layout benefit within each machine.","各環境で同じFFTエンジンを使用。タイル寸法の違いによる効果を比較。"),18,650),
      t(30,480,L("Known data includes caller I/O, but excludes library-private storage; not process RSS.","明示領域は呼び出し側の入出力を含むが、ライブラリ非公開領域は除く。RSSとは異なる。"),17,400,C.muted));
    put("platform-tiled-padding",ja,505,title,L("Native real FFT whole-image and tiled time and known memory, within each machine.","同じ実数FFTで全画面とタイルの再利用時間および明示領域を比較。"),b);
  }
  return out;
}
