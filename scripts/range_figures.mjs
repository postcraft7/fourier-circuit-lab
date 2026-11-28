// PR #14 CPU range and Metal benchmark figures from archived observations.
export function buildRangeFigures(macRaw,winRaw,macOtherRaw,winOtherRaw,metal) {
  const C={ink:"#172b41",muted:"#526477",grid:"#dce5ed",teal:"#087d79",blue:"#4777b9",orange:"#bb633d",gray:"#8e9eb0",pale:"#e1f3ef",warm:"#f8e7df",light:"#edf3f8"};
  const check=(v,m)=>{if(!v)throw Error(m)};
  const med=xs=>{check(xs.length>0,"empty group");const a=xs.slice().sort((a,b)=>a-b),k=a.length>>1;return a.length%2?a[k]:(a[k-1]+a[k])/2};
  const parse=s=>{const [h,...d]=s.trim().split(/\r?\n/).map(JSON.parse),map=new Map();check(h.trials===4&&h.rounds===8,"unexpected range protocol");
    for(const x of d){if(!x.batches_ns)continue;check(x.batches_ns.length===8&&x.reps>0&&x.batches_ns.every(v=>Number.isFinite(v)&&v>0),"bad batch");const k=[x.build,x.n,x.bits,x.direction,x.method].join("/");if(!map.has(k))map.set(k,[]);map.get(k).push({trial:x.trial,ns:med(x.batches_ns)/x.reps})}
    const group=(n,bits,dir,method,build="candidate")=>{const g=map.get([build,n,bits,dir,method].join("/"))??[];check(g.length===4&&new Set(g.map(x=>x.trial)).size===4,"missing trial");return g.slice().sort((a,b)=>a.trial-b.trial).map(x=>x.ns)};
    return {sizes:h.sizes,get:(...args)=>med(group(...args))/1000,group};
  };
  const mac=parse(macRaw),win=parse(winRaw),mo=parse(macOtherRaw),wo=parse(winOtherRaw);
  check(mac.sizes.length===15&&win.sizes.join()===mac.sizes.join()&&mo.sizes.length===17&&wo.sizes.join()===mo.sizes.join(),"unexpected size grid");
  const modes=[[64,"forward"],[64,"inverse"],[32,"forward"],[32,"inverse"]];
  const ratio=(d,ext,n,bits,dir)=>Math.min(...ext.map(k=>d.get(n,bits,dir,k)))/d.get(n,bits,dir,"newton8");
  const count=(d,ext,bits,dir)=>d.sizes.filter(n=>ratio(d,ext,n,bits,dir)>1).length;
  const me=["realfft","vdsp"],we=["realfft"];
  const wins=count(mac,me,64,"forward"),winWins=modes.reduce((a,[b,d])=>a+count(win,we,b,d),0);
  const shared=mo.sizes.filter(n=>modes.every(([b,d])=>mo.group(n,b,d,"newton8").every((v,i)=>v<mo.group(n,b,d,"realfft")[i])));
  const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const t=(x,y,s,size=20,weight=400,fill=C.ink,anchor="start")=>`<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}" fill="${fill}" text-anchor="${anchor}">${esc(s)}</text>`;
  const rect=(x,y,w,h,fill,rx=4)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${rx}" fill="${fill}"/>`;
  const line=(x,y,x2,y2)=>`<line x1="${x}" y1="${y}" x2="${x2}" y2="${y2}" stroke="${C.grid}"/>`;
  const out={};
  const put=(name,ja,h,title,desc,b)=>{out[`docs/figures/range-${name}${ja?".ja":""}.svg`]=`<svg xmlns="http://www.w3.org/2000/svg" width="960" height="${h}" viewBox="0 0 960 ${h}" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(desc)}</desc><rect width="960" height="${h}" rx="10" fill="#fff"/><g font-family="system-ui,-apple-system,BlinkMacSystemFont,'Hiragino Sans','Noto Sans CJK JP','Yu Gothic',sans-serif">${b.join("\n")}</g></svg>\n`};
  const fmt=(v,d=3)=>v.toFixed(d);
  for(const ja of [false,true]){
    const L=(en,jp)=>ja?jp:en;
    let title=L("Real FFT: 32 measured lengths, two CPUs","実数FFT：32サイズ・2種類のCPUで検証");
    let b=[t(28,44,title,30,750),t(28,75,L("Native CPU results · float64 forward · 1 thread · warm plans","実機結果・倍精度順変換・1スレッド・計画再利用"),18,500,C.muted)];
    const tiles=[[`${wins}/15`,L("Mac: beats both external medians","Mac：外部2方式の中央値に勝利")],[`${fmt(mac.get(2048,64,"forward","newton8"))} µs`,L("Mac: 2,048-point FFT","Mac：2,048点FFT")],[`${fmt(win.get(2048,64,"forward","newton8","baseline")/win.get(2048,64,"forward","newton8"),2)}×`,L("Ryzen: vs prior Rust at 2,048","Ryzen：2,048点の旧自作版比")]];
    tiles.forEach(([v,l],i)=>{const x=28+i*310;b.push(rect(x,91,292,84,i===0?C.pale:C.light,6),t(x+14,132,v,30,750,i===0?C.teal:C.ink),t(x+14,157,l,16,550,C.muted))});
    b.push(t(28,207,L("65,536-point real forward FFT (µs/transform)","65,536点の実数順FFT（µs/変換）"),21,750));
    const sets=[[mac,"M4 Pro",["PR #11","Rust Newton8","Rust classical","RealFFT","vDSP"]],[win,"Ryzen 7 5825U",["PR #11","Rust Newton8","Rust classical","RealFFT"]]];
    const methods=[["newton8","baseline"],["newton8","candidate"],["classical","candidate"],["realfft","candidate"],["vdsp","candidate"]];
    const bx=245,bw=555,scale=500;for(let v=0;v<=scale;v+=100){let x=bx+bw*v/scale;b.push(line(x,222,x,578),t(x,599,v,15,400,C.muted,"middle"))}
    let top=236;
    for(const [d,host,labels] of sets){b.push(t(28,top,host,20,750));const vals=labels.map((_,i)=>d.get(65536,64,"forward",...methods[i])),best=Math.min(...vals);vals.forEach((v,i)=>{check(v<=scale,"increase chart scale");let y=top+11+i*30;b.push(t(28,y+18,labels[i],17,500),rect(bx,y,bw*v/scale,21,v===best?C.teal:i===1?C.orange:i===2?C.blue:C.gray),t(bx+bw*v/scale+8,y+17,fmt(v,2),17,650))});top+=11+labels.length*30+22}
    b.push(line(28,620,932,620),t(28,646,L(`Ryzen: Newton8 leads RealFFT in ${winWins}/60 power-of-two cases.`,`Ryzen：2冪の全60条件中、Newton8がRealFFTより速いのは${winWins}条件。`),18,650),t(28,673,L("Same I/O contract; not an isolated CPU comparison.","同じ入出力契約。CPU単体の比較ではない。"),17,400,C.muted),t(28,699,L("Known DIF FFT8 leaf; not a new asymptotic algorithm.","既知のDIF FFT8葉。新しい漸近アルゴリズムではない。"),17,400,C.muted));
    put("overview",ja,723,title,L("Native CPU results at representative lengths, including conventional optimized Rust and external controls.","両CPUの代表値。最適化通常Rustと外部方式も比較。"),b);
    title=L("Where the real FFT wins — and loses","実数FFTの勝てる条件・負ける条件");
    b=[t(28,43,title,30,750),t(28,73,L("Ratio = fastest external median / Newton8 median","時間比＝外部最速の中央値 ÷ Newton8中央値"),18,500,C.muted),rect(28,90,15,15,C.pale),t(50,103,L(">1: shorter time","1超：自作が速い"),16,600,C.teal),rect(250,90,15,15,C.warm),t(272,103,L("<1: longer time","1未満：自作が遅い"),16,600,C.orange)];
    const labels=mac.sizes.map(n=>n<1024?String(n):n===1048576?"1M":`${n/1024}K`),x0=128,cw=48;
    labels.forEach((s,i)=>b.push(t(x0+cw*i+cw/2,136,s,14,650,C.muted,"middle")));
    b.push(t(930,136,L("wins","勝数"),16,700,C.muted,"end"));
    [[mac,me,"M4 Pro · RealFFT / vDSP"],[win,we,"Ryzen · RealFFT"]].forEach(([d,ext,label],p)=>{
      const y0=154+p*209;b.push(t(28,y0+17,label,20,750));
      modes.forEach(([bits,dir],j)=>{const yy=y0+29+j*36;b.push(t(28,yy+23,`f${bits} ${L(dir==="forward"?"FWD":"INV",dir==="forward"?"順":"逆")}`,17,650));d.sizes.forEach((n,i)=>{let v=ratio(d,ext,n,bits,dir);b.push(rect(x0+cw*i+1,yy,cw-2,31,v>1?C.pale:v<1?C.warm:C.light,3),t(x0+cw*i+cw/2,yy+21,fmt(v,2),14,650,v>1?C.teal:v<1?C.orange:C.ink,"middle"))});b.push(t(930,yy+22,`${count(d,ext,bits,dir)}/15`,17,750,C.ink,"end"))});
    });
    b.push(line(28,565,932,565),t(28,594,L("Non-powers: Mac wins vs RealFFT in all four modes at these lengths","非2冪：Macで2精度・順逆すべてRealFFTより速い長さ"),18,650),t(28,623,shared.map(n=>n.toLocaleString("en-US")).join("  ·  "),22,750,C.teal),t(28,650,L("Each of four process medians wins at those lengths. Counts above use the median of four.","上記は4プロセス全てで優位。表の勝数は4プロセス中央値の中央値で判定。"),17,400,C.muted),t(28,677,L("Colors use unrounded ratios; 1.00 may be a narrow win/loss. K = 1,024.","色は丸め前の比で判定。1.00にも僅差の勝敗あり。K＝1,024。"),16,400,C.muted));
    put("matrix",ja,699,title,L("All 15 power-of-two lengths, both precisions and directions, on each CPU.","両CPU・15サイズ・2精度・順逆全条件。"),b);
    title=L("Metal: batching changes the winner","Metal：一括処理でCPUとGPUの順位が逆転");
    const get=(work,rows)=>{const xs=metal.groups.filter(x=>x.work===work&&x.rows===rows);check(xs.length===1,"missing GPU group");return xs[0]};
    const batch=[1,8,32,128,512,2048],gs=batch.map(n=>get("rfft2048f32",n)),fusion=get("rfft2048f32-fusion",512),series=[["Rust CPU","pr14_cpu_us",C.blue],["vDSP","vdsp_cpu_us",C.gray],[L("Metal wall","Metal 完了待ち込み"),"metal_wall_us",C.teal]];
    b=[t(28,43,title,29,750),t(28,74,L("M4 Pro · 2,048-point float32 real forward FFT · repeat session","M4 Pro・2,048点単精度実数順FFT・再測定"),18,500,C.muted)];
    series.forEach(([label,key,color],i)=>{let x=28+i*285;b.push(rect(x,91,18,12,color,2),t(x+25,103,label,17,650))});
    const px=i=>118+i*151,py=v=>369-Math.log10(v)/Math.log10(4000)*232;
    [1,10,100,1000].forEach(v=>b.push(line(90,py(v),900,py(v)),t(82,py(v)+5,`${v}`,16,400,C.muted,"end")));
    batch.forEach((v,i)=>b.push(t(px(i),396,String(v),16,600,C.muted,"middle")));
    for(const [label,key,color] of series){const pts=gs.map((g,i)=>[px(i),py(g[key].median)]);b.push(`<polyline fill="none" stroke="${color}" stroke-width="3" points="${pts.map(p=>p.map(v=>fmt(v,2)).join(",")).join(" ")}"/>`);pts.forEach(([x,y])=>b.push(`<circle cx="${x}" cy="${y}" r="4.5" fill="${color}"/>`))}
    b.push(t(28,125,L("µs/batch (log)","µs/バッチ（対数）"),16,500,C.muted),t(490,424,L("Number of independent FFTs (measured categories)","独立FFTの本数（実測条件）"),17,600,C.muted,"middle"));
    const gpuTiles=[[`${fmt(gs[0].pr14_cpu_us.median,2)} / ${fmt(gs[0].metal_wall_us.median,1)} µs`,L("1 FFT: CPU / Metal","1本：CPU / Metal")],[`${fmt(gs[4].pr14_cpu_us.median/gs[4].metal_wall_us.median,2)}×`,L("512 FFTs: Metal vs Rust CPU","512本：Metal対Rust CPU")],[`${fmt(gs[5].pr14_cpu_us.median/gs[5].metal_wall_us.median,2)}×`,L("2,048 FFTs: Metal vs Rust CPU","2,048本：Metal対Rust CPU")]];
    gpuTiles.forEach(([v,l],i)=>{let x=28+i*310;b.push(rect(x,444,292,75,i?C.pale:C.light,5),t(x+12,475,v,24,750,i?C.teal:C.ink),t(x+12,502,l,16,550,C.muted))});
    b.push(line(28,537,932,537),t(28,565,L("Separate GPU-only control: 12 dispatches → 1 (512 FFTs)","別のGPU対照実験：12ディスパッチ → 1（512本）"),20,750),t(28,596,L(`GPU execution: ${fmt(fusion.split_gpu_us.median,2)} → ${fmt(fusion.fused_gpu_us.median,2)} µs (${fmt(fusion.split_gpu_us.median/fusion.fused_gpu_us.median,2)}×)`,`GPU実行：${fmt(fusion.split_gpu_us.median,2)} → ${fmt(fusion.fused_gpu_us.median,2)} µs（${fmt(fusion.split_gpu_us.median/fusion.fused_gpu_us.median,2)}倍）`),18,650),t(28,622,L(`Completion included: ${fmt(fusion.split_wall_us.median,2)} → ${fmt(fusion.fused_wall_us.median,2)} µs (${fmt(fusion.split_wall_us.median/fusion.fused_wall_us.median,2)}×)`,`完了待ち込み：${fmt(fusion.split_wall_us.median,2)} → ${fmt(fusion.fused_wall_us.median,2)} µs（${fmt(fusion.split_wall_us.median/fusion.fused_wall_us.median,2)}倍）`),18,650),t(28,651,L("Separate experiment: identical outputs bit-for-bit; not a CPU/GPU speed ratio.","別実験：全出力はビット一致。CPU対GPUの速度比ではない。"),17,400,C.muted),t(28,677,L("Main plot includes command submission + synchronous completion; plans and buffers reused.","主図は投入・同期完了込み。計画と領域は再利用。"),17,400,C.muted));
    put("metal",ja,699,title,L("CPU and synchronous Metal batch times, plus a separate GPU fusion comparison.","CPUと同期完了込みMetalのバッチ時間、別実験のGPU段融合比較。"),b);
  }
  return out;
}
