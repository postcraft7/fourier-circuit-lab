// Rebuild the visual application reports from checked-in results (Node.js, no npm dependencies).
// This does not run performance benchmarks or invoke Accelerate.
import { readFileSync, writeFileSync, mkdirSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { buildPlatformFigures } from "./platform_figures.mjs";
import { buildTiledPlatformFigures } from "./tiled_platform_figures.mjs";
import { buildLaunchFigures } from "./launch_figures.mjs";
import { buildRangeFigures } from "./range_figures.mjs";
import { buildGeneralFigures } from "./general_figures.mjs";

function buildFigures(audio, work, limits, raw, imageStudy, imageRaw, windowsImageStudy) {
  const out={};
  const C={ink:"#172b41",muted:"#526477",grid:"#dce5ed",blue:"#4777b9",teal:"#087d79",orange:"#bb633d",light:"#edf3f8",pale:"#e1f3ef",warn:"#f8e7df",gray:"#8e9eb0"};
  const check=(condition,msg)=>{if(!condition)throw Error(msg)};
  const esc=x=>String(x).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const t=(x,y,s,size=20,weight=400,fill=C.ink,anchor="start")=>`<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}" fill="${fill}" text-anchor="${anchor}">${esc(s)}</text>`;
  const rect=(x,y,w,h,fill,rx=4)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${rx}" fill="${fill}"/>`;
  const line=(x,y,x2,y2,stroke=C.grid)=>`<line x1="${x}" y1="${y}" x2="${x2}" y2="${y2}" stroke="${stroke}" stroke-width="1"/>`;
  const fmt=(n,d=3)=>Number(n).toFixed(d);
  const comma=n=>String(n).replace(/\B(?=(\d{3})+(?!\d))/g,",");
  const exp=n=>Number(n).toExponential(2);
  const svg=(height,title,desc,body)=>`<svg xmlns="http://www.w3.org/2000/svg" width="960" height="${height}" viewBox="0 0 960 ${height}" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(desc)}</desc><rect width="960" height="${height}" rx="8" fill="#ffffff"/><g font-family="system-ui,-apple-system,BlinkMacSystemFont,'Hiragino Sans','Noto Sans CJK JP',sans-serif">${body.join("\n")}</g></svg>\n`;
  const put=(name,ja,svgText)=>{out[`docs/figures/${name}${ja?".ja":""}.svg`]=svgText};
  const one=(a,p)=>{const r=a.filter(p);check(r.length===1,"missing or duplicate chart data");return r[0]};
  const aud=["vdsp","radix2","newton8"].map(method=>one(audio.statistics,x=>x.n===2048&&x.bits===64&&x.channels===32&&x.method===method));
  const nblocks=audio.statistics.reduce((a,x)=>a+x.blocks,0);
  const overruns=audio.statistics.reduce((a,x)=>a+x.over_budget,0);
  const ims=(k,method)=>one(work.images,x=>x.side===1024&&x.kernel===k&&x.method===method);
  const methods=["spatial","vimage","vdsp2d"];
  const xs=["tiny","short_uniform","dense","eight_masks"];
  const flags=["pairs","support","wht","path_cancellation"];
  const flag=(group,method)=>one(work.flags.groups,x=>x.case.join("/")===["xor256",group,method].join("/")).median_ns/1000;
  const classical=one(work.recursion,x=>x.path==="classical");
  const single=work.recursion.filter(x=>x.path.startsWith("outer-")&&!x.path.includes("-inner-")).sort((a,b)=>a.gates-b.gates)[0];
  const double=work.recursion.filter(x=>x.path.includes("-inner-")).sort((a,b)=>a.gates-b.gates)[0];
  check(single&&double&&work.recursion.length===9,"unexpected recursion screen");
  for(const ja of [false,true]){
    const L=(en,jp)=>ja?jp:en;
    // Audio: common zero-based axis, p50 and p99 per method.
    let b=[],title=L("Audio: production FFT wins","音声処理：製品向け実数FFTが最速");
    b.push(t(30,40,title,30,750),t(30,70,L("48 kHz · 2,048 points · 32 channels · float64 · one thread","48 kHz・2,048点・32チャンネル・倍精度・1スレッド"),19,400,C.muted));
    b.push(rect(30,90,15,15,C.blue,2),t(54,104,"p50",19,600),rect(125,90,15,15,C.gray,2),t(149,104,"p99",19,600),t(920,104,L("Block time (ms) · lower is better","1ブロックの処理時間 (ms)・短いほど良い"),17,500,C.muted,"end"));
    const start=250,w=570,max=1.8;
    for(const tick of [0,.3,.6,.9,1.2,1.5,1.8]){let x=start+w*tick/max;b.push(line(x,129,x,310),t(x,330,tick.toFixed(1),16,400,C.muted,"middle"))}
    const labels=["Accelerate/vDSP","radix-2","Newton-8"];
    aud.forEach((r,i)=>{let y=138+i*60;let p50=r.p50_ns/1e6,p99=r.p99_ns/1e6;b.push(t(30,y+25,labels[i],21,i===0?700:500),rect(start,y,w*p50/max,18,i===0?C.teal:C.blue),rect(start,y+23,w*p99/max,18,C.gray),t(start+w*p50/max+8,y+15,fmt(p50),17,650),t(start+w*p99/max+8,y+38,fmt(p99),17,600))});
    b.push(line(30,347,930,347),t(30,379,`${fmt(aud[2].p50_ns/aud[0].p50_ns,2)}×`,30,750,C.orange),t(140,377,L("Newton-8 median / vDSP median","Newton-8の中央値 ÷ vDSPの中央値"),19,600),t(30,410,L(`Deadline ${fmt(aud[0].budget_ns/1e6)} ms · ${overruns}/${comma(nblocks)} overruns across all 30 groups`,`処理期限 ${fmt(aud[0].budget_ns/1e6)} ms（この条件）・全30群 ${comma(nblocks)}ブロックの超過 ${overruns}回`),17,500,C.muted),t(30,435,L("Unpaced blocks; no audio-device I/O or maximum channel-capacity test.","待ち時間なしの連続処理。実機I/O・最大チャンネル数は未測定。"),17,400,C.muted));
    put("adoption-audio",ja,svg(455,title,L("Median and p99 of the three backends. vDSP has the lowest median. Deadline counts are from all measured groups.","3方式の中央値とp99。vDSPの中央値が最小。期限超過数は全条件の集計。"),b));
    // Image: independent linear panels with explicit units and memory tradeoff.
    b=[];title=L("Images: kernel size changes the winner","画像処理：カーネルの大きさで最適方式が変わる");
    b.push(t(30,40,title,30,750),t(30,70,L("1,024 × 1,024 · float32 · reused kernel · ms/image, lower is better","1,024 × 1,024・単精度・カーネル再利用・ms/枚（短いほど良い）"),19,400,C.muted));
    const imNames=[L("Spatial loop","空間ループ"),"vImage","vDSP 2D FFT"];
    for(const [panel,k,limit] of [[0,7,30],[1,63,250]]){
      let x=30+panel*463, bx=x+145,bw=231;
      b.push(t(x,112,`${k} × ${k}`,25,700),t(x+410,112,L(`Scale 0–${limit} ms`,`目盛 0〜${limit} ms`),16,500,C.muted,"end"));
      const data=methods.map(m=>ims(k,m));const best=Math.min(...data.map(r=>r.reuse_ns));
      data.forEach((r,i)=>{let y=139+i*54;b.push(t(x,y+19,imNames[i],18,r.reuse_ns===best?750:500),rect(bx,y,bw*r.reuse_ns/1e6/limit,25,r.reuse_ns===best?C.teal:C.gray),t(x+410,y+19,fmt(r.reuse_ns/1e6),18,650,C.ink,"end"))});
      b.push(line(bx,298,bx+bw,298),t(bx,320,"0",16,400,C.muted,"middle"),t(bx+bw,320,String(limit),16,400,C.muted,"middle"));
    }
    b.push(line(480,92,480,324),line(30,340,930,340));
    const p=ims(63,"vdsp2d"),q=ims(63,"spatial"),v=ims(63,"vimage");
    b.push(t(30,371,L("63 × 63: speed vs. memory","63 × 63：速度とメモリの交換条件"),21,700));
    b.push(t(30,410,`${fmt(q.reuse_ns/p.reuse_ns,2)}×`,30,750,C.teal),t(30,437,L("faster vs. spatial loop","空間ループ比の速度倍率"),17,500,C.muted),
      t(340,410,`${fmt(p.explicit_bytes/1048576,1)} MiB`,30,750),t(340,437,L("FFT explicit buffers","FFTの明示領域"),17,500,C.muted),
      t(665,410,`${fmt(q.explicit_bytes/1048576,1)} / ${fmt(v.explicit_bytes/1048576,1)} MiB`,26,750),t(665,437,L("Spatial / vImage buffers","空間ループ / vImage"),17,500,C.muted));
    b.push(t(30,471,L("Only conventional engines measured. Panels have different scales; no Newton 2D timing.","従来方式同士の比較。左右の目盛は異なる。Newtonの2D計測なし。"),17,500,C.muted),t(30,496,L("Explicit buffers exclude hidden library allocations; not process RSS.","明示領域はライブラリ非公開分を除く。プロセスRSSとは異なる。"),17,400,C.muted));
    put("adoption-image",ja,svg(518,title,L("Two different linear scales for small and large kernels. vImage wins at 7, vDSP FFT at 63; FFT uses more memory.","異なる目盛で7と63のカーネルを比較。7はvImage、63はvDSP FFTが最速で、FFTの明示領域は多い。"),b));
    // Flags: an honest comparison matrix; each column is one input contract.
    b=[];title=L("Flag counts: choose by input distribution","フラグ集計：件数と分布で方式を選ぶ");
    b.push(t(30,40,title,30,750),t(30,70,L("Exact 256-bin XOR histogram · median µs/call · lower is better","厳密なXOR差分256セル・中央値 µs/回（短いほど良い）"),19,400,C.muted));
    const left=242,cw=171, colLabels=[["4 × 5",L("tiny","極小")],["32 × 48",L("short","小規模")],["1,024 × 768",L("dense","密な分布")],["1,024 × 768",L("8 masks each","各8マスク")]];
    colLabels.forEach(([a,d],i)=>{let x=left+cw*i+cw/2;b.push(t(x,111,a,19,700,C.ink,"middle"),t(x,134,d,17,400,C.muted,"middle"))});
    const flabel=[L("Direct pairs","総当たり"),L("Sparse counts","疎ヒストグラム"),L("Classical WHT","通常WHT"),L("Path cancellation","経路相殺")];
    for(let i=0;i<flags.length;i++){
      let y=151+53*i;b.push(t(30,y+30,flabel[i],20,600));
      xs.forEach((group,j)=>{let val=flag(group,flags[i]);let best=Math.min(...flags.map(m=>flag(group,m)));let x=left+cw*j;let win=val===best;b.push(rect(x+5,y,cw-10,43,win?C.pale:C.light,5),t(x+cw/2,y+29,fmt(val),21,win?750:500,win?C.teal:C.ink,"middle"))});
    }
    b.push(rect(30,380,17,17,C.pale),t(56,395,L("Lowest measured median in each column","各列の最小中央値"),17,550,C.muted),t(30,425,L("Same output; input-dependent winners. Not a speedup from the new Fourier theory.","同一出力でも最速方式は入力依存。新フーリエ理論の速度優位ではない。"),18,500,C.muted));
    put("adoption-flags",ja,svg(447,title,L("Direct pairs win on tiny and short inputs, conventional WHT on dense inputs, sparse counting on eight occupied masks.","極小・小規模では総当たり、密な入力では通常WHT、8マスクでは疎集計が最速。"),b));
    // Precision: pass counts and worst relative error, not just finite outputs.
    b=[];title=L("Newton leaf: precision sets the usable width","Newton葉：精度で使える幅が決まる");
    b.push(t(30,40,title,30,750),t(30,70,L("Nine complex inputs per width · exacting 70-digit DFT reference","各幅9入力・70桁の直接DFT参照"),19,400,C.muted),t(30,111,L("Leaf size","葉の幅"),20,650));
    [32,64].forEach((bits,j)=>b.push(t(440+j*320,110,`float${bits}`,24,700,C.ink,"middle")));
    [8,16,32,64,128].forEach((n,i)=>{let y=130+i*57;b.push(t(30,y+33,String(n),23,700));[32,64].forEach((bits,j)=>{let r=one(limits.summary.widths,x=>x.n===n&&x.bits===bits&&x.method==="newton");let x=286+j*320;let ok=r.passed_inputs===9;b.push(rect(x,y,308,49,ok?C.pale:C.warn),t(x+17,y+31,`${r.passed_inputs}/9`,23,750,ok?C.teal:C.orange),t(x+288,y+30,`L2 ${exp(r.worst_finite_relative_l2)}`,18,550,C.ink,"end"))})});
    b.push(t(30,449,L("Green: all nine meet both error limits. L2 is the worst finite relative L2 error.","緑：9入力すべてが誤差基準に合格。L2は最大の有限相対L2誤差。"),17,500,C.muted),t(30,475,L("Tested widths only; failed results can still be finite. The hybrid uses width 8.","試験した幅のみ。失敗しても有限値は返る。混成版は8点葉を使用。"),17,400,C.muted));
    put("adoption-precision",ja,svg(496,title,L("All nine inputs pass at float32 width 8 and float64 widths 8 and 16. Larger tested widths fail for some inputs.","単精度8点、倍精度8・16点は9入力合格。より大きい試験幅は一部不合格。"),b));
    // Recursion: bounded gate counts, not time.
    b=[];title=L("Recursion screen: exact, but not cheaper","再帰の有界探索：厳密一致しても演算は減らない");
    b.push(t(30,40,title,30,750),t(30,70,L("256-point cyclic DFT over F₉₉₈₂₄₄₃₅₃ · 8 packing candidates + control","有限体上の256点巡回DFT・詰め込み8候補と通常方式"),19,400,C.muted));
    const maxg=180000, gx=280, gw=540;
    [[classical,L("Classical radix-2","通常radix-2"),C.teal],[single,L("Best 1-level packing","1段の最小"),C.blue],[double,L("Best 2-level packing","2段の最小"),C.orange]].forEach(([r,label,col],i)=>{let y=110+i*63;b.push(t(30,y+24,label,20,650),rect(gx,y,gw*r.gates/maxg,32,col),t(gx+gw*r.gates/maxg+12,y+24,comma(r.gates),22,700))});
    b.push(line(30,304,930,304),t(30,340,L("All 256 basis vectors match for every circuit.","全回路で256基底に厳密一致。"),22,700),t(30,368,L("Gate counts, not wall time. This is not a general lower bound.","ゲート数の比較であり、CPU時間や一般の下界ではない。"),18,400,C.muted));
    put("adoption-recursion",ja,svg(391,title,L("The smallest one- and two-level packing candidates require more gates than the classical compiled circuit.","詰め込み1段・2段の最小候補も通常回路よりゲート数が多い。"),b));
  }
  // Reconstruct the measured 128x128 fixture and its independent, exact spatial reference.
  // All pixels and coefficients have denominator 256: use integer numerators (denominator 65536).
  const n=128, crop=48;
  function fixture(k) {
    let seed=79;
    const next=()=>{seed=(seed^(seed<<13))>>>0;seed=(seed^(seed>>>17))>>>0;seed=(seed^(seed<<5))>>>0;return seed;};
    const input=Array.from({length:n*n},()=>next()&255);
    const kernel=Array.from({length:k*k},()=>next()%7-3);
    kernel[0]=kernel[k+1]=1;kernel[1]=kernel[k]=0;
    let ref=new Int32Array(n*n), radius=k>>1, sum=0;
    for(let y=0;y<n;y++)for(let x=0;x<n;x++){
      let a=0;
      for(let j=Math.max(0,y+radius-(n-1));j<=Math.min(k-1,y+radius);j++){
        let row=(y+radius-j)*n,krow=j*k;
        for(let i=Math.max(0,x+radius-(n-1));i<=Math.min(k-1,x+radius);i++)a+=input[row+x+radius-i]*kernel[krow+i];
      }
      ref[y*n+x]=a;sum+=a;
    }
    const recorded=raw.filter(r=>r.kind==="image"&&r.side===n&&r.kernel===k&&r.method==="spatial");
    check(recorded.length===3,`expected three reference checksum records for ${k}`);
    // C++ default stream formatting uses six significant digits. Compare at that precision.
    check(recorded.every(r=>Number((sum/65536).toPrecision(6))===r.samples[0].checksum),`fixture checksum mismatch for ${k}`);
    return {input,ref,checksum:sum/65536};
  }
  const f7=fixture(7), f63=fixture(63);
  check(f7.input.every((v,i)=>v===f63.input[i]),"fixture images differ");
  const cropValues=a=>Array.from({length:crop*crop},(_,i)=>a[Math.floor(i/crop)*n+i%crop]);
  const a=cropValues(f7.input),b=cropValues(f7.ref).map(v=>v/65536),c=cropValues(f63.ref).map(v=>v/65536);
  const bound=Math.max(...b.map(Math.abs),...c.map(Math.abs));
  const gr=Array.from({length:16},(_,i)=>{const v=Math.round(i*255/15).toString(16).padStart(2,"0");return "#"+v+v+v});
  const diverge=["#20477a","#386293","#5480aa","#7399bf","#9ab4d1","#c2d2e3","#e4ebf2","#ffffff","#f8e2d6","#f0c1a6","#e79c75","#d9764a","#bf5534","#9e392a","#7a2424"];
  function tile(values, palette, index, ox,oy,side=crop,scale=5){
    let paths=palette.map(()=>[]);
    for(let i=0;i<values.length;i++){let x=i%side,y=Math.floor(i/side);paths[index(values[i])].push(`M${x} ${y}h1v1h-1z`)}
    return `<g transform="translate(${ox} ${oy}) scale(${scale})" shape-rendering="crispEdges">${paths.map((p,i)=>p.length?`<path fill="${palette[i]}" d="${p.join("")}"/>`:"").join("")}</g>`;
  }
  const panels=[tile(a,gr,v=>Math.round(v*15/255),30,106),tile(b,diverge,v=>Math.round((v/bound+1)*7),360,106),tile(c,diverge,v=>Math.round((v/bound+1)*7),690,106)];
  for(const ja of [false,true]){
    const L=(en,jp)=>ja?jp:en;
    const title=L("What the image benchmark actually computes","画像ベンチマークの入力と参照出力");
    let p=[t(30,40,title,30,750),t(30,70,L("128 × 128 seeded fixture · top-left 48 × 48 crop · zero exterior","128 × 128の固定seed入力・左上48 × 48を拡大・画像外はゼロ"),18,400,C.muted),...panels];
    [L("Input (0–1)","入力（0〜1）"),L("7 × 7 reference","7 × 7 参照出力"),L("63 × 63 reference","63 × 63 参照出力")].forEach((s,i)=>p.push(t(150+i*330,93,s,20,650,C.ink,"middle")));
    const sx=380;diverge.forEach((col,i)=>p.push(rect(sx+i*12,369,12,14,col,0)));
    p.push(t(sx-8,382,`−${fmt(bound,3)}`,16,500,C.muted,"end"),t(sx+15*12+8,382,`+${fmt(bound,3)}`,16,500,C.muted),t(sx+90,405,"0",16,500,C.muted,"middle"));
    p.push(t(30,432,L("Output colors share a signed scale; visual quantization is for display only.","出力2枚は共通の符号付き色尺度。表示用の色量子化のみ。"),17,500,C.muted),t(30,457,L("Regenerated spatial reference; not saved vDSP/vImage output or a new timing.","再生成した空間直接和の参照。vDSP/vImageの保存出力・新規計測ではない。"),17,400,C.muted));
    put("image-fixture",ja,svg(478,title,L("The seeded random input and two reference convolutions, visualized with a common diverging output scale.","固定seedの入力と2つの参照畳み込みを、共通の発散色尺度で表示。"),p));
  }
  const imageRows = imageStudy.measurements.filter(row => row.side === 1024);
  const widths = [...new Set(imageRows.map(row => row.kernel))].sort((a,b) => a-b);
  const atTile = (rows, method) => widths.map(k =>
    one(rows, r => r.kernel === k && r.method === method && r.fft_side === 256).reuse_ns / 1e6);
  const spatialTimes = widths.map(k => Math.min(...imageRows
    .filter(r => r.kernel === k && ["spatial","vimage"].includes(r.method)).map(r => r.reuse_ns)) / 1e6);
  const series = [
    {en:"Best spatial", ja:"速い方の空間法", color:C.muted, times:spatialTimes},
    {en:"vDSP real", ja:"vDSP実数FFT", color:C.teal, times:atTile(imageRows,"vdsp_real")},
    {en:"Radix-2", ja:"通常radix-2", color:C.blue, times:atTile(imageRows,"radix2")},
    {en:"Newton-8", ja:"Newton8混成", color:C.orange, times:atTile(imageRows,"newton8")}
  ];
  const winRows = windowsImageStudy.measurements.filter(row => row.side === 1024);
  const winSeries = [
    {en:"OpenCV filter2D", ja:"OpenCV filter2D", color:C.muted,
      times:widths.map(k=>one(winRows,r=>r.kernel===k&&r.method==="filter2d").reuse_ns/1e6)},
    {en:"FFTW real", ja:"FFTW実数FFT", color:C.teal, times:atTile(winRows,"fftw_real")},
    {...series[2], times:atTile(winRows,"radix2")},
    {...series[3], times:atTile(winRows,"newton8")}
  ];
  const cropRecord = one(imageRaw,r => r.kind === "crop").samples[0];
  const decoder = new DataView(new ArrayBuffer(4));
  const actual = cropRecord.hybrid_f32_bits.map(bits => {
    decoder.setUint32(0,bits,true);
    return decoder.getFloat32(0,true);
  });
  const difference = actual.map((v,i) => v-cropRecord.reference_units[i]/65536);
  const amplitude = Math.max(...actual.map(Math.abs));
  const error = Math.max(...difference.map(Math.abs));
  check(actual.length === 32*32 && amplitude>0 && error>0, "invalid native image crop");
  const ramps = [
    tile(cropRecord.input_u8,gr,v=>Math.round(v*15/255),30,108,32,7.5),
    tile(actual,diverge,v=>Math.round((v/amplitude+1)*7),360,108,32,7.5),
    tile(difference,diverge,v=>Math.round((v/error+1)*7),690,108,32,7.5)
  ];
  function crossover(name, ja, curves, subtitle, context) {
    const L = (en,jp) => ja ? jp : en;
    const times = curves.flatMap(s => s.times);
    const low = 2*Math.floor(Math.log2(Math.min(...times))/2);
    const high = 2*Math.ceil(Math.log2(Math.max(...times))/2);
    const px = k => 96 + 805*(k-widths[0])/(widths.at(-1)-widths[0]);
    const py = ms => 335 - 205*(Math.log2(ms)-low)/(high-low);
    const title = L("Image convolution as the kernel grows","カーネルを大きくすると画像処理時間はどう変わるか");
    const chart = [t(30,41,title,29,750),t(30,71,L(...subtitle),18,400,C.muted)];
    curves.forEach((s,i) => {
      const x=52+i*223;
      chart.push(rect(x,91,20,5,s.color,1),t(x+27,101,ja?s.ja:s.en,18,600));
    });
    for (let exponent=low;exponent<=high;exponent+=2) {
      const tick=2**exponent, y=py(tick);
      chart.push(line(92,y,910,y),t(84,y+5,String(tick),15,500,C.muted,"end"));
    }
    widths.forEach(k=>chart.push(t(px(k),357,String(k),15,500,C.muted,"middle")));
    for (const s of curves) {
      const coords=s.times.map((ms,i)=>[px(widths[i]),py(ms)]);
      chart.push('<polyline fill="none" stroke="'+s.color+'" stroke-width="2.2" points="'+
        coords.map(p=>p.map(v=>v.toFixed(2)).join(",")).join(" ")+'"/>');
      coords.forEach(([x,y])=>chart.push('<circle cx="'+x.toFixed(2)+'" cy="'+y.toFixed(2)+
        '" r="3.8" fill="'+s.color+'"/>'));
    }
    chart.push(t(488,384,L("Kernel side (pixels)","カーネル辺長（画素）"),18,550,C.ink,"middle"),
      t(30,414,L("Vertical axis: median ms/image on a logarithmic scale. Lower is faster.",
                 "縦軸は1枚あたりの中央値（ms、対数目盛）。下ほど高速。"),17,450,C.muted),
      t(30,438,L(...context),17,450,C.muted));
    put(name,ja,svg(457,title,L("End-to-end timing for four algorithms at thirteen measured filter widths.",
      "実測した13種類のカーネル幅における4方式の処理全体の時間。"),chart));
  }

  for (const ja of [false,true]) {
    crossover("image-hybrid-crossover", ja, series,
      ["1,024² · binary32 · reused kernel · 256² FFT tiles · M4 Pro, one thread",
       "1,024四方・単精度・カーネル再利用・FFTタイル256四方・M4 Pro 1スレッド"],
      ["Each marker is a measured width. Spatial takes the faster of the loop and vImage.",
       "点は実測した幅。空間法は自作ループとvImageのうち速い方。"]);
    crossover("image-hybrid-crossover-windows", ja, winSeries,
      ["1,024² · binary32 · reused kernel · 256² FFT tiles · Ryzen 7 5825U, one thread",
       "1,024四方・単精度・カーネル再利用・FFTタイル256四方・Ryzen 7 5825U 1スレッド"],
      ["The three FFT backends use the same tiles. OpenCV filter2D processes the whole image.",
       "3つのFFT方式は同じタイルを使用。OpenCV filter2Dは全画面を処理。"]);

    const L = (en,jp) => ja ? jp : en;
    const outputTitle=L("The hybrid's actual image output","ハイブリッドで実際に計算した画像");
    const panels=[t(30,40,outputTitle,30,750),t(30,70,L(
      "128² input · 63² asymmetric kernel · 32² crop crossing the boundary of four tiles",
      "128四方の入力・63四方の非対称カーネル・4タイルの境界をまたぐ32四方の切り出し"),18,400,C.muted),...ramps];
    [L("Input","入力"),L("Newton-8 output","Newton8出力"),L("Hybrid minus exact","混成と厳密解の差")].forEach((v,i)=>
      panels.push(t(150+i*330,97,v,19,650,C.ink,"middle")));
    panels.push(t(150,375,L("Grayscale, 0 to 1","グレー、0～1"),16,500,C.muted,"middle"),
      t(480,375,"±"+amplitude.toFixed(3),16,500,C.muted,"middle"),
      t(810,375,"±"+error.toExponential(2),16,500,C.muted,"middle"));
    panels.push(t(30,411,L("Blue is negative and orange is positive. The error panel has its own magnified scale.",
      "青は負、橙は正。誤差だけ独立した拡大尺度で表示。"),17,500,C.muted),
      t(30,435,L("Output colors use stored binary32 pixels. The reference uses exact integer spatial convolution.",
      "出力の色は実際に保存した単精度の画素値。参照は整数の空間畳み込み。"),17,450,C.muted));
    put("image-hybrid-output",ja,svg(454,outputTitle,L("Native Newton real image crop and signed error against exact convolution.",
      "Newton混成の実出力と整数直接和との差を示す。"),panels));
  }
  return out;
}

const root = fileURLToPath(new URL("../", import.meta.url));
const read = p => readFileSync(join(root,p),"utf8");
const args=process.argv.slice(2);
if(args.length!==1 || !["--write","--check"].includes(args[0])){
  console.error("Usage: node scripts/application_figures.mjs --write|--check");
  process.exit(2);
}
const figures=buildFigures(
  JSON.parse(read("results/derived/audio-backends.json")),
  JSON.parse(read("results/derived/workload-study.json")),
  JSON.parse(read("results/raw/audio-limits.json")),
  read("results/raw/workload-study.jsonl").trim().split("\n").map(JSON.parse),
  JSON.parse(read("results/derived/image-hybrid.json")),
  read("results/raw/image-hybrid.jsonl").trim().split("\n").map(JSON.parse),
  JSON.parse(read("results/derived/image-hybrid-windows.json"))
);
Object.assign(figures, buildPlatformFigures(
  JSON.parse(read("results/derived/audio-backends.json")),
  JSON.parse(read("results/derived/workload-study.json")),
  JSON.parse(read("results/derived/windows-benchmark.json")),
  JSON.parse(read("results/derived/application-evidence.json"))
));
Object.assign(figures, buildTiledPlatformFigures(
  JSON.parse(read("results/derived/image-hybrid.json")),
  JSON.parse(read("results/derived/image-hybrid-windows.json"))
));
Object.assign(figures, buildLaunchFigures(
  read("results/raw/fft-dataflow-forward.csv"),
  read("results/raw/fft-dataflow-apps.jsonl"),
  read("results/raw/fft-dataflow-latency.jsonl")
));
Object.assign(figures, buildRangeFigures(
  read("results/raw/fft-range-powers.jsonl"),
  read("results/raw/fft-range-windows-powers.jsonl"),
  read("results/raw/fft-range-other.jsonl"),
  read("results/raw/fft-range-windows-other.jsonl"),
  JSON.parse(read("results/raw/metal-m4-pro/repeat/measurements.json"))
));
Object.assign(figures, buildGeneralFigures(
  read("results/raw/general-fft-powers.jsonl"),
  read("results/raw/general-fft-irregular.jsonl"),
  read("results/raw/ryzen-avx2-real.jsonl"),
  read("results/general-fft-comparison.csv"),
  read("results/ryzen-avx2-comparison.csv"),
  JSON.parse(read("results/raw/ryzen-avx2-environment.json"))
));
for(const [path,content] of Object.entries(figures)){
  const target=join(root,path);
  if(args[0]==="--write"){mkdirSync(dirname(target),{recursive:true});writeFileSync(target,content,"utf8");}
  else if(readFileSync(target,"utf8")!==content)throw Error("Stale figure: "+path);
}
console.log(Object.keys(figures).length+" application figures "+(args[0]==="--write"?"written":"verified"));
