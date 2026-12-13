"use strict";

(() => {
  const byId = id => document.getElementById(id);
  const data = window.FORECASTS;
  if (!data?.aurora?.folds?.length) {
    const warning = byId("load-error");
    warning.textContent = "The saved forecast data could not be loaded. Open forecast.html alongside forecast-data.js.";
    warning.hidden = false;
    return;
  }
  const colors = {forecast:"#ffa660", actual:"#94e9ce", start:"#bbcdf0"};
  const ns = value => Number(value.toFixed(3)).toLocaleString("en-US",{maximumFractionDigits:3});
  const angstrom = value => Number.isFinite(value) ? value.toFixed(2)+" Å" : "—";
  const pct = value => Number.isFinite(value) ? Math.round(100*value)+"%" : "—";
  let activeKey, model, fold, current;
  const chart = byId("chart");
  const cartoon = window.makeCartoonViewer(byId("structure"));
  const conditionLabel = condition => ({bound:"With TPX2",free:"Without TPX2"}[condition] || condition);
  function svg(tag,attrs,content){
    const el = document.createElementNS(chart.namespaceURI,tag);
    Object.entries(attrs).forEach(([key,value])=>el.setAttribute(key,value));
    if(content!==undefined) el.textContent=content;
    chart.append(el);
    return el;
  }
  function options(select,values){
    select.replaceChildren(...values.map(([value,text])=>new Option(text,value)));
  }
  function setHref(el,href){
    el.hidden=!href;
    if(href) el.href=href; else el.removeAttribute("href");
  }
  function renderScores(){
    const score=model.score;
    byId("flow-score").textContent=angstrom(score.flow);
    byId("base-score").textContent=angstrom(score.persistence);
    byId("coverage-score").textContent=pct(score.coverage);
    const gap=score.flow-score.persistence;
    const result=Math.abs(gap)<.0005?"The methods tied at the displayed precision.":(gap>0?"Persistence":"The flow")+" had "+Math.abs(gap).toFixed(3)+" Å lower mean coordinate error.";
    byId("summary-note").textContent=result+" "+score.n+" predictions across "+model.folds.length+" held-out trajectories.";
    byId("method-note").textContent=model.method+" PyMOL assigned secondary structure from the observed MD backbone for its cartoon. The forecast, starting pose and five sample cartoons use their own Cα coordinates and the secondary-structure style from the starting frame. Ribbon shape alone cannot establish a future secondary-structure change. The blue protein scaffold and purple partner use observed coordinates in every display mode. The browser ray traces the PyMOL meshes locally. The chart shows the ensemble median RMSD to "+model.referenceName+" and the central 80% of sampled RMSDs. Coverage is the fraction of observed RMSDs inside this interval.";
    byId("scores").replaceChildren(...model.folds.map(f=>{
      const tr=document.createElement("tr");
      [conditionLabel(f.condition)+" · "+f.label,angstrom(f.score.flow),angstrom(f.score.persistence),pct(f.score.coverage)].forEach(v=>{
        const td=document.createElement("td");td.textContent=v;tr.append(td);
      });
      return tr;
    }));
    const rollout=[];
    if(Number.isFinite(score.twoFlow)) rollout.push("After two steps ("+ns(2*model.lagNs)+" ns), the forecast coordinate error was "+angstrom(score.twoFlow)+" and persistence was "+angstrom(score.twoPersistence)+" across "+score.twoN+" predictions.");
    if(Number.isFinite(score.energy)) rollout.push("One-step ensemble energy score: "+angstrom(score.energy)+" for the forecast and "+angstrom(score.persistenceEnergy)+" for persistence. Lower is better.");
    if(Number.isFinite(score.twoCoverage)) rollout.push("Two-step interval coverage was "+pct(score.twoCoverage)+".");
    if(Number.isFinite(score.empiricalEnergy)) rollout.push("Resampling training displacements gave a one-step energy score of "+angstrom(score.empiricalEnergy)+".");
    byId("rollout").textContent=rollout.join(" ");
    byId("source").textContent=activeKey.startsWith("kras")?"Tatu Pantsar · source trajectories":"Cyphers et al. · source trajectories";
    setHref(byId("source"),model.source);
    setHref(byId("csv"),model.csv);
    setHref(byId("report"),activeKey.startsWith("kras")?"kras-report.html":"aurora-report.html");
  }
  function loadSystem(key,foldId,frameId){
    activeKey=data[key]?.folds?.length ? key : "aurora";
    model=data[activeKey];
    fold=model.folds.find(f=>f.id===foldId)||model.folds[0];
    byId("name").textContent=activeKey==="aurora"?"Aurora A":activeKey.startsWith("kras")?"KRAS G12C":model.name;
    byId("subtitle").textContent=activeKey==="aurora"?"Activation-loop forecast":model.region.split(" · ")[0]+" forecast";
    document.title=byId("name").textContent+" forecast · Chaperone Flow";
    byId("lag").textContent=ns(model.lagNs)+" ns ahead";
    byId("region").textContent=model.region+" · PyMOL cartoons";
    byId("chart-label").textContent="Cα RMSD to "+model.referenceName+" (Å)";
    for(const k of ["aurora","kras"]){
      const nav=byId("nav-"+k);
      nav.href=data[k]?.folds?.length?"#system="+k:"systems.html#"+k;
      if(k===activeKey||(k==="kras"&&activeKey.startsWith("kras"))) nav.setAttribute("aria-current","page");else nav.removeAttribute("aria-current");
    }
    const regions = Object.keys(data).filter(k=>k.startsWith("kras"));
    byId("region-control").hidden=!activeKey.startsWith("kras")||regions.length<2;
    if(activeKey.startsWith("kras")) {
      options(byId("region-choice"),regions.map(k=>[k,data[k].region]));byId("region-choice").value=activeKey;
    }
    const conditions=[...new Set(model.folds.map(f=>f.condition))];
    options(byId("condition"),conditions.map(c=>[c,conditionLabel(c)]));
    byId("condition").value=fold.condition;
    options(byId("fold"),model.folds.filter(f=>f.condition===fold.condition).map(f=>[f.id,f.label]));
    byId("fold").value=fold.id;
    const idx=fold.rows.findIndex(r=>String(r.endId)===String(frameId));
    current=idx<0?0:idx;

    renderScores();
    showRow(current,false);
  }
  function readLocation(){
    const hash=new URLSearchParams(location.hash.slice(1));
    loadSystem(hash.get("system"),hash.get("fold"),hash.get("frame"));
  }
  // replaceState can be restricted on file URLs. The controls still work from disk.
  function updateHash(){
    const hash=new URLSearchParams({system:activeKey,fold:fold.id,frame:String(fold.rows[current].endId)});
    try{history.replaceState(null,"","#"+hash);}catch(e){if(e.name!=="SecurityError") throw e;}
  }
  function renderChart(){
    chart.replaceChildren();
    const size=chart.getBoundingClientRect();
    const width=Math.max(260,size.width),height=Math.max(150,size.height);
    chart.setAttribute("viewBox","0 0 "+width+" "+height);
    const rows=fold.rows,left=width<420?29:44,right=width-10,top=16,bottom=height-44;
    const from=rows[0].endNs,to=rows.at(-1).endNs;
    const blocks=[[]],layout=new Map();
    let position=0;
    rows.forEach((row,i)=>{
      if(i && row.endNs-rows[i-1].endNs>model.lagNs*1.5){blocks.push([]);position+=.65;}
      blocks.at(-1).push(row);layout.set(row.endNs,position);position+=1;
    });
    const compressed=blocks.length>1;
    const ys=model.folds.flatMap(f=>f.rows.flatMap(row=>[row.lo,row.hi,row.observedRmsd,row.predictedRmsd]));
    const floor=Math.max(0,Math.floor(Math.min(...ys)*2)/2-.25);
    const ceil=Math.max(floor+.5,Math.ceil(Math.max(...ys)*2)/2+.25);
    const x=t=>left+(right-left)*(compressed ? layout.get(t)/(position-1||1) : (t-from)/(to-from||1));
    const y=v=>bottom-(bottom-top)*(v-floor)/(ceil-floor);
    const labels=(xp,yp,txt,anchor)=>svg("text",{x:xp,y:yp,"text-anchor":anchor,class:"chart-axis"},txt);
    for(let i=0;i<=3;i++){
      const tick=floor+(ceil-floor)*i/3;
      svg("line",{x1:left,x2:right,y1:y(tick),y2:y(tick),stroke:"#425c51","stroke-width":1});
      labels(left-7,y(tick)+4,tick.toFixed(1),"end");
      const t=compressed ? rows[Math.round((rows.length-1)*i/3)].endNs : from+(to-from)*i/3;
      labels(x(t),bottom+19,ns(Math.round(t*10)/10),i===0?"start":i===3?"end":"middle");
    }
    labels((left+right)/2,height-3,compressed?"Future frame time (ns), gaps compressed":"Future frame time (ns)","middle");
    const points=(values,field)=>values.map(row=>x(row.endNs)+","+y(row[field])).join(" ");
    for(const group of blocks) svg("polygon",{points:points(group,"hi")+" "+points([...group].reverse(),"lo"),fill:"#a48354","fill-opacity":.36});
    for(const [field,stroke,dashes] of [["observedRmsd",colors.actual,"5 3"],["predictedRmsd",colors.forecast,""]]){
      for(const group of blocks) svg("polyline",{points:points(group,field),fill:"none",stroke,"stroke-width":2.2,"stroke-dasharray":dashes});
    }
    const selected=rows[current],sx=x(selected.endNs);
    svg("line",{x1:sx,x2:sx,y1:top,y2:bottom,stroke:"#d8e9d8","stroke-dasharray":"2 4",opacity:.65});
    rows.forEach((row,i)=>svg("circle",{cx:x(row.endNs),cy:y(row.predictedRmsd),r:i===current?5.8:3.3,fill:colors.forecast,stroke:i===current?"#fff1db":colors.forecast,"stroke-width":i===current?2:0,"data-end":row.endId}));
    svg("circle",{cx:sx,cy:y(selected.observedRmsd),r:4,fill:colors.actual,stroke:"#152d29"});
    rows.forEach((row,i)=>{
      const lo=i?(x(rows[i-1].endNs)+x(row.endNs))/2:left-5;
      const hi=i===rows.length-1?right+5:(x(rows[i+1].endNs)+x(row.endNs))/2;
      const hit=svg("rect",{x:lo,y:top,width:hi-lo,height:bottom-top,fill:"transparent",class:"chart-hit","data-frame":row.endId});
      const title=document.createElementNS(chart.namespaceURI,"title");
      title.textContent="Frame "+row.endId+" · "+ns(row.endNs)+" ns · forecast "+angstrom(row.predictedRmsd)+" · observed "+angstrom(row.observedRmsd)+" · 80% interval "+row.lo.toFixed(2)+"–"+angstrom(row.hi);
      hit.append(title);hit.addEventListener("click",()=>showRow(i,true));
    });
  }
  function showRow(index,save){
    current=Math.max(0,Math.min(fold.rows.length-1,index));
    const row=fold.rows[current];renderChart();
    const offset=window.updateResidueError(activeKey,row);
    cartoon.show(activeKey,fold.id,row,offset);
    byId("previous").disabled=current===0;byId("next").disabled=current===fold.rows.length-1;
    byId("index").textContent="Prediction "+(current+1)+" of "+fold.rows.length;
    byId("frame").textContent="MD frame "+row.endId;
    byId("selected-time").textContent="Start "+ns(row.startNs)+" ns · Observed "+ns(row.endNs)+" ns";
    byId("selected-errors").textContent="Coordinate error · forecast "+angstrom(row.flowError)+" · persistence "+angstrom(row.persistenceError);
    setHref(byId("actual-link"),row.viewer);
    setHref(byId("pdb"),row.backbonePdb || row.pdb);
    byId("native-files").hidden = fold.id !== "aurora-bound-clone25" || row.endId !== 700;

    if(save)updateHash();
  }
  byId("region-choice").onchange=e=>{loadSystem(e.target.value);updateHash();};
  byId("condition").onchange=e=>{const f=model.folds.find(v=>v.condition===e.target.value);loadSystem(activeKey,f.id);updateHash();};
  byId("fold").onchange=e=>{loadSystem(activeKey,e.target.value);updateHash();};
  byId("previous").onclick=()=>showRow(current-1,true);byId("next").onclick=()=>showRow(current+1,true);
  chart.onkeydown=e=>{
    const next={ArrowLeft:current-1,ArrowRight:current+1,Home:0,End:fold.rows.length-1}[e.key];
    if(next!==undefined){e.preventDefault();showRow(next,true);}
  };
  window.addEventListener("hashchange",readLocation);
  byId("workspace").hidden=false;readLocation();
  new ResizeObserver(renderChart).observe(chart);
})();
