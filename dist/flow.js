"use strict";
const get = id => document.getElementById(id);
const system = get("system"), plot = get("plot"), canvas = get("molecule");
let timer, focusLigand=false;
let dataset, current = 0, yaw = -.3, pitch = .2, points = [], drag = null;
let observedViewer, lastMesh="";
const representation=get("representation");
function hasCartoon(){return Boolean(dataset.loopIndices)||system.value==="kras";}
function showCartoon(){return hasCartoon() && representation.value==="cartoon";}
function svg(tag, attributes, label) {
  const el = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [k,v] of Object.entries(attributes)) el.setAttribute(k,v);
  if (label !== undefined) el.textContent = label;
  plot.append(el);
  return el;
}
function extent(values) {
  const lo=Math.min(...values), hi=Math.max(...values), pad=(hi-lo)*.06 || .1;
  return [lo-pad,hi+pad];
}
function axisLabel(text){
  return text.endsWith("("+dataset.units+")") ? text : text+" ("+dataset.units+")";
}
function drawPlot() {
  plot.replaceChildren();
  const frames=dataset.frames, left=70,right=519,top=18,bottom=318;
  const scaleFrames=dataset.loopIndices
    ? Object.values(window.FLOW).filter(d=>d.loopIndices).flatMap(d=>d.frames)
    : frames;
  const [xmin,xmax]=extent(scaleFrames.map(f=>f.x)), [ymin,ymax]=extent(scaleFrames.map(f=>f.y));
  const label=(x,y,t,other={})=>svg("text",{x,y,"text-anchor":"middle","font-size":14,fill:"#355158",...other},t);
  for(let i=0;i<=4;i++){
    const frac=i/4, x=left+frac*(right-left), y=bottom-frac*(bottom-top);
    svg("line",{x1:x,x2:x,y1:top,y2:bottom,stroke:"#dde6e8"});
    svg("line",{x1:left,x2:right,y1:y,y2:y,stroke:"#dde6e8"});
    label(x,bottom+20,(xmin+frac*(xmax-xmin)).toFixed(2));
    label(left-7,y+5,(ymin+frac*(ymax-ymin)).toFixed(2),{"text-anchor":"end"});
  }
  label((left+right)/2,370,axisLabel(dataset.xlabel));
  label(0,0,axisLabel(dataset.ylabel),{transform:"translate(16,168) rotate(-90)"});
  points=frames.map((f,i)=>{
    const dot=svg("circle",{cx:left+(right-left)*(f.x-xmin)/(xmax-xmin),cy:bottom-(bottom-top)*(f.y-ymin)/(ymax-ymin),r:4,fill:"#24818a","fill-opacity":.72,"data-frame":f.id});
    const title=document.createElementNS(plot.namespaceURI,"title");
    title.textContent="Source frame "+f.id; dot.append(title);
    dot.onclick=()=>select(i); return dot;
  });
}
function drawStructure() {
  const molecular=showCartoon();
  get("observed-stage").hidden=!molecular;
  canvas.hidden=molecular;
  document.querySelector(".stage").classList.toggle("native-cartoon",molecular);
  get("referenceControl").hidden=molecular||!hasCartoon();
  get("auroraLegend").hidden=molecular||!dataset.loopIndices;
  get("krasLegend").hidden=molecular||system.value!=="kras";
  get("reset").hidden=molecular;
  get("focus").hidden=molecular||(!dataset.loopIndices&&dataset.ligandStart==null);
  if(molecular){
    const point=dataset.frames[current], row=window.ATLAS_FORECASTS?.[system.value]?.[point.id];
    const identity=system.value+"/"+point.id;
    if(identity===lastMesh)return;
    lastMesh=identity;
    observedViewer??=window.makeCartoonViewer(get("observed-cartoon"));
    const element=get("observed-cartoon");element.dataset.selectedFrame=String(point.id);
    if(!row){
      observedViewer.clear();
      element.dataset.ready="error";
      get("mol-status").hidden=false;get("mol-status").textContent="Paired coordinates are unavailable.";
      get("pair-timing").textContent="";
      return;
    }
    const time=ns=>Number(ns.toFixed(3))+" ns";
    const timing=get("pair-timing");
    timing.dataset.sourceNote="Selected starting frame "+point.id+" ("+time(row.startNs)+") · Observed MD coordinates";
    timing.dataset.endpointNote=(row.role==="origin"?"Selected starting frame "+point.id+" · Showing observed frame ":"Observed frame ")+row.endId+" ("+time(row.endNs)+") · Forecast from frame "+row.startId+" ("+time(row.startNs)+")";
    timing.textContent=timing.dataset.endpointNote;
    get("target-region").textContent=system.value==="kras"?"Switch II · residues 60–76":"Activation loop · residues 274–299";
    observedViewer.show(row.meshKey,row.meshFold,row,null,row.role==="origin"?{system:system.value,id:point.id}:null);
    return;
  }
  if(lastMesh){observedViewer?.clear();lastMesh="";}
  const coords=dataset.frames[current].xyz, n=coords.length;
  const region=focusLigand ? (dataset.loopIndices ? dataset.loopIndices.map(i=>coords[i]) : coords.slice(dataset.ligandStart,dataset.ligandEnd)) : coords;
  const center=[0,1,2].map(k=>region.reduce((sum,p)=>sum+p[k],0)/region.length);
  const [cx,cy,cz]=center, width=canvas.width, height=canvas.height, ctx=canvas.getContext("2d");
  ctx.clearRect(0,0,width,height);
  const radius=Math.max(1,...region.map(p=>Math.hypot(p[0]-cx,p[1]-cy,p[2]-cz)));
  const scale=.45*Math.min(width,height)/(radius+(focusLigand?5:0));
  function project([x,y,z]){
    x-=cx; y-=cy; z-=cz;
    const u=x*Math.cos(yaw)+z*Math.sin(yaw), v=-x*Math.sin(yaw)+z*Math.cos(yaw);
    return [width/2+scale*u,height/2-scale*(y*Math.cos(pitch)-v*Math.sin(pitch)),v*Math.cos(pitch)+y*Math.sin(pitch)];
  }
  const projected=coords.map(project);
  const cuts=new Set(dataset.breaks), proteinCount=dataset.ligandStart ?? n;
  const bonds=projected.map((_,i)=>i).filter(i=>i>0&&i<proteinCount&&!cuts.has(i));
  bonds.sort((a,b)=>projected[a][2]+projected[a-1][2]-projected[b][2]-projected[b-1][2]);
  ctx.lineCap="round"; ctx.lineWidth=3.8;
  for(const i of bonds){
    if(focusLigand && Math.hypot(...coords[i].map((v,k)=>v-center[k])) > radius+7)continue;
    const t=i/(proteinCount-1), a=projected[i-1], b=projected[i];
    ctx.strokeStyle="rgb("+[68+178*t,191+3*t,199-108*t].map(Math.round).join(",")+")";
    if (system.value === "kras") {
      const resid = dataset.pdbAtoms[i].resid;
      ctx.strokeStyle = "#799397";
      if (resid >= 60 && resid <= 66) ctx.strokeStyle = "#56e6b3";
      if (resid >= 67 && resid <= 76) ctx.strokeStyle = "#ffb44e";
      if (resid >= 92 && resid <= 105) ctx.strokeStyle = "#80b7ff";
    }
    if (dataset.loopIndices) {
      ctx.strokeStyle=dataset.pdbAtoms[i].chain==="B"?"#ffb44e":"#799397";
      if (dataset.loopIndices.includes(i)) ctx.strokeStyle="#56e6b3";
    }
    ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();
  }
  if ((system.value === "kras" || dataset.loopIndices) && get("showReferenceLoop").checked) {
    const frame=dataset.frames[current];
    const overlay=dataset.loopIndices ? frame.referenceLoop : window.krasNative[frame.id].referenceLoop;
    const reference=overlay.map(project);
    ctx.save();
    ctx.lineWidth=2.5;ctx.strokeStyle="#ffffff";ctx.setLineDash([6,5]);ctx.beginPath();
    reference.forEach(([x,y],i)=>i===0?ctx.moveTo(x,y):ctx.lineTo(x,y));
    ctx.stroke();ctx.restore();
  }
  // Draw the small molecule over the Cα trace for visibility, using topology bonds.
  for (const [a,b] of dataset.bonds || []) {
    ctx.lineWidth=3;ctx.strokeStyle=(a>=dataset.ligandEnd||b>=dataset.ligandEnd)?"#bbaafa":"#f78fbd";
    ctx.beginPath();ctx.moveTo(projected[a][0],projected[a][1]);ctx.lineTo(projected[b][0],projected[b][1]);ctx.stroke();
  }
  for(let i=proteinCount;i<n;i++){
    const p=projected[i];ctx.fillStyle=i<(dataset.ligandEnd ?? n)?"#ffa2cb":"#bbaafa";
    ctx.beginPath();ctx.arc(p[0],p[1],2.6,0,Math.PI*2);ctx.fill();
  }
  canvas.dataset.frame=dataset.frames[current].id;
}
function select(index) {
  current=Math.max(0,Math.min(dataset.frames.length-1,index));
  points.forEach((p,i)=>{p.setAttribute("fill-opacity",i===current?"1":".72");p.setAttribute("fill",i===current?"#d46126":"#24818a");p.setAttribute("r",i===current?7:4);});
  points[current].parentNode.append(points[current]); points[current].setAttribute("fill-opacity","1");
  const f=dataset.frames[current];
  get("slider").value=current; get("previous").disabled=current===0; get("next").disabled=current===points.length-1;
  const suffix=showCartoon()?(dataset.loopIndices?"-backbone.pdb":"-heavy.pdb"):".pdb";
  get("snapshot").href="frames/"+system.value+"/"+f.id+suffix;
  const forecast=get("compare-forecast");
  const pair=window.ATLAS_FORECASTS?.[system.value]?.[f.id];
  const pairedPdb=get("endpoint-pdb");
  pairedPdb.hidden=!(showCartoon()&&pair?.role==="origin"&&(pair.backbonePdb||pair.pdb));
  get("snapshot").textContent="Selected frame "+f.id+" PDB";
  if(!pairedPdb.hidden){
    pairedPdb.href=pair.backbonePdb||pair.pdb;
    pairedPdb.textContent="Observed frame "+pair.endId+" PDB";
  }
  // Only link into the benchmark when that exact endpoint is a charted prediction.
  forecast.hidden=!dataset.loopIndices||current===0||!pair||pair.role==="origin";
  if(!forecast.hidden)forecast.href="forecast.html#"+new URLSearchParams({system:pair.meshKey,fold:pair.meshFold,frame:String(pair.endId)});
  get("frameTitle").textContent="Source frame "+f.id;
  get("readout").textContent=[(current+1)+" of "+points.length+" displayed",f.time==null?"Time unavailable":(f.time/1000).toFixed(3)+" ns",dataset.xlabel+" "+f.x.toFixed(2)+" "+dataset.units,dataset.ylabel+" "+f.y.toFixed(2)+" "+dataset.units].join("   ·   ");
  const link=new URL(location.href);
  if (system.value === "kras") {
    const m = window.krasNative[f.id];
    get("readout").textContent += " · α2 "+m.helix.toFixed(2)+" Å · α3 wall "+m.wall.toFixed(2)+" Å · inhibitor "+m.ligand.toFixed(2)+" Å";
  }
  link.hash=new URLSearchParams({system:system.value,frame:String(f.id)});
  get("permalink").href=link.href;
  drawStructure();
}
function stop(){clearInterval(timer);timer=null;get("play").textContent="Play";}
function load(){
  stop();
  focusLigand=false;
  observedViewer?.setFocus(false);
  dataset=window.FLOW[system.value]; get("focus").hidden=dataset.ligandStart==null;get("focus").textContent="Focus ligand"; get("method").textContent=dataset.description;
  get("representation-control").hidden=!hasCartoon();
  representation.value="cartoon";
  get("overlay").textContent=dataset.ligandStart!=null?" · Ligand overlay in pink":"";
  const kras = system.value === "kras";
  const aurora = Boolean(dataset.loopIndices);
  if (aurora) {get("focus").hidden=false;get("focus").textContent="Focus activation loop";}
  document.querySelector(".legend").hidden = kras || aurora;
  get("auroraLegend").hidden = !aurora;
  get("tpx2Key").hidden = !aurora || !dataset.pdbAtoms?.some(a=>a.chain==="B");
  get("krasLegend").hidden = !kras;
  get("referenceControl").hidden = !(kras || aurora);
  get("referenceText").textContent=aurora?" Overlay 1OL5 crystal loop (white dashes)":" Overlay frame 0 loop (white dashes)";
  if(kras||aurora)get("method").textContent+=" The teal cartoon shows the observed "+(aurora?"activation loop (274–299)":"switch II (60–76)")+". Orange shows its predicted Cα coordinates. Blue and purple show the observed scaffold and partner. The browser ray traces PyMOL meshes locally.";
  get("source").href=dataset.source; get("slider").max=dataset.frames.length-1;
  yaw=-.3;pitch=.2;drawPlot();select(0);
}
for (const frame of window.FLOW.serotonin.frames) {
  const nativeValue = window.ergotamineNativeRmsd[frame.id];
  if (!Number.isFinite(nativeValue)) throw new Error("Missing native RMSD for frame "+frame.id);
  frame.y = nativeValue;
}
window.FLOW.serotonin.description += " The RMSD axis uses Chaperone’s native RMSDBlock, run locally against frame 0.";
for (const frame of window.FLOW.kras.frames) frame.y = window.krasNative[frame.id].loop;
window.FLOW.kras.description += " RMSDs shown in the explorer come from a local Chaperone RMSDBlock run.";
for (const [key, d] of Object.entries(window.FLOW)) {
  if (!d.loopIndices) continue;
  for (const f of d.frames) {
    const value = window.auroraNative[key]?.[f.id]?.loop_A;
    if (!Number.isFinite(value) || Math.abs(value-f.y)>0.002) throw new Error("Aurora RMSD mismatch at "+key+" frame "+f.id);
    f.y=value;
  }
  d.description += " The plotted RMSD comes from Chaperone’s local CPU RMSDBlock.";
}
for(const [k,d] of Object.entries(window.FLOW))system.add(new Option(d.name,k));
system.value="aurora-bound-clone25";
system.onchange=load;get("slider").oninput=e=>select(+e.target.value);
get("previous").onclick=()=>select(current-1);get("next").onclick=()=>select(current+1);
get("focus").onclick=()=>{focusLigand=!focusLigand;get("focus").textContent=focusLigand?"Whole protein":dataset.loopIndices?"Focus activation loop":"Focus ligand";drawStructure();};
get("reset").onclick=()=>{yaw=-.3;pitch=.2;if(showCartoon())observedViewer.reset();drawStructure();};
representation.onchange=()=>select(current);
get("showReferenceLoop").onchange=drawStructure;
canvas.onpointerdown=e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId);};
canvas.onpointermove=e=>{if(drag){yaw+=(e.clientX-drag[0])*.012;pitch+=(e.clientY-drag[1])*.012;drag=[e.clientX,e.clientY];drawStructure();}};
canvas.onlostpointercapture=()=>{drag=null;};
canvas.onkeydown=e=>{
  const step={ArrowLeft:[-.12,0],ArrowRight:[.12,0],ArrowUp:[0,-.12],ArrowDown:[0,.12]}[e.key];
  if(step){e.preventDefault();yaw+=step[0];pitch+=step[1];drawStructure();}
};
function followLink(){
  const params=new URLSearchParams(location.hash.slice(1));
  if(Object.hasOwn(window.FLOW, params.get("system"))) system.value=params.get("system");
  load();
  const index=dataset.frames.findIndex(f=>String(f.id)===params.get("frame"));
  if(index>=0)select(index);
  if((system.value==="kras"&&params.get("pocket")==="1")||(dataset.loopIndices&&params.get("loop")==="1")){
    if(showCartoon())observedViewer?.setFocus(true);
    else get("focus").click();
  }
}
get("play").onclick=()=>{
  if(timer){stop();return;}
  if(current===points.length-1)select(0);
  get("play").textContent="Pause";
  timer=setInterval(()=>{if(current===points.length-1){stop();return;} select(current+1);},250);
};
window.addEventListener("hashchange",followLink);
followLink();
