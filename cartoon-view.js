"use strict";
(() => {
  const sub=(a,b)=>a.map((v,i)=>v-b[i]);
  const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
  const unit=v=>v.map(x=>x/(Math.hypot(...v)||1));
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const mean=pts=>[0,1,2].map(k=>pts.reduce((acc,p)=>acc+p[k],0)/pts.length);
  const mix=(a,b,t)=>a.map((v,i)=>v*(1-t)+b[i]*t);
  const tone={context:[.52,.72,.85],partner:[.51,.33,.77],actual:[0,.60,.48],forecast:[.99,.34,.09]};
  const cached=new Map(),pending=new Map();
  function identifier(key,fold,frame){return [key,fold,frame].join("/");}
  Object.defineProperty(window,"CARTOON_FRAME",{configurable:true,set(frame){
    const id=identifier(frame.key,frame.fold,frame.frame);
    cached.set(id,frame);
    if(cached.size>4)cached.delete(cached.keys().next().value);
    pending.get(id)?.resolve(frame);
  }});
  function load(key,fold,end){
    const id=identifier(key,fold,end);
    if(cached.has(id))return Promise.resolve(cached.get(id));
    if(pending.has(id))return pending.get(id).promise;
    let resolve,reject;
    const promise=new Promise((yes,no)=>{resolve=yes;reject=no;});
    pending.set(id,{resolve,reject,promise});
    const tag=document.createElement("script");
    tag.src="cartoon-assets/"+id+".js";
    tag.onload=()=>{if(!cached.has(id))reject(new Error("Cartoon identity mismatch"));tag.remove();pending.delete(id);};
    tag.onerror=()=>{reject(new Error("Missing cartoon"));tag.remove();pending.delete(id);};
    document.head.append(tag);
    return promise;
  }
  function bytes(s){
    const bin=atob(s), out=new Uint8Array(bin.length);
    for(let i=0;i<bin.length;i++)out[i]=bin.charCodeAt(i);
    return out.buffer;
  }
  function unpack(mesh){
    if(!mesh)return null;
    if(mesh.decoded)return mesh.decoded;
    const p=Float32Array.from(new Int16Array(bytes(mesh.p)),n=>n*.01);
    const i=new Uint16Array(bytes(mesh.i)),n=new Float32Array(p.length);
    for(let t=0;t<i.length;t+=3){
      const a=i[t]*3,b=i[t+1]*3,c=i[t+2]*3;
      const x1=p[b]-p[a],y1=p[b+1]-p[a+1],z1=p[b+2]-p[a+2];
      const x2=p[c]-p[a],y2=p[c+1]-p[a+1],z2=p[c+2]-p[a+2];
      const x=y1*z2-z1*y2,y=z1*x2-x1*z2,z=x1*y2-y1*x2;
      for(const k of [a,b,c]){n[k]+=x;n[k+1]+=y;n[k+2]+=z;}
    }
    for(let k=0;k<n.length;k+=3){
      const mag=Math.hypot(n[k],n[k+1],n[k+2])||1;
      n[k]/=mag;n[k+1]/=mag;n[k+2]/=mag;
    }
    // The bounds and camera use a small even sample of the mesh.
    const preview=[];
    for(let k=0,stride=3*Math.max(1,Math.floor(p.length/3600));k<p.length;k+=stride)preview.push([p[k],p[k+1],p[k+2]]);
    mesh.decoded={p,i,n,preview};
    return mesh.decoded;
  }
  function cameraBasis(region,context){
    const center=mean(region),out=unit(sub(center,mean(context)));
    // Favor the exposed face of the selected region. Of nearby orientations,
    // choose the one with the fewest scaffold samples between it and the eye.
    const pole=Math.abs(out[1])>.9?[1,0,0]:[0,1,0];
    const side=unit(cross(out,pole)),up=unit(cross(side,out));
    let best=out,score=Infinity;
    for(const [dx,dy] of [[0,0],[.6,0],[-.6,0],[0,.6],[0,-.6],[.45,.45],[-.45,-.45]]){
      const dir=unit(out.map((v,i)=>v+side[i]*dx+up[i]*dy));
      let hits=0;
      for(const a of region)for(const p of context){
        const v=sub(p,a),depth=dot(v,dir);
        if(depth>2.2 && dot(v,v)-depth*depth<12)hits++;
      }
      if(hits<score){best=dir;score=hits;}
    }
    let longest=0,right;
    for(const a of region)for(const b of region){
      const v=sub(a,b),along=dot(v,best);
      const projected=v.map((n,i)=>n-along*best[i]);
      const len=dot(projected,projected);
      if(len>longest){longest=len;right=unit(projected);}
    }
    return [right,unit(cross(best,right)),best];
  }
  function axesAt(basis,yaw,pitch){
    const [u,v,w]=basis,c=Math.cos(yaw),s=Math.sin(yaw),cp=Math.cos(pitch),sp=Math.sin(pitch);
    const right=u.map((n,i)=>c*n+s*w[i]),z=w.map((n,i)=>c*n-s*u[i]);
    return [right,v.map((n,i)=>cp*n-sp*z[i]),v.map((n,i)=>sp*n+cp*z[i])];
  }

  function makeGL(canvas){
    const gl=canvas.getContext("webgl",{alpha:true,antialias:true,depth:true,preserveDrawingBuffer:true});
    if(!gl)return null;
    const program=gl.createProgram();
    function compile(type,source){
      const sh=gl.createShader(type);
      gl.shaderSource(sh,source);gl.compileShader(sh);
      if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS))throw new Error(gl.getShaderInfoLog(sh));
      gl.attachShader(program,sh);gl.deleteShader(sh);
    }
    compile(gl.VERTEX_SHADER,`attribute vec3 p,n;uniform mat3 basis;uniform vec3 center;
      uniform vec2 scale;varying vec3 direction;varying float depth;
      void main(){vec3 camera=basis*(p-center);direction=basis*n;depth=camera.z;
        gl_Position=vec4(camera.xy*scale,-camera.z/180.0,1.0);}`);
    compile(gl.FRAGMENT_SHADER,`precision mediump float;varying vec3 direction;varying float depth;
      uniform vec3 color;
      void main(){
        vec3 n=normalize(direction);if(n.z<0.0)n=-n;
        vec3 light=normalize(vec3(-0.40,0.63,0.66));
        float key=max(0.0,dot(n,light));
        float soft=0.5+0.5*n.y;
        float spec=pow(max(0.0,dot(normalize(light+vec3(0,0,1)),n)),30.0);
        float rim=pow(1.0-max(0.0,n.z),3.0);
        float fog=clamp(0.94+depth*0.010,0.58,1.05);
        vec3 shaded=color*(0.35+0.64*key+0.13*soft)+vec3(0.17)*spec+color*rim*0.12;
        gl_FragColor=vec4(shaded*fog,1.0);}`);
    gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw new Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    const pos=gl.getAttribLocation(program,"p"),normal=gl.getAttribLocation(program,"n");
    const uniform=Object.fromEntries(["basis","center","scale","color"].map(k=>[k,gl.getUniformLocation(program,k)]));
    let store=new Map();
    function buffer(target,arr){
      const buf=gl.createBuffer();gl.bindBuffer(target,buf);gl.bufferData(target,arr,gl.STATIC_DRAW);return buf;
    }
    function bind(mesh){
      if(!store.has(mesh))store.set(mesh,[buffer(gl.ARRAY_BUFFER,mesh.p),buffer(gl.ARRAY_BUFFER,mesh.n),buffer(gl.ELEMENT_ARRAY_BUFFER,mesh.i)]);
      const [p,n,i]=store.get(mesh);
      gl.bindBuffer(gl.ARRAY_BUFFER,p);gl.enableVertexAttribArray(pos);gl.vertexAttribPointer(pos,3,gl.FLOAT,false,0,0);
      gl.bindBuffer(gl.ARRAY_BUFFER,n);gl.enableVertexAttribArray(normal);gl.vertexAttribPointer(normal,3,gl.FLOAT,false,0,0);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,i);
    }
    return {
      clear(){gl.clearColor(0,0,0,0);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);gl.enable(gl.DEPTH_TEST);},
      release(){for(const bs of store.values())for(const b of bs)gl.deleteBuffer(b);store=new Map();},
      paint(view,items,cam){
        gl.viewport(view.x,0,view.w,view.h);
        const [x,y,z]=cam.axes;
        gl.uniformMatrix3fv(uniform.basis,false,[x[0],y[0],z[0],x[1],y[1],z[1],x[2],y[2],z[2]]);
        gl.uniform3fv(uniform.center,cam.center);
        gl.uniform2f(uniform.scale,cam.scale*2/view.w,cam.scale*2/view.h);
        for(const [mesh,color] of items){
          if(!mesh)continue;
          bind(mesh);gl.uniform3fv(uniform.color,color);
          gl.drawElements(gl.TRIANGLES,mesh.i.length,gl.UNSIGNED_SHORT,0);
        }
      }
    };
  }

  function makeCanvas(canvas){
    // Equivalent triangle projection for browsers without a WebGL context.
    const ctx=canvas.getContext("2d");
    return {
      clear(){ctx.clearRect(0,0,canvas.width,canvas.height);},release(){},
      paint(view,items,cam){
        ctx.save();ctx.beginPath();ctx.rect(view.x,0,view.w,view.h);ctx.clip();
        const tris=[];
        for(const [mesh,color] of items){
          if(!mesh)continue;
          const v=new Float32Array(mesh.p.length);
          for(let k=0;k<v.length;k+=3){
            const p=[mesh.p[k]-cam.center[0],mesh.p[k+1]-cam.center[1],mesh.p[k+2]-cam.center[2]];
            v[k]=view.x+view.w*.5+dot(p,cam.axes[0])*cam.scale;
            v[k+1]=view.h*.5-dot(p,cam.axes[1])*cam.scale;
            v[k+2]=dot(p,cam.axes[2]);
          }
          for(let k=0;k<mesh.i.length;k+=3){
            const a=3*mesh.i[k],b=3*mesh.i[k+1],c=3*mesh.i[k+2];
            const normal=[0,1,2].map(j=>mesh.n[a+j]+mesh.n[b+j]+mesh.n[c+j]);
            const n=unit(cam.axes.map(axis=>dot(axis,normal))),sgn=n[2]<0?-1:1;
            const light=.39+.67*Math.max(0,sgn*dot(n,[-.40,.63,.66]));
            const depth=(v[a+2]+v[b+2]+v[c+2])/3;
            const fog=Math.max(.58,Math.min(1.05,.94+depth*.010));
            tris.push([depth,v[a],v[a+1],v[b],v[b+1],v[c],v[c+1],
              "rgb("+color.map(n=>Math.min(255,Math.round(255*n*light*fog))).join(",")+")"]);
          }
        }
        tris.sort((a,b)=>a[0]-b[0]);
        for(const [,x,y,u,v,s,t,color] of tris){
          ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(u,v);ctx.lineTo(s,t);ctx.closePath();
          ctx.fillStyle=color;ctx.fill();ctx.strokeStyle=color;ctx.lineWidth=.5;ctx.stroke();
        }
        ctx.restore();
      }
    };
  }
  window.makeCartoonViewer=function(canvas){
    const id=s=>document.getElementById(s);
    const renderer=makeGL(canvas)||makeCanvas(canvas);
    const stage=id("molecular-stage"), rayImage=id("ray-image"), status=id("mol-status");
    const mode=id("view-mode"), pose=id("pose-choice"), close=id("zoom-region");
    const exportButton=id("ray-save"), exportSize=id("ray-size"), rayStatus=id("ray-status");
    const locator=id("residue-error"), markers=[id("actual-marker"),id("mean-marker")];
    const active=button=>button?.getAttribute("aria-pressed")==="true";
    let frame=null, source=null, rotationGroup=null, basis, focusPoints=[], allPoints=[], offset=null;
    const sourceToggle=id("source-toggle");
    let yaw=0,pitch=0,drag=null,raf=0,version=0,exportVersion=0,dimensions="";
    let tracer;
    try{
      tracer=window.createMolecularRayTracer({
        onPreview(image){
          if(!frame||drag)return;
          rayImage.width=image.width;rayImage.height=image.height;
          rayImage.getContext("2d").drawImage(image,0,0);
          rayImage.hidden=false;canvas.dataset.rayReady="true";
          canvas.dataset.rayWidth=String(image.width);canvas.dataset.rayHeight=String(image.height);
          if(!exportButton.disabled)rayStatus.textContent="Ray-traced view";
        },
        onProgress(fraction,kind){
          if(kind==="export")rayStatus.textContent="Rendering PNG · "+Math.round(fraction*100)+"%";
        },
        onError(){rayStatus.textContent="Ray rendering unavailable. The interactive cartoon is ready.";}
      });
    }catch(error){console.warn(error);rayStatus.textContent="Ray rendering unavailable.";}
    function interruptRay(){
      ++exportVersion;
      tracer?.clear();rayImage.hidden=true;canvas.dataset.rayReady="false";delete canvas.dataset.rayWidth;delete canvas.dataset.rayHeight;
      exportButton.disabled=!frame||!tracer;
      rayStatus.textContent=tracer?"": "Ray rendering unavailable.";
    }
    function paint(){
      raf=0;
      if(!frame||!basis||!canvas.clientWidth)return;
      const rect=canvas.getBoundingClientRect(),dpr=Math.min(2.5,Math.max(2,devicePixelRatio||1));
      const w=Math.max(1,Math.round(rect.width*dpr)),h=Math.max(1,Math.round(rect.height*dpr));
      if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h;}
      const isSource=mode.value==="source"&&source, split=mode.value==="split", half=split?Math.floor(w/2):w;
      const localFocus=isSource?source.focus:focusPoints,localAll=isSource?source.all:allPoints;
      const points=active(close)?localFocus:localAll,target=mean(localFocus),axes=axesAt(isSource?source.basis:basis,yaw,pitch);
      const lo=[Infinity,Infinity],hi=[-Infinity,-Infinity];
      for(const p of points){
        const fromTarget=sub(p,target);
        for(let k=0;k<2;k++){const u=dot(fromTarget,axes[k]);lo[k]=Math.min(lo[k],u);hi[k]=Math.max(hi[k],u);}
      }
      const pad=active(close)?4.5:2.5;
      const scale=Math.min(half/(hi[0]-lo[0]+2*pad),h/(hi[1]-lo[1]+2*pad));
      const midX=(lo[0]+hi[0])/2,midY=(lo[1]+hi[1])/2;
      const cam={axes,center:target.map((v,k)=>v+midX*axes[0][k]+midY*axes[1][k]),scale};
      const layers=isSource?source.data.layers:frame.layers,comparison=pose.value.startsWith("sample-")?layers.samples?.[Number(pose.value.slice(7))]:layers[pose.value];
      const scaffold=[[unpack(layers.context),tone.context],[unpack(layers.partner),tone.partner]].filter(([mesh])=>mesh);
      if(isSource && layers.helix)scaffold.push([unpack(layers.helix),tone.actual]);
      if(isSource && layers.wall)scaffold.push([unpack(layers.wall),tone.context]);
      const observed=[unpack(layers.actual),tone.actual],forecast=[unpack(comparison),tone.forecast];
      const view=(x,width,items)=>({x,w:width,h,items:[...scaffold,...items],cam});
      const views=split?[view(0,half,[observed]),view(half,w-half,[forecast])]:
        [view(0,w,(isSource||mode.value==="observed")?[observed]:mode.value==="forecast"?[forecast]:[observed,forecast])];
      renderer.clear();
      for(const v of views)renderer.paint(v,v.items,cam);
      for(let i=0;i<markers.length;i++){
        const marker=markers[i];
        if(!marker)continue;
        marker.hidden=true;
        if(isSource||!active(locator)||!offset||pose.value!=="predicted"||
          (mode.value==="observed"&&i===1)||(mode.value==="forecast"&&i===0))continue;
        const pos=sub(i?offset.predicted:offset.actual,cam.center),vp=split?views[i]:views[0];
        const x=vp.x+vp.w*.5+dot(pos,axes[0])*scale,y=h*.5-dot(pos,axes[1])*scale;
        if(y<0||y>h||x<vp.x||x>vp.x+vp.w)continue;
        marker.style.left=(100*x/w)+"%";marker.style.top=(100*y/h)+"%";
        marker.title=offset.residue;marker.hidden=false;
      }
      if(!drag&&tracer){
        rayStatus.textContent="Ray tracing…";
        tracer.update({width:w,height:h,views});
      }
    }
    function redraw(){
      interruptRay();
      if(!raf)raf=requestAnimationFrame(paint);
    }
    function updateLabels(){
      stage.dataset.mode=mode.value;
      if(frame){
        const isSource=mode.value==="source"&&source;
        const displayed=isSource?source.data:frame;
        canvas.dataset.frame=String(displayed.frame);
        canvas.dataset.meshKey=displayed.key;canvas.dataset.meshFold=displayed.fold;
        stage.querySelector(".observed-label").textContent=isSource?"Selected MD · frame "+source.data.frame:"Observed MD";
        if(sourceToggle&&source){
          sourceToggle.textContent=isSource?"Return to forecast overlay":"Inspect selected MD frame "+source.data.frame;
          const timing=id("pair-timing");
          timing.textContent=isSource?timing.dataset.sourceNote:timing.dataset.endpointNote;
        }
        pose.disabled=Boolean(isSource)||mode.value==="observed";
      }
      id("pose-label").textContent=pose.selectedOptions[0]?.textContent||"Forecast mean";
    }
    mode.onchange=()=>{updateLabels();redraw();};
    if(sourceToggle)sourceToggle.onclick=()=>{
      if(!source)return;
      mode.value=mode.value==="source"?"overlay":"source";mode.onchange();
    };
    pose.onchange=()=>{
      if(pose.value!=="predicted")locator?.setAttribute("aria-pressed","false");
      updateLabels();redraw();
    };
    if(locator)locator.onclick=()=>{
      locator.setAttribute("aria-pressed",String(!active(locator)));pose.value="predicted";updateLabels();redraw();
    };
    function setFocus(value){
      if(value!==active(close)){close.setAttribute("aria-pressed",String(value));redraw();}
    }
    close.onclick=()=>setFocus(!active(close));
    function reset(){yaw=0;pitch=0;setFocus(false);redraw();}
    id("reset-camera").onclick=reset;
    canvas.onpointerdown=e=>{
      if(drag||e.button!==0)return;
      canvas.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,e.pointerId];interruptRay();
    };
    canvas.onpointermove=e=>{
      if(!drag||e.pointerId!==drag[2])return;
      yaw+=(e.clientX-drag[0])*.012;pitch+=(e.clientY-drag[1])*.012;
      drag=[e.clientX,e.clientY,e.pointerId];
      if(!raf)raf=requestAnimationFrame(paint);
    };
    canvas.onlostpointercapture=e=>{if(drag?.[2]===e.pointerId){drag=null;redraw();}};
    canvas.onkeydown=e=>{
      const step={ArrowLeft:[-.15,0],ArrowRight:[.15,0],ArrowUp:[0,-.15],ArrowDown:[0,.15]}[e.key];
      if(step){e.preventDefault();yaw+=step[0];pitch+=step[1];redraw();}
      else if(e.key==="Home"){e.preventDefault();reset();}
    };
    new ResizeObserver(()=>{
      const key=canvas.clientWidth+"x"+canvas.clientHeight+"@"+devicePixelRatio;
      if(dimensions!==key){dimensions=key;redraw();}
    }).observe(canvas);
    exportButton.onclick=async()=>{
      if(!frame||!tracer||exportButton.disabled)return;
      if(raf){cancelAnimationFrame(raf);paint();}
      const serial=++exportVersion,size=Number(exportSize.value);
      exportButton.disabled=true;rayStatus.textContent="Rendering PNG…";
      try{
        const blob=await tracer.exportPNG(size);
        if(serial!==exportVersion)return;
        const url=URL.createObjectURL(blob),a=document.createElement("a");
        const displayed=mode.value==="source"?source.data:frame;
        const parts=[displayed.fold,"frame-"+displayed.frame,mode.value];
        if(!["source","observed"].includes(mode.value))parts.push(pose.value);
        a.href=url;a.download=[...parts,size+"px"].join("-")+".png";
        document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),60000);
        rayStatus.textContent="Saved "+size+" px PNG";
      }catch(error){
        if(serial===exportVersion && error.name!=="AbortError")rayStatus.textContent="PNG could not render. Try 2K.";
      }finally{if(serial===exportVersion)exportButton.disabled=false;}
    };
    function clear(){
      ++version;
      frame=null;source=null;offset=null;
      if(sourceToggle)sourceToggle.hidden=true;
      if(mode.value==="source")mode.value="overlay";
      mode.querySelector('option[value="source"]')?.remove();
      renderer.clear();renderer.release();interruptRay();
      delete canvas.dataset.frame;canvas.dataset.ready="loading";
      markers.forEach(m=>{if(m)m.hidden=true;});
    }
    return {clear, reset, setFocus, async show(key,fold,row,largestOffset,origin){
      clear();
      mode.value="overlay";pose.value="predicted";locator?.setAttribute("aria-pressed","false");
      const token=version;
      status.hidden=false;status.textContent="Loading PyMOL geometry…";
      try{
        const [data,start]=await Promise.all([load(key,fold,row.endId),
          origin?load("atlas",origin.system,origin.id).catch(error=>{console.warn(error);return null;}):null]);
        if(token!==version)return;
        if(!data.layers.actual||!data.layers.predicted)throw new Error("Missing paired coordinates");
        frame=data;offset=largestOffset;
        const layers=data.layers,group=key+"/"+fold;
        const options=[["predicted","Forecast mean"],...(layers.start?[["start","Starting region"]]:[]),...(layers.samples||[]).map((_,i)=>["sample-"+i,"Sample "+(i+1)])];
        pose.replaceChildren(...options.map(([v,text])=>new Option(text,v)));
        pose.value="predicted";
        const scaffold=unpack(layers.context);
        focusPoints=[...row.actual,...row.predicted,...(row.start||[])];
        allPoints=[...scaffold.preview,...(unpack(layers.partner)?.preview||[]),...focusPoints];
        if(group!==rotationGroup){basis=cameraBasis(row.actual,scaffold.preview);rotationGroup=group;yaw=0;pitch=0;}
        id("scaffold-key").textContent=key.startsWith("kras")?"KRAS · observed scaffold":"Aurora A · observed scaffold";
        const partner=id("partner-key");
        partner.hidden=!layers.partner;partner.textContent=key.startsWith("kras")?"Sotorasib":"TPX2";
        if(start){
          const observedScaffold=unpack(start.layers.context);
          const focus=start.regionCoords,all=[...observedScaffold.preview];
          for(const name of ["actual","helix","wall","partner"])all.push(...(unpack(start.layers[name])?.preview||[]));
          source={data:start,focus,all,basis:cameraBasis(focus,observedScaffold.preview)};
          mode.add(new Option("Selected MD frame "+start.frame,"source"));
          sourceToggle.hidden=false;
        }
        updateLabels();status.hidden=true;
        canvas.dataset.frame=String(row.endId);canvas.dataset.pairedFrame=String(row.endId);canvas.dataset.system=key;canvas.dataset.fold=fold;canvas.dataset.ready="true";
        redraw();
      }catch(error){
        if(token!==version)return;
        frame=null;renderer.clear();status.hidden=false;status.textContent="Paired cartoon unavailable for this frame.";
        canvas.dataset.ready="error";console.warn(error);
      }
    }};
  };
})();
