"use strict";

/*
 * Orthographic ray tracer for indexed PyMOL triangle meshes. A projected grid
 * accelerates parallel rays in each direction (camera and two area-light taps).
 * Depth and the hit normal come from barycentric ray/triangle intersections.
 * The worker function is self-contained so it also loads on file://.
 */
function molecularRayWorker() {
  function project(vertices, axes) {
    const out = new Float32Array(vertices.length);
    for (let i = 0; i < vertices.length; i += 3) {
      const x = vertices[i], y = vertices[i+1], z = vertices[i+2];
      for (let k = 0; k < 3; k++) out[i+k] = x*axes[k][0] + y*axes[k][1] + z*axes[k][2];
    }
    return out;
  }
  function lampBasis(x, y, z) {
    const length = Math.hypot(x, y, z);
    x /= length; y /= length; z /= length;
    const flat = Math.hypot(x, z), a = z/flat, c = -x/flat;
    return [[a,0,c], [y*c,flat,-y*a], [x,y,z]];
  }
  const lamps = [lampBasis(-.51,.59,.68), lampBasis(-.31,.70,.72)];

  class RayGrid {
    constructor(vertices, indices) {
      const faces = indices.length/3;
      this.data = new Float32Array(faces*14);
      this.top = new Float32Array(faces);
      let xmin=Infinity, xmax=-Infinity, ymin=Infinity, ymax=-Infinity;
      const valid=[];
      for (let f=0; f<faces; f++) {
        const a=indices[3*f]*3, b=indices[3*f+1]*3, c=indices[3*f+2]*3;
        const ax=vertices[a], ay=vertices[a+1], az=vertices[a+2];
        const bx=vertices[b], by=vertices[b+1], bz=vertices[b+2];
        const cx=vertices[c], cy=vertices[c+1], cz=vertices[c+2];
        const ux=bx-ax, uy=by-ay, vx=cx-ax, vy=cy-ay, determinant=ux*vy-uy*vx;
        if (Math.abs(determinant)<1e-10) continue;
        const x0=Math.min(ax,bx,cx), x1=Math.max(ax,bx,cx);
        const y0=Math.min(ay,by,cy), y1=Math.max(ay,by,cy);
        this.data.set([ax,ay, vy/determinant,-vx/determinant,-uy/determinant,ux/determinant,
          az,bz-az,cz-az, x0,x1,y0,y1,0], f*14);
        this.top[f]=Math.max(az,bz,cz);
        xmin=Math.min(xmin,x0); xmax=Math.max(xmax,x1);
        ymin=Math.min(ymin,y0); ymax=Math.max(ymax,y1);
        valid.push(f);
      }
      const nx=Math.min(440,Math.max(8,Math.ceil(Math.sqrt(faces*2*(xmax-xmin)/(ymax-ymin||1)))));
      const ny=Math.min(440,Math.max(8,Math.ceil(nx*(ymax-ymin)/(xmax-xmin||1))));
      this.xmin=xmin-0.01; this.ymin=ymin-0.01;
      this.nx=nx; this.ny=ny;
      this.sx=nx/(xmax-xmin+.02); this.sy=ny/(ymax-ymin+.02);
      // Keep cell faces sorted front-to-back for early exit against max depth.
      valid.sort((a,b)=>this.top[b]-this.top[a]);
      const cells=nx*ny, counts=new Uint32Array(cells);
      const limits=new Int32Array(faces*4);
      for(const f of valid) {
        const d=f*14, s=f*4;
        const x0=(this.data[d+9]-this.xmin)*this.sx|0;
        const x1=(this.data[d+10]-this.xmin)*this.sx|0;
        const y0=(this.data[d+11]-this.ymin)*this.sy|0;
        const y1=(this.data[d+12]-this.ymin)*this.sy|0;
        limits.set([x0,x1,y0,y1],s);
        for(let y=y0;y<=y1;y++) for(let x=x0;x<=x1;x++) counts[y*nx+x]++;
      }
      this.start=new Uint32Array(cells+1);
      for(let k=0;k<cells;k++) this.start[k+1]=this.start[k]+counts[k];
      this.faces=new Uint32Array(this.start[cells]);
      counts.fill(0);
      for(const f of valid) {
        const s=f*4;
        for(let y=limits[s+2];y<=limits[s+3];y++) for(let x=limits[s];x<=limits[s+1];x++) {
          const cell=y*nx+x;
          this.faces[this.start[cell]+counts[cell]++]=f;
        }
      }
    }
    hit(x,y,depth,shadow,ignore) {
      const gx=Math.floor((x-this.xmin)*this.sx), gy=Math.floor((y-this.ymin)*this.sy);
      if(gx<0||gx>=this.nx||gy<0||gy>=this.ny) return -1;
      const cell=gy*this.nx+gx, d=this.data;
      let face=-1;
      for(let k=this.start[cell], end=this.start[cell+1]; k<end; k++) {
        const f=this.faces[k], j=f*14;
        if(this.top[f]<depth) break;
        if(f===ignore||x<d[j+9]||x>d[j+10]||y<d[j+11]||y>d[j+12]) continue;
        const px=x-d[j], py=y-d[j+1], u=px*d[j+2]+py*d[j+3], v=px*d[j+4]+py*d[j+5];
        if(u < -1e-6 || v < -1e-6 || u+v>1.000001) continue;
        const z=d[j+6]+d[j+7]*u+d[j+8]*v;
        if(z<depth) continue;
        if(shadow) return f;
        face=f; depth=z; this.u=u; this.v=v; this.z=z;
      }
      return face;
    }
  }

  function makeScene(view, ratio) {
    const items=view.items.filter(([mesh])=>mesh && mesh.i.length);
    const vertices=items.reduce((n,[m])=>n+m.p.length,0);
    const faceIndexCount=items.reduce((n,[m])=>n+m.i.length,0);
    const p=new Float32Array(vertices), n=new Float32Array(vertices), ix=new Uint32Array(faceIndexCount);
    const materials=new Uint8Array(faceIndexCount/3), colors=[];
    let vbase=0, ibase=0;
    for(const [mesh,col] of items) {
      p.set(mesh.p,vbase); n.set(mesh.n,vbase);
      for(let i=0;i<mesh.i.length;i++) ix[ibase+i]=vbase/3+mesh.i[i];
      materials.fill(colors.length,ibase/3,(ibase+mesh.i.length)/3);
      colors.push(col.map(c=>Math.max(0,Math.min(1,c))));
      vbase+=mesh.p.length; ibase+=mesh.i.length;
    }
    const cam=view.cam;
    for(let i=0;i<p.length;i++) p[i]-=cam.center[i%3];
    const pv=project(p,cam.axes);
    return {
      left:Math.round(view.x*ratio), right:Math.round((view.x+view.w)*ratio),
      midX:(view.x+view.w*.5)*ratio, midY:view.h*ratio*.5, pixel:1/(cam.scale*ratio),
      grid:new RayGrid(pv,ix), lights:lamps.map(axes=>new RayGrid(project(pv,axes),ix)),
      n:project(n,cam.axes), ix, colors, materials
    };
  }

  function shade(scene,x,y,face,out) {
    const grid=scene.grid, u=grid.u, v=grid.v, depth=grid.z, a=scene.ix[face*3]*3;
    const b=scene.ix[face*3+1]*3, c=scene.ix[face*3+2]*3, n=scene.n, w=1-u-v;
    let nx=w*n[a]+u*n[b]+v*n[c], ny=w*n[a+1]+u*n[b+1]+v*n[c+1], nz=w*n[a+2]+u*n[b+2]+v*n[c+2];
    const norm=(nz<0?-1:1)/(Math.hypot(nx,ny,nz)||1);
    nx*=norm; ny*=norm; nz*=norm;
    let diffuse=0, specular=0;
    for(let j=0;j<lamps.length;j++) {
      const [r,up,l]=lamps[j];
      const nl=Math.max(0,nx*l[0]+ny*l[1]+nz*l[2]);
      if(nl===0) continue;
      // Bias in Å avoids self-hits on adjacent triangles at grazing angles.
      const lx=x*r[0]+y*r[1]+depth*r[2], ly=x*up[0]+y*up[1]+depth*up[2];
      const lz=x*l[0]+y*l[1]+depth*l[2];
      const visibility=scene.lights[j].hit(lx,ly,lz+.028,true,face)<0?1:.10;
      diffuse+=nl*visibility*.5;
      const nh=(nx*l[0]+ny*l[1]+nz*(1+l[2]))/Math.sqrt(2+2*l[2]);
      specular+=Math.pow(Math.max(0,nh),36)*visibility*.5;
    }
    const color=scene.colors[scene.materials[face]];
    const rim=Math.pow(1-Math.max(0,nz),4);
    const light=.43+.60*diffuse+.09*(ny*.5+.5)+.035*rim;
    for(let k=0;k<3;k++) out[k]=Math.min(255,255*(color[k]*light+.13*specular+.025*rim));
  }

  // Stratified primary rays cover silhouettes, interior contours, and shadow edges.
  const aa4=[[.22,.36],[.71,.13],[.35,.86],[.86,.67]], aa2=[[.27,.25],[.73,.75]];
  self.onmessage=({data:job})=>{
    try {
      const {width,height,chunk,part,workers}=job;
      const scenes=job.scene.views.map(view=>makeScene(view,width/job.scene.width));
      const noise=job.quality==='export'?aa4:aa2, result=new Float64Array(3);
      for(let y0=part*chunk; y0<height; y0+=workers*chunk) {
        const rows=Math.min(chunk,height-y0), pixels=new Uint8ClampedArray(width*rows*4);
        pixels.fill(255);
        for(const s of scenes) {
          for(let y=y0;y<y0+rows;y++) {
            for(let x=Math.max(0,s.left);x<Math.min(width,s.right);x++) {
              let red=0,green=0,blue=0, hits=0;
              for(const [jx,jy] of noise) {
                const px=(x+jx-s.midX)*s.pixel, py=(s.midY-y-jy)*s.pixel;
                const face=s.grid.hit(px,py,-Infinity,false,-1);
                if(face<0)continue;
                shade(s,px,py,face,result);
                red+=result[0];green+=result[1];blue+=result[2];hits++;
              }
              if(!hits)continue;
              const bg=255*(noise.length-hits), p=((y-y0)*width+x)*4;
              pixels[p]=(red+bg)/noise.length; pixels[p+1]=(green+bg)/noise.length; pixels[p+2]=(blue+bg)/noise.length;
            }
          }
        }
        self.postMessage({y:y0,rows,pixels},[pixels.buffer]);
      }
      self.postMessage({done:true});
    } catch(error) {self.postMessage({error:error.message});}
  };
}

(() => {
  let workerURL;
  function newWorker(){
    if(!workerURL)workerURL=URL.createObjectURL(new Blob(['('+molecularRayWorker.toString()+')()'],{type:'text/javascript'}));
    return new Worker(workerURL);
  }
  function sameView(a,b) {
    if(!a||a.width!==b.width||a.height!==b.height||a.views.length!==b.views.length)return false;
    return a.views.every((v,j)=>{
      const q=b.views[j];
      return v.x===q.x&&v.w===q.w&&v.h===q.h&&v.cam.scale===q.cam.scale&&
        v.items.length===q.items.length&&v.items.every(([m,c],i)=>m===q.items[i][0]&&c.every((t,k)=>t===q.items[i][1][k]))&&
        v.cam.center.every((x,i)=>x===q.cam.center[i])&&v.cam.axes.every((row,i)=>row.every((x,k)=>x===q.cam.axes[i][k]));
    });
  }
  window.createMolecularRayTracer=({onPreview,onProgress,onError}={})=>{
    let state=null, cancelJob=null, timer=null, generation=0;
    function cancel(){
      generation++;
      clearTimeout(timer);
      if(cancelJob)cancelJob();
    }
    function render(edge,kind){
      cancel();
      const current=state, token=generation;
      if(!current)return Promise.reject(new Error('Select a molecular frame before rendering.'));
      const ratio=edge/Math.max(current.width,current.height);
      const width=Math.max(1,Math.round(current.width*ratio)), height=Math.max(1,Math.round(current.height*ratio));
      const canvas=document.createElement('canvas');
      canvas.width=width;canvas.height=height;
      const ctx=canvas.getContext('2d',{alpha:false});
      ctx.fillStyle='white';ctx.fillRect(0,0,width,height);
      const scene={width:current.width,views:current.views.map(v=>({
        x:v.x,w:v.w,h:v.h,cam:v.cam,items:v.items.filter(([m])=>m).map(([m,c])=>[{p:m.p,i:m.i,n:m.n},c])
      }))};
      return new Promise((resolve,reject)=>{
        const workers=[];
        let finished=0, painted=0;
        const chunk=kind==='preview'?24:40;
        // Each worker builds a private camera grid and two shadow grids. Bound their
        // replicas on low-memory devices. Pixel bands are streamed, not full frames.
        const memoryCap=navigator.deviceMemory && navigator.deviceMemory<=4?2:4;
        const count=Math.min(Math.ceil(height/chunk),Math.max(1,(navigator.hardwareConcurrency||2)-1),
          memoryCap,kind==='preview'?2:4);
        const stop=()=>{for(const w of workers)w.terminate(); cancelJob=null;};
        cancelJob=()=>{stop();reject(new DOMException('View changed','AbortError'));};
        const fail=error=>{if(token===generation&&cancelJob){stop();reject(error);}};
        onProgress?.(0,kind);
        try {
          for(let part=0;part<count;part++) {
            const worker=newWorker();workers.push(worker);
            worker.onerror=e=>fail(new Error(e.message||'The ray-tracing worker could not run.'));
            worker.onmessage=({data})=>{
              if(token!==generation||!cancelJob)return;
              if(data.error){fail(new Error(data.error));return;}
              if(data.done){if(++finished===count){stop();resolve(canvas);}return;}
              ctx.putImageData(new ImageData(data.pixels,width,data.rows),0,data.y);
              painted+=data.rows;onProgress?.(painted/height,kind);
            };
            worker.postMessage({width,height,part,workers:count,quality:kind,chunk,scene});
          }
        } catch(error) {fail(error);}
      });
    }
    function preview(){
      if(!state)return;
      const edge=Math.min(1800,Math.max(state.width,state.height));
      render(edge,'preview').then(c=>onPreview?.(c)).catch(e=>{if(e.name!=='AbortError')onError?.(e);});
    }
    return {
      clear(){cancel();state=null;},
      update(scene){
        if(sameView(state,scene))return;
        cancel();state=scene;
        timer=setTimeout(preview,220);
      },
      async exportPNG(edge){
        if(![2048,3840].includes(edge))throw new Error('Choose a 2048 or 3840 pixel export.');
        const canvas=await render(edge,'export');
        const token=generation;
        const blob=await new Promise(resolve=>canvas.toBlob(resolve,'image/png'));
        if(token!==generation)throw new DOMException('View changed','AbortError');
        if(!blob)throw new Error('Browser could not encode the image.');
        onPreview?.(canvas);
        return blob;
      }
    };
  };
})();
