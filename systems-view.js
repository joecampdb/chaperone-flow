const palette = {"Aurora A":"#64bac4","TPX2":"#f2b751","KRAS":"#64bac4","Switch II":"#f2b751","Compound 8":"#fc88b6","Cys12 Sγ":"#e5dd4b","UBE2C":"#64bac4","Ubiquitin":"#eda858","RNF214 fragment":"#afa8ed"};
for(const canvas of document.querySelectorAll("canvas[data-code]")){
  const {points,bonds,contacts} = window.systemScenes[canvas.dataset.code];
  const ctx = canvas.getContext("2d");
  const center = [0,1,2].map(k => points.reduce((sum,p)=>sum+p[k],0)/points.length);
  const xyz = points.map(p => center.map((v,k)=>p[k]-v));
  const radius = Math.max(...xyz.map(p=>Math.hypot(...p)));
  let yaw=.3,pitch=.18,drag,selectedContact=0;
  canvas.width=600;canvas.height=450;
  function draw(){
    ctx.clearRect(0,0,600,450);
    const projected=xyz.map(([x,y,z])=>{
      const u=x*Math.cos(yaw)+z*Math.sin(yaw),v=z*Math.cos(yaw)-x*Math.sin(yaw);
      return [300+u*200/radius,225-(y*Math.cos(pitch)-v*Math.sin(pitch))*200/radius,v*Math.cos(pitch)+y*Math.sin(pitch)];
    });
    const depth=([a,b])=>projected[a][2]+projected[b][2];
    for(const [a,b] of [...bonds].sort((i,j)=>depth(i)-depth(j))){
      ctx.beginPath();ctx.moveTo(...projected[a].slice(0,2));ctx.lineTo(...projected[b].slice(0,2));
      ctx.lineWidth=3;ctx.strokeStyle=palette[points[b][3]];ctx.stroke();
    }
    for(let i=0;i<points.length;i++){
      if(points[i][3]==="Compound 8"||points[i][3]==="Cys12 Sγ"){
        ctx.beginPath();ctx.arc(...projected[i].slice(0,2),2.5,0,Math.PI*2);ctx.fillStyle=palette[points[i][3]];ctx.fill();
      }
    }
    if (contacts) {
      const [a,b] = contacts[selectedContact].atoms.map(i=>projected[i]);
      ctx.save();ctx.strokeStyle="#fff";ctx.fillStyle="#fff";ctx.lineWidth=2.2;ctx.setLineDash([4,3]);
      ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();
      for(const p of [a,b]){ctx.beginPath();ctx.arc(p[0],p[1],3.5,0,2*Math.PI);ctx.fill();}
      ctx.restore();
    }
  }
  if (contacts) {
    const descriptions=[
      "Ubiquitin Ile44 Cα to UBE2C Ser137 Cα, its closest crossover-helix Cα. UbiqCore classifies this model as closed.",
      "Ubiquitin Gly76 carbonyl C to UBE2C Cys114 Cα. These atoms reproduce the distance in the deposited model table."
    ];
    const controls=canvas.closest(".entry").querySelectorAll("[data-contact]");
    const choose=index=>{
      selectedContact=index;
      controls.forEach(button=>button.setAttribute("aria-pressed",String(Number(button.dataset.contact)===index)));
      document.getElementById("contact-description").textContent=descriptions[index];
      draw();
    };
    controls.forEach(button=>button.addEventListener("click",()=>choose(Number(button.dataset.contact))));
    choose(0);
  }
  for(const group of new Set(points.map(p=>p[3]))){
    const el=document.createElement("span");el.style.setProperty("--tone",palette[group]);el.textContent=group;
    canvas.parentElement.querySelector(".key").append(el);
  }
  canvas.onpointerdown=e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId);};
  canvas.onpointermove=e=>{if(drag){yaw+=(e.clientX-drag[0])*.012;pitch+=(e.clientY-drag[1])*.012;drag=[e.clientX,e.clientY];draw();}};
  canvas.onlostpointercapture=()=>{drag=null;};
  canvas.onkeydown=e=>{const delta={ArrowLeft:[-.12,0],ArrowRight:[.12,0],ArrowUp:[0,-.12],ArrowDown:[0,.12]}[e.key];if(delta){e.preventDefault();yaw+=delta[0];pitch+=delta[1];draw();}};
  draw();
}
