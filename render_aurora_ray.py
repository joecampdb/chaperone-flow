"""Native CPU PyMOL render and session for Aurora A + TPX2, clone 25 frame 700."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from PIL import Image, ImageChops, ImageDraw, ImageFont
from pymol import cmd
from build_cartoons import DIST, ca_residues

FOLD="aurora-bound-clone25"
REGION="chain A and resi 274-299"
BASE=DIST/"aurora-frame-700-pymol"

def unit(x):
    return x/np.linalg.norm(x)

def camera_for(loop,context):
    eye=unit(loop.mean(0)-context.mean(0))
    right=unit(np.cross(eye,[0,1,0]))
    up=np.cross(eye,right)
    delta=context[:,None,:]-loop[None,:,:]
    def overlap(v):
        z=delta@v
        return np.count_nonzero((z>2.5)&(np.sum(delta*delta,axis=-1)-z*z<13))
    eye=min([unit(eye+a*right+b*up) for a in (-.7,0,.7) for b in (-.5,0,.5)],key=overlap)
    projection=loop-(loop@eye)[:,None]*eye
    _,_,v=np.linalg.svd(projection-projection.mean(0),full_matrices=False)
    right=unit(v[0])
    return np.column_stack([right,unit(np.cross(eye,right)),eye])

def load_states():
    data=json.loads((DIST/"forecast-data.js").read_text().split("=",1)[1].strip().rstrip(";"))
    fold=next(f for f in data["aurora"]["folds"] if f["id"]==FOLD)
    row=next(r for r in fold["rows"] if r["endId"]==700)
    frames=DIST/"frames"/FOLD
    cmd.load(str(DIST/"systems-1OL5.pdb"),"crystal")
    cmd.load(str(frames/"700-backbone.pdb"),"MD_backbone")
    ref=ca_residues(cmd,"crystal and chain A")
    mov=ca_residues(cmd,"MD_backbone and chain A")
    fit=json.loads((DIST/"aurora-selection.json").read_text())["fit_resids"]
    a,b=(np.stack([d[i] for i in fit]) for d in (mov,ref))
    u,_,v=np.linalg.svd((a-a.mean(0)).T@(b-b.mean(0)))
    rot=u@np.diag([1,1,np.linalg.det(u@v)])@v
    def align(x):return (x-a.mean(0))@rot+b.mean(0)
    np.testing.assert_allclose(align([mov[i] for i in range(274,300)]),row["actual"],atol=.002,rtol=0)
    loop=np.array(row["actual"])
    context=align([p for i,p in mov.items() if not 274<=i<=299])
    cam=camera_for(loop,context)
    def orient(x):return (x-context.mean(0))@cam
    cmd.delete("crystal")
    cmd.load_coords(orient(align(cmd.get_coords("MD_backbone"))),"MD_backbone")
    cmd.dss("MD_backbone")
    cmd.load(str(frames/f"{row['startId']}-backbone.pdb"),"starting")
    cmd.dss("starting")
    cmd.create("Forecast_loop",f"starting and {REGION} and name CA")
    cmd.delete("starting")
    cmd.load_coords(orient(np.asarray(row["predicted"])),"Forecast_loop")
    cmd.set("cartoon_trace_atoms",1,"Forecast_loop")
    return row

def build(folder):
    cmd.reinitialize()
    cmd.set("auto_zoom",0)
    row=load_states()
    cmd.hide("everything")
    cmd.show("cartoon","MD_backbone")
    cmd.bg_color("white")
    for k,c in {"ice":[.52,.72,.85],"sheetblue":[.39,.63,.82],"tpx":[.51,.33,.77],
                "measured":[.0,.60,.48],"future":[.99,.34,.09]}.items():cmd.set_color(k,c)
    cmd.color("ice","MD_backbone")
    cmd.color("sheetblue","MD_backbone and ss S")
    cmd.color("tpx","MD_backbone and chain B")
    cmd.color("measured","MD_backbone and "+REGION)
    cmd.color("future","Forecast_loop")
    settings={"orthoscopic":1,"antialias":2,"ambient":.46,"direct":.48,"reflect":.15,
        "spec_reflect":.23,"shininess":35,"ray_shadow":1,"ray_trace_fog":0,"depth_cue":0,
        "cartoon_sampling":16,"cartoon_loop_radius":.38,"cartoon_oval_length":1.45,
        "cartoon_fancy_helices":1,"cartoon_smooth_loops":0,"cartoon_discrete_colors":1,
        "cartoon_fancy_sheets":1,"max_threads":4,"ray_opaque_background":1}
    for name,value in settings.items():cmd.set(name,value)
    cmd.viewport(800,730)
    cmd.zoom("MD_backbone",buffer=2,complete=1)
    panels=[]
    for idx,scene in enumerate(("Observed_MD","Forecast_mean")):
        if idx:
            cmd.hide("cartoon","MD_backbone and "+REGION)
            cmd.show("cartoon","Forecast_loop")
        cmd.scene(scene,"store")
        path=folder/f"view{idx}.png"
        cmd.png(str(path),width=900,height=820,ray=1,quiet=1)
        panels.append(Image.open(path).convert("RGB"))
    cmd.scene("Observed_MD","recall",animate=0)
    cmd.set("scene_buttons",1)
    cmd.save(str((DIST/"aurora-frame-700.pse")))
    cmd.reinitialize()
    cmd.load(str((DIST/"aurora-frame-700.pse")))
    assert cmd.get_scene_list()==["Observed_MD","Forecast_mean"]
    assert cmd.count_atoms("Forecast_loop")==26 and cmd.count_atoms("MD_backbone and chain B and name CA")==43
    for name,expected in [("Observed_MD",0),("Forecast_mean",26)]:
        cmd.scene(name,"recall",animate=0)
        assert cmd.count_atoms("Forecast_loop and rep cartoon")==expected
    return row,panels

def annotate(row,panels):
    white=(255,255,255)
    boxes=[ImageChops.difference(pic,Image.new("RGB",pic.size,white)).getbbox() for pic in panels]
    crop=(min(b[0] for b in boxes)-6,min(b[1] for b in boxes)-6,
          max(b[2] for b in boxes)+7,max(b[3] for b in boxes)+7)
    layout=Image.new("RGB",(1600,1070),white)
    draw=ImageDraw.Draw(layout)
    def font(px,bold=False):
        name="DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
        return ImageFont.truetype("/usr/share/fonts/truetype/dejavu/"+name,px)
    ink="#192f41"
    draw.text((42,20),"Aurora A + TPX2",fill=ink,font=font(55,True))
    draw.text((45,99),f"Activation loop 274–299   ·   Clone 25   ·   MD frame 700   ·   {row['endNs']:.2f} ns",
              fill="#455664",font=font(25))
    draw.line((44,155,1556,155),fill="#cbd8dd",width=2)
    for i,(pic,label,color) in enumerate(zip(panels,["Observed MD","12.5 ns forecast"],["#008570","#d74c19"])):
        x=42+i*800
        draw.ellipse((x,191,x+17,208),fill=color)
        draw.text((x+30,171),label,fill=ink,font=font(39,True))
        item=pic.crop(crop)
        item.thumbnail((746,712),Image.Resampling.LANCZOS)
        layout.paste(item,(x+(746-item.width)//2,230+(712-item.height)//2))
    draw.line((800,226,800,936),fill="#e3e9eb",width=2)
    draw.line((44,948,1556,948),fill="#cbd8dd",width=2)
    draw.text((45,968),"Blue  Aurora A scaffold       Purple  TPX2       Green / orange  Activation loop",font=font(25),fill=ink)
    draw.text((45,1014),"Both panels use the observed scaffold. The orange loop shows the forecast mean Cα positions.",
              font=font(23),fill="#495b69")
    layout.save(BASE.with_suffix(".png"),optimize=True)

if __name__=="__main__":
    with TemporaryDirectory() as tmp:
        row,panels=build(Path(tmp))
        annotate(row,panels)
