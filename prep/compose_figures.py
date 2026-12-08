"""Add typography and data-linked labels to the genuine PyMOL ray renders.

Molecular images are cropped and uniformly scaled only. No molecular coordinates
or relative atom positions are changed by this presentation step.
"""
from pathlib import Path
import json,math,sys
import numpy as np
from PIL import Image,ImageDraw,ImageFont

ROOT=Path(__file__).resolve().parent.parent
W,H=2600,1850
INK='#233b45';MUTED='#647880';TEAL='#207d83';COPPER='#d26c32'

def font(size,bold=False):
    candidates=[Path('/System/Library/Fonts/Supplemental')/('Arial Bold.ttf' if bold else 'Arial.ttf'),
        Path('/System/Library/Fonts/Supplemental/Arial Unicode.ttf'),
        Path(sys.prefix)/'fonts'/('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf'),
        Path('/usr/share/fonts/truetype/dejavu')/('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf')]
    for f in candidates:
        if f.is_file():return ImageFont.truetype(str(f),size)
    try:return ImageFont.truetype('DejaVuSans.ttf',size)
    except OSError:raise RuntimeError('Install a TrueType font (Arial or DejaVu Sans) for figure labels.')

def frame(number,title,subtitle):
    im=Image.new('RGB',(W,H),'white');d=ImageDraw.Draw(im)
    d.text((90,55),f'0{number}   /   4EY7 RE-DOCKING',font=font(30,True),fill=TEAL)
    d.text((90,110),title,font=font(64,True),fill=INK)
    d.text((92,197),subtitle,font=font(30),fill=MUTED)
    return im,d

def place(im,filename,box,pad=45):
    raw=Image.open(ROOT/'figures/raw'/filename).convert('RGB');a=np.asarray(raw)
    yy,xx=np.where(a.min(axis=2)<242)
    crop=(max(0,int(xx.min())-pad),max(0,int(yy.min())-pad),min(raw.width,int(xx.max())+pad+1),min(raw.height,int(yy.max())+pad+1))
    pic=raw.crop(crop);x0,y0,x1,y1=box
    scale=min((x1-x0)/pic.width,(y1-y0)/pic.height)
    size=(round(pic.width*scale),round(pic.height*scale));pic=pic.resize(size,Image.Resampling.LANCZOS)
    x=round((x0+x1-size[0])/2);y=round((y0+y1-size[1])/2);im.paste(pic,(x,y))
    return lambda p:(x+(p[0]-crop[0])*scale,y+(p[1]-crop[1])*scale)

def legend(d,x,y,color,text):
    d.ellipse((x,y+8,x+19,y+27),fill=color);d.text((x+34,y),text,font=font(31),fill=INK)

def label(d,anchor,text,offset,color=INK):
    f=font(39,True);b=d.textbbox((0,0),text,font=f);tw=b[2]-b[0];th=b[3]-b[1]
    x=max(90,min(W-90-tw,anchor[0]+offset[0]));y=max(290,min(1590-th,anchor[1]+offset[1]))
    end=(x+tw/2,y+th/2+7);d.line((anchor,end),fill='#7e9298',width=3)
    d.ellipse((anchor[0]-5,anchor[1]-5,anchor[0]+5,anchor[1]+5),fill='#627b84')
    d.rounded_rectangle((x-14,y-9,x+tw+14,y+th+20),radius=3,fill='white')
    d.text((x,y),text,font=f,fill=color)

def compose():
    result=json.loads((ROOT/'docking/results.json').read_text())['primary_metrics'];rmsd=result['symmetry_corrected_rmsd_A'];score=result['vina_score_kcal_mol']
    im,d=frame(1,'The binding site in three dimensions','Human acetylcholinesterase · chain A · the same top-ranked E20 pose in both views')
    d.text((100,292),'SURFACE',font=font(28,True),fill=MUTED);d.text((1370,292),'RIBBON',font=font(28,True),fill=MUTED)
    place(im,'01_overview_surface.png',(70,350,1280,1600));place(im,'01_overview.png',(1330,350,2540,1600))
    legend(d,100,1660,'#78a4b2','Protein');legend(d,410,1660,COPPER,'Predicted donepezil (E20)')
    d.text((100,1727),'The surface is locally transparent within 5 Å of E20 to reveal the binding cavity.',font=font(30),fill=MUTED)
    im.save(ROOT/'figures/01_overview.png',dpi=(300,300))
    im,d=frame(2,'Recovery of the experimental pose','Crystal and prediction shown in the original receptor coordinate frame')
    d.text((2040,100),f'{rmsd:.3f} Å',font=font(76,True),fill=TEAL);d.text((2040,195),'heavy-atom RMSD',font=font(28),fill=MUTED)
    place(im,'02_overlay.png',(120,350,2480,1535),pad=60)
    legend(d,120,1640,TEAL,'Crystal E20');legend(d,570,1640,COPPER,'Vina rank 1')
    d.text((120,1720),f'28 heavy atoms · symmetry-corrected · no translation or fitting · Vina score {score:.2f} kcal/mol',font=font(30),fill=MUTED)
    im.save(ROOT/'figures/02_overlay.png',dpi=(300,300))
    im,d=frame(3,'The predicted binding pocket','Nearby residues and a geometry-based hydrogen-bond candidate')
    transform=place(im,'03_pocket.png',(180,355,2420,1550),pad=65)
    anchors=json.loads((ROOT/'pymol/03_pocket.anchors.json').read_text())
    offsets={'Trp 86':(140,110),'Tyr 124':(-300,230),'Trp 286':(-650,-220),'Phe 295':(-230,-135),'Tyr 337':(140,-140)}
    for text,offset in offsets.items():label(d,transform(anchors[text]['pixel']),text,offset)
    contacts=json.loads((ROOT/'docking/polar_contacts.json').read_text())
    if contacts and 'H-bond midpoint' in anchors:
        x,y=transform(anchors['H-bond midpoint']['pixel']);s=f"{contacts[0]['distance_A']:.2f} Å"
        d.text((x+22,y-4),s,font=font(34,True),fill='#956813',stroke_width=4,stroke_fill='white')
    legend(d,100,1650,COPPER,'Ligand carbon');legend(d,590,1650,'#5c8f91','Residue carbon');legend(d,1090,1650,'#356bb0','Nitrogen');legend(d,1460,1650,'#ce4647','Oxygen')
    d.text((100,1720),'Gold dashes: Phe 295 backbone N to ligand carbonyl O; donor–acceptor distance, not proof of bond strength.',font=font(28),fill=MUTED)
    im.save(ROOT/'figures/03_pocket.png',dpi=(300,300))
    captions=f'''# Figure captions\n\n1. **Overview.** Surface and ribbon views of human acetylcholinesterase chain A (4EY7) locate the same highest-ranked predicted E20 pose; local surface transparency reveals the cavity.\n2. **Superposition.** The experimental E20 pose (teal) and Vina rank 1 (copper) have a 28-heavy-atom RMSD of {rmsd:.3f} Å without coordinate fitting.\n3. **Pocket.** The predicted pose is shown with five surrounding residues and a Phe 295–ligand hydrogen-bond candidate at {contacts[0]['distance_A']:.2f} Å donor–acceptor separation, selected by geometric criteria.\n\nAll molecular geometry comes from the supplied structures and Vina output, rendered with PyMOL ray tracing at 2400 × 1800 px. Final figures are 2600 × 1850 px, 300 dpi. Composition only crops white margins, uniformly scales views, and adds labels and legends.\n'''
    (ROOT/'figures/captions.md').write_text(captions)
    print('Composed three figures at',W,H)

if __name__=='__main__':compose()
