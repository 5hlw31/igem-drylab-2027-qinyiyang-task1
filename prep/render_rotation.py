"""Render a genuine PyMOL rotation for README viewers without WebGL."""
from pathlib import Path
import json,runpy,tempfile
import pymol,pymol2
from PIL import Image,ImageDraw,ImageFont

ROOT=Path(__file__).resolve().parent.parent


def render():
    pymol.invocation.parse_args(['pymol','-cq'])
    frames=[]
    with tempfile.TemporaryDirectory(prefix='igem-rotation-') as tmp:
        with pymol2.SingletonPyMOL():
            scene=runpy.run_path(str(ROOT/'pymol/scene_helpers.py'))
            scene['initialize']();c=pymol.cmd
            c.set('ambient_occlusion_mode',0);c.set('antialias',1)
            c.show('cartoon','protein');c.set('cartoon_transparency',.48,'protein')
            c.show('sticks','pose');c.show('spheres','pose')
            c.set('stick_radius',.32,'pose');c.set('sphere_scale',.33,'pose');scene['elements']('pose')
            c.hide('everything','hydro');c.orient('protein and not hydro');c.zoom('protein and not hydro',8)
            c.turn('x',12);base=c.get_view()
            for i in range(48):
                c.set_view(base);c.turn('y',i*7.5);c.ray(960,640)
                path=Path(tmp)/f'{i:03}.png';c.png(str(path));frames.append(Image.open(path).convert('RGB').copy())
                if i%12==0:print('Rotation frame',i+1,'of 48',flush=True)
        font_path=Path('/System/Library/Fonts/Supplemental/Arial.ttf')
        font=ImageFont.truetype(str(font_path),20) if font_path.exists() else ImageFont.truetype('DejaVuSans.ttf',20)
        rmsd=json.loads((ROOT/'docking/results.json').read_text())['primary_metrics']['symmetry_corrected_rmsd_A']
        final=[]
        for frame in frames:
            im=Image.new('RGB',(960,720),'white');im.paste(frame,(0,48))
            d=ImageDraw.Draw(im);d.text((28,13),'4EY7  /  Predicted donepezil in chain A',font=font,fill='#233b47')
            d.text((28,687),f'Seed 2027  |  heavy-atom RMSD {rmsd:.3f} Å  |  camera rotation only',font=font,fill='#617681');final.append(im)
        sample=Image.new('RGB',(960,360),'white')
        for i,im in enumerate(final[::4]):sample.paste(im.resize((160,120)),((i%6)*160,(i//6)*120))
        palette=sample.quantize(colors=192)
        animation=[im.quantize(palette=palette,dither=Image.Dither.NONE) for im in final]
        animation[0].save(ROOT/'figures/05_rotation.gif',save_all=True,append_images=animation[1:],duration=140,loop=0,disposal=2,optimize=True)
        print('Saved 48-frame PyMOL rotation; molecular coordinates are unchanged.',flush=True)


if __name__=='__main__':render()
