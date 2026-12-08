"""Camera and rendering commands shared by the three delivered PML files."""
from pathlib import Path
import json,math
import numpy as np
from pymol import cmd

ROOT=Path(__file__).resolve().parent.parent

def initialize():
    cmd.reinitialize()
    for name,rgb in {'ink':[0.12,0.18,0.22],'protein_grey':[0.46,0.64,0.69],
        'domain_blue':[0.27,0.48,0.59],
        'pocket_teal':[0.36,0.56,0.57],'crystal_teal':[0.09,0.46,0.47],
        'predicted_copper':[0.86,0.38,0.18],'oxygen_red':[0.78,0.20,0.21],
        'nitrogen_blue':[0.22,0.39,0.69],'contact_gold':[0.66,0.43,0.09]}.items():cmd.set_color(name,rgb)
    cmd.bg_color('white')
    for setting,value in {'orthoscopic':0,'field_of_view':22,'antialias':2,'ray_trace_mode':0,
        'ray_shadows':1,'ambient':0.22,'direct':0.82,'specular':0.48,'shininess':55,
        'light_count':4,'ambient_occlusion_mode':2,'ambient_occlusion_scale':14,
        'cartoon_cylindrical_helices':0,'cartoon_loop_radius':0.24,
        'depth_cue':0,'ray_opaque_background':1,'cartoon_sampling':14,'cartoon_fancy_helices':1,
        'cartoon_smooth_loops':1,'stick_quality':22,'sphere_quality':3,'label_font_id':7,
        'label_size':12,'label_color':'ink','label_shadow_mode':0,'label_outline_color':'white',
        'dash_color':'contact_gold','dash_width':3.0,'dash_length':0.22,'dash_gap':0.15,
        'label_distance_digits':2,'max_threads':2}.items():cmd.set(setting,value)
    cmd.load(str(ROOT/'docking/receptor_H.pdb'),'protein')
    cmd.load(str(ROOT/'docking/top_pose_H.mol2'),'pose')
    cmd.load(str(ROOT/'docking/ligand_crystal.pdb'),'crystal')
    cmd.hide('everything','all');cmd.dss('protein')
    cmd.color('protein_grey','protein');cmd.color('predicted_copper','pose');cmd.color('crystal_teal','crystal')
    cmd.set('stick_radius',0.20);cmd.set('sphere_scale',0.25)

def elements(selection):
    cmd.color('nitrogen_blue',f'({selection}) and elem N')
    cmd.color('oxygen_red',f'({selection}) and elem O')

def save_scene(name,anchors=None):
    cmd.deselect();cmd.hide('everything','hydro')
    out=ROOT/'figures/raw';out.mkdir(parents=True,exist_ok=True)
    cmd.ray(2400,1800)
    cmd.png(str(out/f'{name}.png'),dpi=300)
    cmd.save(str(ROOT/'pymol'/f'{name}.pse'))
    view=list(cmd.get_view())
    (ROOT/'pymol'/f'{name}.view.json').write_text(json.dumps(view,indent=2))
    if anchors:
        r=np.array(view[:9]).reshape((3,3),order='F');origin=np.array(view[12:15]);translation=np.array(view[9:12])
        focal=900/math.tan(math.radians(cmd.get_setting_float('field_of_view'))/2)
        projected={}
        for label,selection in anchors.items():
            point=np.array(cmd.get_atom_coords(selection) if isinstance(selection,str) else selection);p=r@(point-origin)+translation
            projected[label]=dict(world_A=point.tolist(),pixel=[1200+focal*p[0]/-p[2],900-focal*p[1]/-p[2]])
        (ROOT/'pymol'/f'{name}.anchors.json').write_text(json.dumps(projected,indent=2))

def scene_overview():
    initialize();cmd.show('cartoon','protein')
    cmd.show('sticks','pose');cmd.show('spheres','pose');cmd.set('stick_radius',0.32,'pose');cmd.set('sphere_scale',0.32,'pose')
    elements('pose')
    cmd.orient('protein and not hydro');cmd.turn('x',15);cmd.turn('z',-12);cmd.zoom('protein and not hydro',1.2)
    save_scene('01_overview')
    initialize();cmd.remove('protein and hydro')
    cmd.show('surface','protein');cmd.set('surface_quality',1)
    cmd.set('transparency',.12,'protein');cmd.set('transparency',.78,'byres (protein within 5 of pose)')
    cmd.show('sticks','pose');cmd.show('spheres','pose');cmd.set('stick_radius',.32,'pose');cmd.set('sphere_scale',.32,'pose');elements('pose')
    cmd.orient('protein');cmd.turn('x',15);cmd.turn('z',-12);cmd.zoom('protein',1.2)
    save_scene('01_overview_surface')

def scene_overlay():
    initialize()
    for obj in ('crystal','pose'):
        cmd.show('sticks',obj);cmd.show('spheres',obj)
        cmd.set('stick_radius',0.12,obj);cmd.set('sphere_scale',0.18,obj)
    cmd.orient('crystal or pose');cmd.turn('x',30);cmd.turn('y',15);cmd.turn('z',-8);cmd.zoom('crystal or pose',3.2)
    save_scene('02_overlay')

def scene_pocket():
    initialize();cmd.show('cartoon','byres (protein within 7 of pose)');cmd.set('cartoon_transparency',0.78,'protein')
    selected='protein and resi 86+124+286+295+337'
    cmd.show('sticks',selected);cmd.color('pocket_teal',selected);cmd.set('stick_radius',0.17,selected)
    cmd.show('sticks','pose');cmd.show('spheres','pose');cmd.set('stick_radius',0.23,'pose');cmd.set('sphere_scale',0.26,'pose')
    elements(selected+' or pose')
    pairs=cmd.find_pairs('pose and donors','protein and acceptors',mode=1,cutoff=3.6,angle=55)
    pairs+=cmd.find_pairs('protein and donors','pose and acceptors',mode=1,cutoff=3.6,angle=55)
    contacts=[]
    for aa,bb in pairs:
        a=cmd.get_model(f'{aa[0]} and index {aa[1]}').atom[0]
        b=cmd.get_model(f'{bb[0]} and index {bb[1]}').atom[0]
        contacts.append(dict(donor=f'{aa[0]}:{a.resn}{a.resi}:{a.name}',acceptor=f'{bb[0]}:{b.resn}{b.resi}:{b.name}',distance_A=math.dist(a.coord,b.coord)))
        # Render donor-to-acceptor heavy-atom distances for the geometry-filtered
        # H-bond candidates; avoid labelling H...A distances as D...A distances.
        cmd.distance('hbonds',f'{aa[0]} and index {aa[1]}',f'{bb[0]} and index {bb[1]}',mode=0)
    cmd.hide('labels','all')
    cmd.orient('pose');cmd.turn('x',32);cmd.turn('y',12);cmd.turn('z',-8);cmd.zoom(f'pose or ({selected})',3.1)
    (ROOT/'docking/polar_contacts.json').write_text(json.dumps(contacts,indent=2))
    anchors={'Trp 86':'protein and resi 86 and name CH2',
        'Tyr 124':'protein and resi 124 and name CZ','Trp 286':'protein and resi 286 and name CZ2',
        'Phe 295':'protein and resi 295 and name N','Tyr 337':'protein and resi 337 and name OH',
        'contact-donor':'protein and resi 295 and name N'}
    if pairs:
        aa,bb=pairs[0];p1=np.array(cmd.get_atom_coords(f'{aa[0]} and index {aa[1]}'));p2=np.array(cmd.get_atom_coords(f'{bb[0]} and index {bb[1]}'))
        anchors['H-bond midpoint']=((p1+p2)/2).tolist()
    save_scene('03_pocket',anchors)

cmd.extend('scene_overview',scene_overview)
cmd.extend('scene_overlay',scene_overlay)
cmd.extend('scene_pocket',scene_pocket)
