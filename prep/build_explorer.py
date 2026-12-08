"""Build an offline, data-linked structure and results explorer."""
from pathlib import Path
import base64, csv, io, json, math
import numpy as np
from openbabel import openbabel as ob
from prepare import read_mol

ROOT = Path(__file__).resolve().parent.parent


def atoms(path):
    return [dict(name=s[12:16].strip(),resn=s[17:20].strip(),chain=s[21],
                 resi=int(s[22:26]),icode=s[26].strip(),
                 x=float(s[30:38]),y=float(s[38:46]),z=float(s[46:54]))
            for s in path.read_text().splitlines() if s.startswith(('ATOM  ','HETATM'))]


def camera_quaternion(points):
    a=np.array(points,dtype=float);a-=a.mean(axis=0)
    _,_,r=np.linalg.svd(a,full_matrices=False)
    if r[0,0]<0:r[0]*=-1
    r[2]=np.cross(r[0],r[1])
    trace=np.trace(r)
    if trace>0:
        s=math.sqrt(trace+1)*2
        q=[(r[2,1]-r[1,2])/s,(r[0,2]-r[2,0])/s,(r[1,0]-r[0,1])/s,.25*s]
    else:
        i=int(np.argmax(np.diag(r)));j=(i+1)%3;k=(i+2)%3
        s=math.sqrt(1+r[i,i]-r[j,j]-r[k,k])*2;q=[0.,0.,0.,0.]
        q[i]=.25*s;q[j]=(r[j,i]+r[i,j])/s;q[k]=(r[k,i]+r[i,k])/s;q[3]=(r[k,j]-r[j,k])/s
    assert abs(sum(v*v for v in q)-1)<1e-8
    return q


def png_data(path):
    return 'data:image/png;base64,'+base64.b64encode(path.read_bytes()).decode()


def build():
    d=ROOT/'docking';out=ROOT/'analysis';out.mkdir(exist_ok=True)
    protein=atoms(d/'receptor.pdb');result=json.loads((d/'results.json').read_text())
    prep=json.loads((d/'preparation.json').read_text())
    reference=read_mol(d/'ligand_crystal.sdf','sdf');reference.DeleteHydrogens()
    refxyz=np.array([[a.GetX(),a.GetY(),a.GetZ()] for a in ob.OBMolAtomIter(reference)])
    mapper=ob.OBIsomorphismMapper.GetInstance(ob.CompileMoleculeQuery(reference))
    mappings=ob.vvpairUIntUInt();mapper.MapAll(reference,mappings)
    symmetry_maps=[list(x) for x in mappings]
    # Preserve the record headers when splitting a multi-record SDF.
    sdf_records=[s.lstrip('\r\n')+'$$$$\n' for s in (d/'all_poses.sdf').read_text().split('$$$$') if s.strip()]
    assert len(sdf_records)==len(result['poses'])
    residues={}
    for a in protein:
        residues.setdefault((a['chain'],a['resi'],a['icode'],a['resn']),[]).append(a)
    poses=[];contact_rows=[]
    for metric,sdf in zip(result['poses'],sdf_records):
        lines=sdf.splitlines();assert int(lines[3][:3])==28
        coordinates=np.array([[float(s[i:i+10]) for i in (0,10,20)] for s in lines[4:32]])
        rmsds=[np.sqrt(np.mean([np.dot(refxyz[i]-coordinates[j],refxyz[i]-coordinates[j]) for i,j in m])) for m in symmetry_maps]
        best=symmetry_maps[int(np.argmin(rmsds))]
        assert abs(min(rmsds)-metric['symmetry_corrected_rmsd_A'])<1e-8
        displacements=[dict(start=dict(zip('xyz',refxyz[i])),end=dict(zip('xyz',coordinates[j])),
                            distance=float(np.linalg.norm(refxyz[i]-coordinates[j])),
                            reference_atom=prep['ligand_names'][i],predicted_atom=prep['ligand_names'][j]) for i,j in best]
        neighbors=[]
        for (chain,resi,icode,resn),aa in residues.items():
            p=np.array([[a[k] for k in 'xyz'] for a in aa]);dist=np.linalg.norm(p[:,None,:]-coordinates[None,:,:],axis=2)
            i,j=np.unravel_index(np.argmin(dist),dist.shape)
            if dist[i,j]<=6:
                record=dict(chain=chain,resi=resi,icode=icode,resn=resn,label=f'{resn} {resi}{icode}',
                            min_distance_A=float(dist[i,j]),protein_atom=aa[i]['name'],ligand_atom=prep['ligand_names'][j],
                            pairs_within_4A=int((dist<=4).sum()),position={k:aa[i][k] for k in 'xyz'})
                neighbors.append(record)
                contact_rows.append(dict(rank=metric['rank'],**{k:v for k,v in record.items() if k!='position'}))
        neighbors.sort(key=lambda a:a['min_distance_A'])
        poses.append(dict(rank=metric['rank'],score=metric['vina_score_kcal_mol'],
                          rmsd=metric['symmetry_corrected_rmsd_A'],sdf=sdf,
                          neighbors=neighbors,displacements=displacements))
    assert len(protein)==4130 and len(residues)==530
    original=atoms(d/'top_pose.pdb');original_by_name={a['name']:a for a in original}
    assert max(math.dist([original_by_name[x['predicted_atom']][k] for k in 'xyz'],[x['end'][k] for k in 'xyz']) for x in poses[0]['displacements'])<1e-8
    contacts=[]
    for c in json.loads((d/'polar_contacts.json').read_text()):
        _,res,atom=c['donor'].split(':')
        start=next(a for a in protein if a['resn']+str(a['resi'])==res and a['name']==atom)
        _,res2,atom2=c['acceptor'].split(':')
        end=next(a for a in original if a['name']==atom2)
        distance=math.dist([start[k] for k in 'xyz'],[end[k] for k in 'xyz'])
        assert abs(distance-c['distance_A'])<.003
        contacts.append(dict(start={k:start[k] for k in 'xyz'},end={k:end[k] for k in 'xyz'},distance=distance))
    summary_path=ROOT/'robustness/summary.json'
    robustness=json.loads(summary_path.read_text()) if summary_path.exists() else None
    metrics=dict(primarySeed=2027,proteinResidues=len(residues),proteinAtoms=len(protein),
                 ligandHeavyAtoms=28,poseCount=len(poses),box_A=prep['box_size_A'],
                 center_A=prep['center_A'],exhaustiveness=32)
    figures=[dict(title=title,file=f'{name}.png',src=png_data(ROOT/'figures'/f'{name}.png'))
             for name,title in [('01_overview','整体结构'),('02_overlay','实验与预测叠合'),('03_pocket','结合口袋')]]
    supplement=ROOT/'figures/04_validation.png'
    if supplement.exists():figures.append(dict(title='重复实验与候选对照',file=supplement.name,src=png_data(supplement)))
    data=dict(protein=(d/'receptor.pdb').read_text(),crystalSdf=(d/'ligand_crystal.sdf').read_text(),
              ligandAtomNames=prep['ligand_names'],poses=poses,contacts=contacts,
              cameraQuaternion=camera_quaternion(refxyz),keyResidues=[86,124,286,295,337],
              robustness=robustness,metrics=metrics,figures=figures)
    s=io.StringIO();w=csv.DictWriter(s,fieldnames=list(contact_rows[0]));w.writeheader();w.writerows(contact_rows)
    (out/'residue_neighbors.csv').write_text(s.getvalue())
    compact=dict(metrics=metrics,poses=[{k:v for k,v in p.items() if k!='sdf'} for p in poses],contacts=contacts)
    (out/'exploration.json').write_text(json.dumps(compact,indent=2)+'\n')
    html=(ROOT/'prep/preview.template.html').read_text()
    for token,value in [('__LIBRARY__',(ROOT/'preview/vendor/3Dmol-min.js').read_text()),
                        ('__DATA__',json.dumps(data,ensure_ascii=False)),
                        ('__APP__',(ROOT/'prep/preview.app.js').read_text())]:
        html=html.replace(token,value.replace('</script','<\\/script'))
    (ROOT/'preview.html').write_text(html)
    print(f'Built {len(poses)} poses, {len(contact_rows)} pose/residue neighbor records; offline viewer:',ROOT/'preview.html')


if __name__=='__main__':build()
