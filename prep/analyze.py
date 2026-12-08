"""Measure every ranked Vina pose in the unchanged receptor coordinate frame."""
from pathlib import Path
import csv,io,json,math,re,shutil,subprocess,hashlib
import numpy as np
from openbabel import openbabel as ob
from prepare import read_mol,write_mol,atom_rows,xyz,ROOT,DOCK

def analyze():
    prep=json.loads((DOCK/'preparation.json').read_text())
    ref=read_mol(DOCK/'ligand_crystal.sdf','sdf');ref.DeleteHydrogens()
    refxyz=np.array([(a.GetX(),a.GetY(),a.GetZ()) for a in ob.OBMolAtomIter(ref)])
    query=ob.CompileMoleculeQuery(ref)
    mapper=ob.OBIsomorphismMapper.GetInstance(query)
    mappings=ob.vvpairUIntUInt();mapper.MapAll(ref,mappings)
    maps=[list(pairs) for pairs in mappings]
    assert maps and all(len(p)==28 for p in maps)
    blocks=re.findall(r'MODEL\s+(\d+)\s*\n(.*?)ENDMDL',(DOCK/'poses.pdbqt').read_text(),re.S)
    assert blocks
    rows=[];sdf=[]
    for rank,block in blocks:
        score=float(re.search(r'REMARK VINA RESULT:\s*([-\d.]+)',block).group(1))
        lookup={int(s[6:11]):s for s in atom_rows(block)}
        posexyz=np.zeros((28,3));seen=set()
        for entry in prep['pdbqt_atom_map']:
            s=lookup[entry['pdbqt_serial']]
            assert s[12:16].strip()==entry['name']
            i=entry['sdf_atom_index']-1;posexyz[i]=xyz(s);seen.add(i)
        assert seen==set(range(28))
        name_rmsd=float(np.sqrt(np.mean(np.sum((refxyz-posexyz)**2,axis=1))))
        rmsds=[float(np.sqrt(np.mean([np.dot(refxyz[i]-posexyz[j],refxyz[i]-posexyz[j]) for i,j in p]))) for p in maps]
        best=min(range(len(maps)),key=lambda i:rmsds[i])
        row=dict(rank=int(rank),vina_score_kcal_mol=score,name_mapped_rmsd_A=name_rmsd,symmetry_corrected_rmsd_A=rmsds[best])
        rows.append(row)
        mol=ob.OBMol(ref)
        res=mol.NewResidue();res.SetName('E20');res.SetNum(604);res.SetChain('A')
        for i,a in enumerate(ob.OBMolAtomIter(mol)):
            a.SetVector(*posexyz[i]);res.AddAtom(a);res.SetAtomID(a,prep['ligand_names'][i]);res.SetHetAtom(a,True)
        mol.SetChainsPerceived(True)
        conv=ob.OBConversion();conv.SetOutFormat('sdf');sdf.append(conv.WriteString(mol))
        if int(rank)==1:
            (DOCK/'top_pose.pdbqt').write_text('MODEL 1\n'+block+'ENDMDL\n')
            write_mol(mol,DOCK/'top_pose.sdf','sdf')
            # Preserve PDB identifiers directly from the mapped crystal records.
            crystal_rows=atom_rows((DOCK/'ligand_crystal.pdb').read_text())
            pdbrows=[s[:30]+''.join(f'{v:8.3f}' for v in posexyz[i])+s[54:] for i,s in enumerate(crystal_rows)]
            (DOCK/'top_pose.pdb').write_text('\n'.join(pdbrows+['END'])+'\n')
            mol.CorrectForPH(7.4);mol.AddHydrogens()
            assert mol.GetTotalCharge()==1
            mol.SetChainsPerceived(True)
            write_mol(mol,DOCK/'top_pose_H.mol2','mol2')
            top_mapping=[dict(reference_atom=prep['ligand_names'][i],predicted_atom=prep['ligand_names'][j]) for i,j in maps[best]]
    (DOCK/'all_poses.sdf').write_text(''.join(sdf))
    obrms=shutil.which('obrms') or str(Path(__import__('sys').executable).parent/'obrms')
    check=subprocess.run([obrms,'-f',str(DOCK/'ligand_crystal.sdf'),str(DOCK/'all_poses.sdf')],capture_output=True,text=True,check=True)
    (DOCK/'obrms.log').write_text(check.stdout+check.stderr)
    crosscheck=[float(x) for x in re.findall(r'RMSD .*?\s([-\d.]+)\s*$',check.stdout,re.M)]
    if len(crosscheck)!=len(rows):
        crosscheck=[float(s.split()[-1]) for s in check.stdout.splitlines() if s.startswith('RMSD')]
    assert len(crosscheck)==len(rows),check.stdout
    assert max(abs(r['symmetry_corrected_rmsd_A']-x) for r,x in zip(rows,crosscheck))<1e-4
    s=io.StringIO();writer=csv.DictWriter(s,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (DOCK/'pose_metrics.csv').write_text(s.getvalue())
    result=dict(system=prep['system'],primary_pose_rank=1,primary_metrics=rows[0],success_below_2A=rows[0]['symmetry_corrected_rmsd_A']<2,
        rmsd_definition='28 heavy atoms; original receptor coordinate frame; graph-symmetry corrected; no translation, rotation, fitting or minimization',
        graph_automorphisms=len(maps),best_top_pose_atom_correspondence=top_mapping,independent_obrms_crosscheck_A=crosscheck,poses=rows,
        artifact_sha256={n:hashlib.sha256((DOCK/n).read_bytes()).hexdigest() for n in ['receptor.pdbqt','ligand.pdbqt','ligand_crystal.sdf','vina_config.txt','poses.pdbqt']})
    (DOCK/'results.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(result['primary_metrics'],indent=2));print('No fitting; graph mappings:',len(maps),'Open Babel crosscheck passed')

if __name__=='__main__':analyze()
