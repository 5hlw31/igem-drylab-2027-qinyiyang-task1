"""Prepare 4EY7 chain A / E20 for one pre-specified Vina re-docking run."""
from pathlib import Path
from collections import Counter
import hashlib,json,math,subprocess,shutil
from openbabel import openbabel as ob
import numpy as np
import pymol2

ROOT=Path(__file__).resolve().parent.parent
RAW=ROOT/'prep'/'raw'
DOCK=ROOT/'docking'

def read_mol(path,fmt):
    conv=ob.OBConversion();assert conv.SetInFormat(fmt)
    mol=ob.OBMol();assert conv.ReadFile(mol,str(path)),path
    return mol

def write_mol(mol,path,fmt,options=()):
    conv=ob.OBConversion();assert conv.SetOutFormat(fmt)
    for opt in options:conv.AddOption(opt,ob.OBConversion.OUTOPTIONS)
    assert conv.WriteFile(mol,str(path)),path
    conv.CloseOutFile()

def atom_rows(text):
    return [s for s in text.splitlines() if s.startswith(('ATOM  ','HETATM'))]

def xyz(line):return tuple(float(line[i:i+8]) for i in (30,38,46))

def prepare():
    DOCK.mkdir(parents=True,exist_ok=True)
    raw=(RAW/'4EY7.pdb').read_text()
    rows=atom_rows(raw)
    picked={}
    for s in rows:
        if s[:6]!='ATOM  ' or s[21]!='A':continue
        k=(s[21:27],s[17:20],s[12:16])
        rank=(float(s[54:60] or 0),s[16]==' ',s[16]=='A')
        if k not in picked or rank>picked[k][0]:picked[k]=(rank,s)
    protein=[s[:16]+' '+s[17:] for _,s in picked.values()]
    ref=[s for s in rows if s[21]=='A' and s[17:20]=='E20']
    assert len(ref)==28
    assert {s[22:26].strip() for s in ref}=={'604'}
    ids={int(s[6:11]) for s in protein}
    conn=[]
    for s in raw.splitlines():
        if s.startswith('CONECT'):
            a=[int(s[i:i+5]) for i in range(6,len(s),5) if s[i:i+5].strip()]
            if a and a[0] in ids:
                a=[a[0]]+[x for x in a[1:] if x in ids]
                if len(a)>1:conn.append('CONECT'+''.join(f'{x:5}' for x in a))
    headers=[s for s in raw.splitlines() if
        (s.startswith('HELIX ') and s[19]=='A' and s[31]=='A') or
        (s.startswith('SHEET ') and s[21]=='A' and s[32]=='A') or
        (s.startswith('SSBOND') and s[15]=='A' and s[29]=='A')]
    (DOCK/'receptor.pdb').write_text('\n'.join(headers+protein+conn+['END'])+'\n')
    (DOCK/'ligand_crystal.pdb').write_text('\n'.join(ref+['END'])+'\n')
    ligand=read_mol(RAW/'4EY7_E20.sdf','sdf')
    heavy=[a for a in ob.OBMolAtomIter(ligand) if a.GetAtomicNum()>1]
    assert len(heavy)==28 and ligand.NumBonds()==31
    # ModelServer SDF carries explicit bonds and the same experimental coordinates.
    # Match by element and coordinates, rather than assuming input atom order.
    atom_names=[];unmatched=ref[:];max_delta=0
    res=ligand.NewResidue();res.SetName('E20');res.SetNum(604);res.SetChain('A')
    for a in heavy:
        coord=(a.GetX(),a.GetY(),a.GetZ())
        s=min(unmatched,key=lambda s:math.dist(coord,xyz(s)))
        delta=math.dist(coord,xyz(s));max_delta=max(delta,max_delta)
        assert delta<0.002 and ob.GetSymbol(a.GetAtomicNum()).upper()==s[76:78].strip().upper()
        unmatched.remove(s);name=s[12:16].strip();atom_names.append(name)
        res.AddAtom(a);res.SetAtomID(a,s[12:16]);res.SetHetAtom(a,True)
    write_mol(ligand,DOCK/'ligand_crystal.sdf','sdf')
    original_coords=[(a.GetX(),a.GetY(),a.GetZ()) for a in heavy]
    ligand.CorrectForPH(7.4);ligand.AddHydrogens()
    assert ligand.GetTotalCharge()==1,'Verify E20 piperidine protonation before docking'
    for a,c in zip(list(ob.OBMolAtomIter(ligand))[:28],original_coords):
        assert math.dist((a.GetX(),a.GetY(),a.GetZ()),c)<1e-6
    charges=ob.OBChargeModel.FindType('gasteiger');assert charges.ComputeCharges(ligand)
    write_mol(ligand,DOCK/'ligand_protonated.sdf','sdf')
    write_mol(ligand,DOCK/'ligand_protonated.mol2','mol2')
    write_mol(ligand,DOCK/'ligand.pdbqt','pdbqt',('n',))
    # The SDF conversion can replace PDB residue/atom names with UNL/C.
    # Restore identities using the UNCHANGED input coordinates, without changing
    # PDBQT serial numbers, bond branches, charges or coordinates.
    mapped=[];pdbqt_rows=[];left=list(enumerate(ref));hidx=0
    for s in (DOCK/'ligand.pdbqt').read_text().splitlines():
        if s.startswith(('ATOM  ','HETATM')):
            if s.split()[-1] in ('H','HD'):
                hidx+=1;name=f'H{hidx}'
            else:
                i,r=min(left,key=lambda ir:math.dist(xyz(s),xyz(ir[1])))
                assert math.dist(xyz(s),xyz(r))<0.002
                left.remove((i,r));name=r[12:16].strip()
                mapped.append(dict(pdbqt_serial=int(s[6:11]),name=name,sdf_atom_index=atom_names.index(name)+1))
            s=s[:12]+f'{name:>4}'+s[16]+'E20 A'+f'{604:4}'+s[26:]
        pdbqt_rows.append(s)
    assert not left
    (DOCK/'ligand.pdbqt').write_text('\n'.join(pdbqt_rows)+'\n')
    obabel=str(Path(shutil.which('obabel') or Path(__import__('sys').executable).parent/'obabel'))
    # Explicit standard-residue bond orders avoid the aromaticity failures seen
    # when Open Babel infers every protein bond from PDB distances alone.
    with pymol2.PyMOL() as pymol:
        c=pymol.cmd;c.load(str(DOCK/'receptor.pdb'),'receptor')
        c.h_add('receptor')
        c.save(str(DOCK/'receptor_template_H.mol2'),'receptor')
    logs=['Protein standard-residue bond orders and initial H atoms: PyMOL PDB reader + h_add; heavy coordinates fixed.']
    command=[obabel,str(DOCK/'receptor_template_H.mol2'),'-O',str(DOCK/'receptor_protonated.mol2'),'-p','7.4']
    for args in [command]:
        p=subprocess.run(args,text=True,capture_output=True)
        logs.append('$ '+' '.join(args)+'\n'+p.stdout+p.stderr)
        (DOCK/'preparation.log').write_text('\n'.join(logs))
        p.check_returncode()
    receptor=read_mol(DOCK/'receptor_protonated.mol2','mol2')
    xyzr=np.array([xyz(s) for s in protein]);used=set()
    for residue in ob.OBResidueIter(receptor):
        members=[a for a in ob.OBResidueAtomIter(residue) if a.GetAtomicNum()>1]
        originals=[]
        for a in members:
            d2=np.sum((xyzr-np.array([a.GetX(),a.GetY(),a.GetZ()]))**2,axis=1)
            i=int(np.argmin(d2));assert d2[i]<0.000004 and i not in used
            used.add(i);s=protein[i];originals.append(s)
            residue.SetAtomID(a,s[12:16]);residue.SetHetAtom(a,False)
        assert originals and len({s[21:27] for s in originals})==1
        s=originals[0];residue.SetName(s[17:20]);residue.SetNum(int(s[22:26]));residue.SetChain('A');residue.SetInsertionCode(s[26])
    assert len(used)==len(protein)
    receptor.SetChainsPerceived(True)
    charge_model=ob.OBChargeModel.FindType('gasteiger');assert charge_model.ComputeCharges(receptor)
    write_mol(receptor,DOCK/'receptor_H.pdb','pdb')
    write_mol(receptor,DOCK/'receptor_H.mol2','mol2')
    write_mol(receptor,DOCK/'receptor.pdbqt','pdbqt',('r','n'))
    # OB 3.2.1 may copy HELIX/SHEET/SSBOND headers into PDBQT. Vina's rigid
    # receptor parser accepts coordinate records, not these PDB annotations.
    receptor_qt=DOCK/'receptor.pdbqt'
    receptor_qt.write_text('\n'.join(s for s in receptor_qt.read_text().splitlines() if s.startswith(('ATOM  ','HETATM')))+'\n')
    prepared_heavy=[s for s in atom_rows((DOCK/'receptor_H.pdb').read_text()) if s[76:78].strip() not in ('H','D')]
    assert len(prepared_heavy)==len(protein)
    original_lookup={(s[21:27],s[12:16].strip()):s for s in protein}
    assert max(math.dist(xyz(s),xyz(original_lookup[(s[21:27],s[12:16].strip())])) for s in prepared_heavy)<0.002
    qt_atoms=atom_rows(receptor_qt.read_text())
    checks={}
    for number in (86,286):
        aromatic=[s for s in qt_atoms if int(s[22:26])==number and s.split()[-1]=='A']
        assert len(aromatic)==8,('Trp aromatic typing failed',number,len(aromatic))
        checks[f'TRP{number}_aromatic_carbons']=len(aromatic)
    aromatic_names={'TRP':set('CG CD1 CD2 CE2 CE3 CZ2 CZ3 CH2'.split()),'PHE':set('CG CD1 CD2 CE1 CE2 CZ'.split()),'TYR':set('CG CD1 CD2 CE1 CE2 CZ'.split()),'HIS':set('CG CD2 CE1'.split())}
    aromatic_residues=set()
    for s in qt_atoms:
        rn=s[17:20];name=s[12:16].strip()
        if rn in aromatic_names:
            aromatic_residues.add((rn,s[22:26]))
            if name in aromatic_names[rn]:assert s.split()[-1]=='A',('Aromatic carbon type mismatch',rn,s[22:26],name)
    checks['all_aromatic_residues_checked']=len(aromatic_residues)
    center=[sum(xyz(s)[i] for s in ref)/len(ref) for i in range(3)]
    config='receptor = docking/receptor.pdbqt\nligand = docking/ligand.pdbqt\nout = docking/poses.pdbqt\n'
    config+=''.join(f'center_{c} = {v:.6f}\n' for c,v in zip('xyz',center))
    config+='size_x = 24\nsize_y = 24\nsize_z = 24\nexhaustiveness = 32\nnum_modes = 9\nenergy_range = 3\nseed = 2027\ncpu = 2\n'
    (DOCK/'vina_config.txt').write_text(config)
    record=dict(system='4EY7 / chain A / E20 A 604',protein_heavy_atoms=len(protein),ligand_heavy_atoms=28,
        ligand_formal_charge=ligand.GetTotalCharge(),ligand_names=atom_names,pdbqt_atom_map=mapped,sdf_to_pdb_max_coordinate_difference_A=max_delta,
        center_A=center,box_size_A=[24,24,24],pH_assumption=7.4,receptor_aromatic_checks=checks,
        removed_counts={str(k):v for k,v in Counter((s[21],s[17:20]) for s in rows if not(s.startswith('ATOM  ') and s[21]=='A') and not(s[17:20]=='E20' and s[21]=='A')).items()},
        source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in RAW.iterdir() if p.is_file()})
    (DOCK/'preparation.json').write_text(json.dumps(record,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(record,indent=2,ensure_ascii=False))

if __name__=='__main__':prepare()
