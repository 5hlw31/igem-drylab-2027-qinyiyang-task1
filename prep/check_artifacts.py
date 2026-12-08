"""Check the actual scientific data and deliverable files, not just exit codes."""
from pathlib import Path
from collections import Counter
import json,math,hashlib
from PIL import Image
ROOT=Path(__file__).resolve().parent.parent
D=ROOT/'docking'

def rows(path):return [s for s in path.read_text().splitlines() if s.startswith(('ATOM  ','HETATM'))]
def xyz(s):return [float(s[i:i+8]) for i in (30,38,46)]

def check():
    required=['README.md','AI_USAGE.md','AI_DIALOGUE.md','environment.yml','preview.html',
        'figures/captions.md','pymol/scene_helpers.py','prep/run_pipeline.py']
    required += [f'pymol/{n}.pml' for n in ['01_overview','02_overlay','03_pocket']]
    for n in required:assert (ROOT/n).is_file() and (ROOT/n).stat().st_size>0,n
    receptor=rows(D/'receptor.pdb');ref=rows(D/'ligand_crystal.pdb');pose=rows(D/'top_pose.pdb')
    assert len(receptor)==4130 and {s[21] for s in receptor}=={'A'}
    assert not {s[17:20] for s in receptor}&{'HOH','NAG','EDO','NO3','E20'}
    assert len(ref)==len(pose)==28
    a={s[12:16].strip():xyz(s) for s in ref};b={s[12:16].strip():xyz(s) for s in pose};assert a.keys()==b.keys()
    rmsd=math.sqrt(sum(math.dist(a[k],b[k])**2 for k in a)/len(a))
    result=json.loads((D/'results.json').read_text());assert result['primary_pose_rank']==1
    assert abs(rmsd-result['primary_metrics']['name_mapped_rmsd_A'])<1e-9
    for name,expected in result['artifact_sha256'].items():assert hashlib.sha256((D/name).read_bytes()).hexdigest()==expected,name
    assert abs(result['independent_obrms_crosscheck_A'][0]-result['primary_metrics']['symmetry_corrected_rmsd_A'])<1e-4
    qt=rows(D/'receptor.pdbqt');qh=[s for s in qt if s.split()[-1] not in ('H','HD')];assert len(qh)==4130
    pocket=[]
    for res in [86,124,203,286,295,337,338,447]:
        rr=[s for s in qh if int(s[22:26])==res]
        pocket.append(dict(residue=rr[0][17:20]+str(res),heavy_atom_types=dict(Counter(s.split()[-1] for s in rr)),minimum_heavy_atom_distance_to_crystal_A=min(math.dist(xyz(s),xyz(l)) for s in rr for l in ref)))
    (D/'pocket_atom_types.json').write_text(json.dumps(pocket,indent=2)+'\n')
    sizes={}
    for n in ['01_overview','02_overlay','03_pocket']:
        p=ROOT/'figures'/f'{n}.png';im=Image.open(p);im.verify()
        with Image.open(p) as im:
            assert im.size==(2600,1850);assert im.convert('RGB').getpixel((0,0))==(255,255,255);sizes[p.name]=im.size
    html=(ROOT/'preview.html').read_text();assert all(t not in html for t in ['__DATA__','__LIBRARY__','__APP__'])
    assert '<script src=' not in html
    report=dict(independent_name_mapped_rmsd_A=rmsd,input_hashes_match=True,openbabel_rmsd_crosscheck=True,protein_heavy_atoms=len(receptor),ligand_heavy_atoms=len(ref),figures_px=sizes,preview_has_embedded_data=True)
    repeat=json.loads((ROOT/'robustness/summary.json').read_text())
    assert [r['seed'] for r in repeat['runs']]==[2027,2028,2029,2030,2031]
    for n,h in repeat['protocol']['input_sha256'].items():assert hashlib.sha256((D/n).read_bytes()).hexdigest()==h,n
    values=[]
    for trial in repeat['runs']:
        source=ROOT/trial['results_path'];trial_result=json.loads(source.read_text())
        assert trial_result['primary_pose_rank']==1
        assert abs(trial_result['primary_metrics']['symmetry_corrected_rmsd_A']-trial['rmsd_A'])<1e-10
        for n,h in trial_result['artifact_sha256'].items():assert hashlib.sha256((source.parent/n).read_bytes()).hexdigest()==h,(trial['seed'],n)
        values.append(trial['rmsd_A'])
    mean=sum(values)/len(values);sd=math.sqrt(sum((v-mean)**2 for v in values)/(len(values)-1))
    assert abs(mean-repeat['statistics']['rmsd_mean_A'])<1e-10
    assert abs(sd-repeat['statistics']['rmsd_sample_sd_A'])<1e-10
    explorer=json.loads((ROOT/'analysis/exploration.json').read_text())
    assert len(explorer['poses'])==len(result['poses'])
    for p,expected in zip(explorer['poses'],result['poses']):
        assert p['rank']==expected['rank'] and p['score']==expected['vina_score_kcal_mol']
        assert abs(p['rmsd']-expected['symmetry_corrected_rmsd_A'])<1e-10
        independent=math.sqrt(sum(math.dist(list(x['start'].values()),list(x['end'].values()))**2 for x in p['displacements'])/28)
        assert abs(p['rmsd']-independent)<1e-10
    with Image.open(ROOT/'figures/04_validation.png') as im:assert im.width>=2000;report['supplementary_figure_px']=im.size
    with Image.open(ROOT/'figures/05_rotation.gif') as im:assert im.n_frames==48;report['rotation_frames']=im.n_frames
    report['repeats']=dict(n=len(values),successes=sum(v<2 for v in values),rmsd_mean_A=mean,rmsd_sample_sd_A=sd)
    report['embedded_candidates']=len(explorer['poses'])
    (ROOT/'logs/verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':check()
