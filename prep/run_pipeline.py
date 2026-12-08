"""Reproduce the delivered calculation, figures, and optional viewer."""
from pathlib import Path
import argparse,subprocess,sys,os
ROOT=Path(__file__).resolve().parent.parent

def python(script,*args):
    subprocess.run([sys.executable,str(ROOT/script),*args],cwd=ROOT,check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--figures-only',action='store_true');args=p.parse_args()
    os.chdir(ROOT)
    if not args.figures_only:
        python('prep/prepare.py')
        vina=Path(sys.executable).parent/('vina.exe' if os.name=='nt' else 'vina')
        with open(ROOT/'docking/vina.log','w') as f:
            subprocess.run([str(vina),'--config','docking/vina_config.txt'],cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,check=True)
        python('prep/analyze.py')
    if args.figures_only:
        python('prep/robustness.py')
    else:
        python('prep/robustness.py','--rerun')
    python('prep/plot_validation.py')
    for scene in ['01_overview','02_overlay','03_pocket']:
        python('prep/render.py',scene)
    python('prep/compose_figures.py');python('prep/render_rotation.py')
    python('prep/build_preview.py');python('prep/check_artifacts.py')
