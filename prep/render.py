"""Execute the delivered PML scene commands through a headless PyMOL instance.

The conda-forge 3.1.0 launcher can exit after importing __init__.py without
running queued scripts. This explicit entry point checks that each PNG exists.
"""
from pathlib import Path
import argparse,os,runpy
import pymol,pymol2

ROOT=Path(__file__).resolve().parent.parent
SCENES=['01_overview','02_overlay','03_pocket']
def render(name):
    os.chdir(ROOT)
    pymol.invocation.parse_args(['pymol','-cq'])
    with pymol2.SingletonPyMOL():
        namespace={}
        for line in (ROOT/'pymol'/f'{name}.pml').read_text().splitlines():
            line=line.strip()
            if not line or line.startswith('#') or line=='quit':continue
            if line.startswith('run '):namespace=runpy.run_path(str(ROOT/line[4:].strip()))
            elif line in namespace:namespace[line]()
            else:raise ValueError('Unsupported scene command: '+line)
    output=ROOT/'figures/raw'/f'{name}.png'
    assert output.is_file() and output.stat().st_size>5000,output
    print('Rendered',output)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('scene',choices=SCENES);args=p.parse_args()
    render(args.scene)
