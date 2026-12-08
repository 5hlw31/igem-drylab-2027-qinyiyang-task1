"""Supplementary scientific figure from the complete, fixed-seed results."""
from pathlib import Path
import csv,json,os,tempfile
import numpy as np
os.environ.setdefault('MPLCONFIGDIR',str(Path(tempfile.gettempdir())/'igem-matplotlib-cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent


def plot():
    summary=json.loads((ROOT/'robustness/summary.json').read_text())
    runs=summary['runs'];s=summary['statistics']
    poses=list(csv.DictReader((ROOT/'docking/pose_metrics.csv').open()))
    teal='#176e76';copper='#cf672f';ink='#233b47';muted='#617681'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.edgecolor':'#a4b5bc','axes.labelcolor':ink,
                         'xtick.color':muted,'ytick.color':muted,
                         'svg.fonttype':'none','savefig.facecolor':'white'})
    fig,ax=plt.subplots(1,2,figsize=(14,6.5),gridspec_kw={'width_ratios':[1,1.25]})
    fig.subplots_adjust(left=.07,right=.97,top=.76,bottom=.26,wspace=.30)
    fig.text(.07,.94,'4EY7 / REPEATABILITY AND POSE RANKING',color=teal,fontsize=11,weight='bold')
    fig.text(.07,.87,'Re-docking repeatability and pose comparison',fontsize=22,weight='bold',color=ink)
    y=np.array([r['rmsd_A'] for r in runs]);x=np.arange(len(runs))
    ax[0].plot(x,y,color='#aec7cf',lw=1.4,zorder=2)
    ax[0].scatter(x,y,c=[copper]+[teal]*4,s=90,edgecolors='white',linewidths=1.5,zorder=3)
    for i,r in enumerate(runs):ax[0].annotate(f"{r['rmsd_A']:.3f}",(i,r['rmsd_A']),xytext=(0,11),textcoords='offset points',ha='center',color=ink,fontsize=10)
    ax[0].axhline(s['rmsd_mean_A'],color='#879fa8',ls='--',lw=1)
    ax[0].set(xticks=x,xticklabels=[str(r['seed']) for r in runs],xlabel='Random seed',ylabel='Rank-1 RMSD to crystal (Å)',ylim=(.32,.41),xlim=(-.5,4.5))
    ax[0].set_title('A   Fixed inputs and search budget',loc='left',pad=18,color=ink,fontsize=12,weight='bold')
    ax[0].grid(axis='y',color='#e4ecef',lw=.8)
    ax[0].text(0,-.19,'RMSD axis: 0.32–0.41 Å. All five values are below 2 Å.\nOrange: original primary seed; teal: four additional seeds.',transform=ax[0].transAxes,fontsize=9,color=muted,va='top',linespacing=1.6)
    xx=np.array([float(p['symmetry_corrected_rmsd_A']) for p in poses]);yy=np.array([float(p['vina_score_kcal_mol']) for p in poses])
    ax[1].axvspan(0,2,color='#eef7f5',zorder=0)
    ax[1].axvline(2,color='#a98342',ls='--',lw=1)
    ax[1].scatter(xx,yy,c=[copper]+[teal]*(len(xx)-1),s=90,edgecolors='white',linewidths=1.2,zorder=3)
    for p,a,b in zip(poses,xx,yy):ax[1].annotate(p['rank'],(a,b),xytext=(7,7),textcoords='offset points',fontsize=10,color=ink)
    ax[1].set(xlim=(-.15,11.3),ylim=(-12.6,-9.3),xlabel='Symmetry-corrected RMSD to crystal (Å)',ylabel='Vina score (kcal/mol)')
    ax[1].set_title(f'B   All {len(poses)} candidates of the primary run',loc='left',pad=18,color=ink,fontsize=12,weight='bold')
    ax[1].grid(axis='y',color='#e4ecef',lw=.8)
    ax[1].text(0,-.19,'Labels are Vina ranks. The dashed line marks 2 Å.\nCandidate 2: score -11.521 kcal/mol; RMSD 8.887 Å.',transform=ax[1].transAxes,fontsize=9,color=muted,va='top',linespacing=1.6)
    fig.text(.07,.035,f"Rank-1 RMSD: {s['rmsd_mean_A']:.3f} ± {s['rmsd_sample_sd_A']:.3f} Å (sample SD), n = 5.  Primary seed 2027: {runs[0]['rmsd_A']:.3f} Å.",fontsize=11,color=ink)
    for ext in ['png','svg']:fig.savefig(ROOT/'figures'/f'04_validation.{ext}',dpi=300)
    plt.close(fig)
    (ROOT/'figures/04_validation.caption.md').write_text(
        '# Supplementary figure\n\nFive pre-specified seeds (2027–2031) use identical prepared receptor and ligand files, the same 24 Å search box and exhaustiveness 32. '
        f"All five rank-1 poses have RMSD below 2 Å, with a mean of {s['rmsd_mean_A']:.3f} Å and sample SD {s['rmsd_sample_sd_A']:.3f} Å. "
        'Panel A magnifies the RMSD axis and connects seed results only as a visual guide, not a time trend. Panel B reports every candidate of the original 2027 run. '
        'No seed or candidate was excluded, and the original primary experiment was not replaced. The repeats concern sampling variation for this single prepared complex.\n')
    print('Rendered supplementary validation figure from five complete seeds.')


if __name__=='__main__':plot()
