"""A pre-specified five-seed repeat of the same 4EY7 re-docking settings.

Seed 2027 is the original primary experiment. Four additional seeds are run with
the same prepared receptor, ligand, box and search budget. No result replaces
the primary experiment and no failed seed is dropped.
"""
from pathlib import Path
import argparse, csv, hashlib, io, json, shutil, subprocess, sys, time
import numpy as np
import analyze

ROOT = Path(__file__).resolve().parent.parent
PRIMARY = ROOT / 'docking'
OUT = ROOT / 'robustness'
SEEDS = [2027, 2028, 2029, 2030, 2031]
INPUTS = ['receptor.pdbqt', 'ligand.pdbqt', 'ligand_crystal.sdf',
          'ligand_crystal.pdb', 'preparation.json']


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(rerun=False):
    OUT.mkdir(exist_ok=True)
    hashes = {n: sha(PRIMARY/n) for n in INPUTS}
    protocol = dict(seeds=SEEDS, primary_seed=2027, original_primary_reused=True,
                    fixed_parameters=dict(box_A=[24, 24, 24], exhaustiveness=32,
                                          num_modes=9, energy_range=3, cpu=2),
                    input_sha256=hashes,
                    metric='rank-1 heavy-atom RMSD, graph symmetry corrected, without fitting',
                    stopping_rule='Report all five pre-specified seeds; do not select a replacement primary pose.')
    protocol_path = OUT/'protocol.json'
    if protocol_path.exists() and not rerun:
        assert json.loads(protocol_path.read_text()) == protocol, 'Inputs/protocol changed; use --rerun to replace all generated repeat results together.'
    else:
        protocol_path.write_text(json.dumps(protocol, indent=2)+'\n')
    rows = []
    for seed in SEEDS:
        if seed == 2027:
            directory = PRIMARY
            elapsed = None
        else:
            directory = OUT/f'seed_{seed}'
            directory.mkdir(exist_ok=True)
            for n in INPUTS:
                if (directory/n).exists() and not rerun:
                    assert sha(directory/n) == hashes[n], n
                else:
                    shutil.copy2(PRIMARY/n, directory/n)
            relative = directory.relative_to(ROOT).as_posix()
            config = (PRIMARY/'vina_config.txt').read_text()
            config = config.replace('docking/', relative+'/').replace('seed = 2027', f'seed = {seed}')
            config_path = directory/'vina_config.txt'
            if config_path.exists() and not rerun:
                assert config_path.read_text() == config
            else:
                config_path.write_text(config)
            elapsed = None
            if rerun or not (directory/'poses.pdbqt').exists() or not (directory/'run.json').exists():
                executable = Path(sys.executable).parent/'vina'
                print(f'Running fixed seed {seed}', flush=True)
                start = time.monotonic()
                (directory/'run.json').unlink(missing_ok=True)
                with (directory/'vina.log').open('w') as log:
                    subprocess.run([str(executable), '--config', str(config_path.relative_to(ROOT))],
                                   cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
                elapsed = time.monotonic()-start
                (directory/'run.json').write_text(json.dumps(dict(seed=seed,elapsed_seconds=elapsed),indent=2)+'\n')
            else:
                elapsed = json.loads((directory/'run.json').read_text())['elapsed_seconds']
            analyze.DOCK = directory
            analyze.analyze()
        result = json.loads((directory/'results.json').read_text())
        for name, expected in result['artifact_sha256'].items():
            assert sha(directory/name) == expected
        m = result['primary_metrics']
        row = dict(seed=seed, vina_score_kcal_mol=m['vina_score_kcal_mol'],
                   rmsd_A=m['symmetry_corrected_rmsd_A'],
                   success_below_2A=m['symmetry_corrected_rmsd_A'] < 2,
                   pose_count=len(result['poses']),
                   elapsed_seconds=elapsed,
                   results_path=str((directory/'results.json').relative_to(ROOT)))
        rows.append(row)
        print(json.dumps(row), flush=True)
    values=np.array([r['rmsd_A'] for r in rows])
    scores=np.array([r['vina_score_kcal_mol'] for r in rows])
    summary=dict(protocol=protocol, runs=rows,
                 statistics=dict(n=len(rows), successes=sum(r['success_below_2A'] for r in rows),
                                 rmsd_mean_A=float(values.mean()), rmsd_median_A=float(np.median(values)),
                                 rmsd_sample_sd_A=float(values.std(ddof=1)),
                                 rmsd_min_A=float(values.min()), rmsd_max_A=float(values.max()),
                                 score_min_kcal_mol=float(scores.min()), score_max_kcal_mol=float(scores.max())),
                 scope='Sampling variability for one prepared holo receptor and one ligand. This is not cross-target validation or an estimate of future-task success.')
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    s=io.StringIO();writer=csv.DictWriter(s,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (OUT/'seed_metrics.csv').write_text(s.getvalue())
    print(json.dumps(summary['statistics'],indent=2),flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--rerun',action='store_true',help='Replace generated repeat results using the current prepared inputs; keep the primary run unchanged.')
    run(parser.parse_args().rerun)
