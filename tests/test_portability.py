"""Regression tests for relocation, input isolation and shared configuration."""
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from p2d_config import ROOT
from validate_inputs import validate_inputs

def run(code, root):
    env = dict(os.environ, PYTHONPATH=str(root / 'scripts'))
    return subprocess.run([sys.executable, '-c', code], cwd='/', env=env, text=True, capture_output=True)

with tempfile.TemporaryDirectory(prefix='p2d relocation with spaces ') as td:
    root = Path(td)
    shutil.copytree(ROOT / 'scripts', root / 'scripts')
    shutil.copytree(ROOT / 'config', root / 'config', ignore=shutil.ignore_patterns('local.yaml'))
    (root / 'config/local.yaml').write_text('heavy_root: custom dynamics\nexecutables:\n  gmx: /missing/custom-gmx\nambertools_root: amber\n')
    proc = run("from p2d_config import *; import json; c=load_config('dynamics.yaml'); print(json.dumps([str(ROOT),str(HEAVY),c['production']['gmx_executable'],c['parameterization']['ambertools_root']]))", root)
    assert proc.returncode == 0, proc.stderr
    result = json.loads(proc.stdout)
    assert result == [str(root), str(root/'custom dynamics'), '/missing/custom-gmx', str(root/'amber')]
    for folder in ['receptors','ligands']:
        shutil.copytree(ROOT/'tests/fixtures'/folder, root/'input'/folder)
    validate_inputs(root)
    ligand = root/'input/ligands/test_ligand.sdf'
    shutil.copy2(ligand, ligand.with_name('second_ligand.sdf'))
    validate_inputs(root)
    for script in ['01_init_project.py','02_normalize_inputs.py']:
        proc = subprocess.run([sys.executable,str(root/'scripts'/script)],capture_output=True,text=True)
        assert proc.returncode == 0, proc.stderr
    # A deterministic job matrix must enumerate both ligands for one pocket.
    pockets = root/'work/pockets/test_receptor'; pockets.mkdir(parents=True)
    (pockets/'pockets.tsv').write_text('pocket_id\tcenter_x\tcenter_y\tcenter_z\nP0001\t0\t0\t0\n')
    proc = subprocess.run([sys.executable,str(root/'scripts/04_build_job_matrix.py')],capture_output=True,text=True)
    assert proc.returncode == 0, proc.stderr
    import csv
    jobs = list(csv.DictReader((root/'work/jobs/job_matrix.tsv').open(),delimiter='\t'))
    assert len(jobs)==2 and len({j['ligand_id'] for j in jobs})==2, jobs
    (root/'input/receptors/bad.cif').write_text('data_bad')
    try: validate_inputs(root)
    except ValueError: pass
    else: raise AssertionError('mmCIF silently accepted')
    (root/'input/receptors/bad.cif').unlink()
    ligand.write_text(ligand.read_text()*2)
    try: validate_inputs(root)
    except ValueError: pass
    else: raise AssertionError('multi-record SDF silently accepted')
print('PASS_PORTABILITY_INPUTS_MULTILIGAND')
