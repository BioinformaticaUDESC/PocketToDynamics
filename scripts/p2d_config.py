"""Resolve installation paths once; scientific settings remain in their YAML files.

Relative paths are relative to the checkout, never the caller's working directory.
config/local.yaml (ignored by Git) is the only machine-specific configuration.
"""
from pathlib import Path
import os
import shutil
import yaml

ROOT = Path(__file__).resolve().parents[1]

def local_config():
    path = ROOT / 'config/local.yaml'
    return yaml.safe_load(path.read_text()) or {} if path.exists() else {}

def absolute(value):
    path = Path(os.path.expandvars(str(value))).expanduser()
    return path.resolve() if path.is_absolute() else (ROOT / path).resolve()

HEAVY = absolute(local_config().get('heavy_root', 'work/dynamics_artifacts'))

def amber_root():
    configured = local_config().get('ambertools_root') or os.environ.get('AMBERHOME')
    if configured:
        return absolute(configured)
    found = shutil.which('tleap')
    return Path(found).resolve().parent.parent if found else Path(os.sys.prefix)

def executable(name):
    amber_names = {'antechamber', 'parmchk2', 'tleap', 'MMPBSA.py', 'ante-MMPBSA.py'}
    configured = None if name in amber_names else local_config().get('executables', {}).get(name)
    if configured:
        value = str(absolute(configured)) if '/' in str(configured) else str(configured)
    elif name in {'antechamber', 'parmchk2', 'tleap', 'MMPBSA.py', 'ante-MMPBSA.py'}:
        value = str(amber_root() / 'bin' / name)
    else:
        value = name
    return shutil.which(value) or value

def load_config(name):
    path = Path(name)
    path = path if path.is_absolute() else ROOT / 'config' / path
    name = path.name
    cfg = yaml.safe_load(path.read_text()) or {}
    if name == 'screening.yaml':
        for engine, settings in cfg['engines'].items():
            settings['executable'] = executable(engine)
        cfg['preparation']['openbabel']['executable'] = executable('obabel')
    if name == 'dynamics.yaml':
        stages = {'parameterization':'parameterized', 'energy_minimization':'minimized',
                  'equilibration':'equilibrated', 'production':'production',
                  'trajectory_preprocessing':'preprocessed'}
        for section, folder in stages.items():
            cfg[section]['heavy_output_root'] = str(HEAVY / folder)
            if section != 'parameterization':
                cfg[section]['gmx_executable'] = executable('gmx')
        cfg['parameterization']['ambertools_root'] = str(amber_root())
        cfg['energetics'].update(amber_root=str(amber_root()),
            minimized_root=str(HEAVY / 'minimized'),
            minimized_fixture_root=str(HEAVY / 'minimized_fixture'))
    return cfg
