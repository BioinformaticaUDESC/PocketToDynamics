#!/usr/bin/env python3
"""Create local machine settings or an isolated, hash-checked fixture checkout."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from p2d_config import ROOT, local_config
import yaml

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def prepare_fixture(destination):
    destination = destination.expanduser().resolve()
    if destination.exists():
        raise ValueError('Destination must not exist; existing inputs/results are never replaced')
    if destination == ROOT or ROOT in destination.parents:
        raise ValueError('Use a sibling directory outside the source checkout')
    subprocess.run(['git', 'clone', '--no-hardlinks', str(ROOT), str(destination)], check=True)
    # Include the working revision, not just the last commit; exclude local settings.
    for folder in ('scripts', 'config', 'tests', 'docs'):
        shutil.copytree(ROOT / folder, destination / folder, dirs_exist_ok=True,
                        ignore=shutil.ignore_patterns('__pycache__', 'local.yaml'))
    settings = local_config()
    settings['heavy_root'] = 'work/dynamics_artifacts'
    (destination / 'config/local.yaml').write_text(yaml.safe_dump(settings))
    inventory = {}
    for folder, name in [('receptors','test_receptor.pdb'), ('ligands','test_ligand.sdf')]:
        src = ROOT / 'tests/fixtures' / folder / name
        expected = json.loads((ROOT/'tests/fixtures/input_sha256.json').read_text())[folder+'/'+name]
        if digest(src) != expected: raise ValueError('Committed fixture checksum mismatch')
        dst = destination / 'input' / folder / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        if digest(src) != digest(dst):
            raise ValueError('Fixture copy hash mismatch')
        inventory[str(dst.relative_to(destination))] = digest(dst)
    (destination / 'fixture_inputs.json').write_text(json.dumps(inventory, indent=2)+'\n')
    print(f'Fixture ready: {destination}\nRun: cd "{destination}" && bash scripts/run_pipeline.sh --profile fixture')

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fixture-dir', type=Path)
    p.add_argument('--heavy-root')
    p.add_argument('--ambertools-root')
    p.add_argument('--tool', action='append', default=[], metavar='NAME=EXECUTABLE')
    a = p.parse_args()
    if a.fixture_dir:
        if a.heavy_root or a.ambertools_root or a.tool:
            p.error('Configure the source first, then create the fixture')
        prepare_fixture(a.fixture_dir)
        return
    config = local_config()
    if a.heavy_root: config['heavy_root'] = a.heavy_root
    if a.ambertools_root: config['ambertools_root'] = a.ambertools_root
    for entry in a.tool:
        name, separator, value = entry.partition('=')
        if not separator or not name or not value: p.error('--tool requires NAME=EXECUTABLE')
        if name in {'antechamber','parmchk2','tleap','MMPBSA.py','ante-MMPBSA.py'}:
            p.error('Use --ambertools-root for the complete AmberTools installation')
        config.setdefault('executables', {})[name] = value
    config.setdefault('heavy_root', 'work/dynamics_artifacts')
    (ROOT / 'config/local.yaml').write_text(yaml.safe_dump(config, sort_keys=True))
    print('Saved config/local.yaml; scientific YAML settings and production gate unchanged.')

if __name__ == '__main__': main()
