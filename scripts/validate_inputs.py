"""Supported end-to-end input contract: PDB receptors and one-molecule SDF ligands."""
from pathlib import Path
from rdkit import Chem

def validate_inputs(root):
    for folder, extension in [('receptors', '.pdb'), ('ligands', '.sdf')]:
        directory = Path(root) / 'input' / folder
        files = [p for p in directory.rglob('*') if p.is_file() and not p.name.startswith('.')]
        if not files:
            raise ValueError(f'No inputs in {directory}')
        for path in files:
            if path.suffix.lower() != extension:
                raise ValueError(f'Unsupported end-to-end input {path.name}; convert to {extension} before running')
            if folder == 'ligands':
                molecules = list(Chem.SDMolSupplier(str(path), removeHs=False))
                if len(molecules) != 1 or molecules[0] is None:
                    raise ValueError(f'{path.name}: expected exactly one readable molecule per SDF file')
                if not molecules[0].GetNumConformers() or not molecules[0].GetConformer().Is3D():
                    raise ValueError(f'{path.name}: a 3D conformer is required')
            elif not any(line.startswith('ATOM  ') for line in path.read_text().splitlines()):
                raise ValueError(f'{path.name}: receptor PDB has no ATOM records')
