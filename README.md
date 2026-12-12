# PocketToDynamics

Linux command-line workflow connecting structure-only ConCavity pocket mapping to
Vina screening, an explicit candidate gate, AmberTools/GROMACS MD, trajectory
analysis and checksummed archives. The optional conservation companion is separate
from M01–M21. This is a software integration workflow, not a validated affinity
predictor. See [revision evidence](docs/REVISION_VALIDATION.md) for tests actually run
and limitations. The MIT license covers this repository; external software and data
retain their own licenses.

## Install from a fresh clone (Linux x86-64)

Prerequisites for the host route: Linux x86-64, administrator access for system
packages, and an installed Conda client (see the official
[Miniconda installation instructions](https://www.anaconda.com/docs/getting-started/miniconda/install)).
The container route instead requires Docker. Neither route downloads user data
or runs the 100 ns production profile during installation.

```bash
sudo apt-get update
sudo apt-get install -y concavity autodock-vina openbabel git
git clone --branch revision/frontiers-2029481 https://github.com/BioinformaticaUDESC/PocketToDynamics.git
cd PocketToDynamics
git rev-parse HEAD
conda env create --prefix "$HOME/.conda/envs/pocket2dynamics" -f config/environment.yml
# Direct prefix avoids a missing-completion-script issue in GROMACS 2026.3 activation.
export PATH="$HOME/.conda/envs/pocket2dynamics/bin:$PATH"
export AMBERHOME="$HOME/.conda/envs/pocket2dynamics"
python scripts/setup.py
python scripts/05_engine_preflight.py
python scripts/10b_dynamics_preflight.py
```

ConCavity is distributed by Debian/Ubuntu as `concavity`; no unpublished local
binary is needed. See the [Debian package](https://packages.debian.org/trixie/concavity)
and [upstream source/README](https://compbio.cs.princeton.edu/concavity/).
On systems without that package, build the official source following its README,
then provide the resulting executable using `--tool concavity=/path/to/concavity`.
The tested installation scope is Linux; macOS/Windows native execution is not
validated. WSL2 is a possible Linux host, not a tested platform here.

The Conda environment installs Python and analysis dependencies plus AmberTools
25.3 and GROMACS 2026.3 (non-MPI build). The system packages provide ConCavity,
Vina and Open Babel. Meeko 0.8.0 and MDAnalysis 2.10.0 are pinned. These are version
constraints, not a complete immutable dependency lock; preserve the resolved
package inventory and platform from each run. GROMACS must provide `hbond-legacy`.
GNINA/Smina detection does not mean those execution backends are implemented;
the current runner executes Vina only.

Alternatively build the provided container:

```bash
docker build -t pockettodynamics:revision .
docker run --rm pockettodynamics:revision python scripts/10b_dynamics_preflight.py
```

The build runs regression checks, not a full MD validation. See the evidence report
before making any claim about the container fixture. For a persistent fixture:

```bash
docker run --name p2d-fixture pockettodynamics:revision bash -c \
  'python scripts/setup.py --fixture-dir /tmp/p2d-fixture && cd /tmp/p2d-fixture && bash scripts/run_pipeline.sh --profile fixture'
docker cp p2d-fixture:/tmp/p2d-fixture ./container-fixture
```

## Configure once

All machine-specific values are resolved by `scripts/p2d_config.py` from
`config/local.yaml`, which is ignored by Git. Defaults discover executables on
PATH and use `work/dynamics_artifacts` in the checkout for large files. Relative
paths are relative to the checkout, regardless of the current directory.

```bash
python scripts/setup.py --heavy-root /scratch/my-project/dynamics \
  --ambertools-root /opt/ambertools \
  --tool gmx=/opt/gromacs/bin/gmx --tool vina=/opt/vina/bin/vina
```

AmberTools must be a complete installation with `bin/antechamber`, `parmchk2`,
`tleap`, `ante-MMPBSA.py` and `MMPBSA.py`; preflight and execution use the same root.
Without an explicit root, AMBERHOME or the PATH location of tleap is used. Setup
preserves existing local settings; it never changes scientific thresholds.
Use `--tool NAME=PATH` for ConCavity, Vina, Open Babel or Meeko entry points.
Do not point different projects at the same heavy-output directory.

## Run the isolated 20 ps fixture

```bash
python scripts/setup.py --fixture-dir ../p2d-fixture
cd ../p2d-fixture
bash scripts/run_pipeline.sh --profile fixture
```

The destination must not exist and must be outside the source checkout. Setup
copies the working source revision into a fresh Git checkout and places only
`test_receptor.pdb` and `test_ligand.sdf` into its input directories. It verifies
SHA-256 against `tests/fixtures/input_sha256.json` and writes `fixture_inputs.json`.
The runner repeats the checks and rejects extra fixture input files. User inputs
are never overwritten. The fixture inherits tool locations but uses its own heavy
output directory. Keep its source hashes, dirty state and Git revision with logs.

The receptor is the two-chain 4AKE structure; the ligand is ethanol. Normal
screening rejects it. The explicit fixture introduces a controlled job at M10C,
without changing M09 criteria, then runs 20 ps NVT, 20 ps NPT and **20 ps production**
(two 10 ps segments). Expect 21 frames and 428 C-alpha RMSF entries. These are
software checks; no convergence, binding stability or biological activity follows.
100 ns is the default **configured** production duration, not the fixture duration
and not a completed simulation claim. Runtime and memory depend on hardware;
allow several GB of disk space and inspect the command logs for failures.

## Production and multiple ligands

Supply prepared PDB receptors and **one molecule per 3D SDF file**. PDBx/mmCIF and
CCD CIF must be converted and scientifically checked before use. M02 now rejects
unsupported formats early instead of silently allowing them to disappear in M03
or fail at M10C. SMILES, MOL2 and ligand PDB also require conversion to 3D SDF.
For example, Open Babel can convert `ligand.mol2` to `ligand.sdf` with
`obabel ligand.mol2 -O ligand.sdf`; add `--gen3d` only when generating coordinates
is intended. A chemical-component CIF is a chemical dictionary, not a ready-made
protein or ligand coordinate file. Verify bond orders, stereochemistry, formal
charge, protonation and 3D coordinates after conversion. Do not rename extensions.

```bash
mkdir -p input/receptors input/ligands
cp /path/to/receptor.pdb input/receptors/
cp /path/to/ligand_A.sdf /path/to/ligand_B.sdf input/ligands/
bash scripts/run_pipeline.sh --profile production
```

M04 enumerates each receptor × pocket × ligand combination as an independent
job. Different ligands are not combined in a single complex. Each SDF must have
one molecule and a unique, descriptive filename. Multi-record SDF files must first
be split. Review receptor chains, missing residues, nonstandard residues, waters,
cofactors and charge assumptions; default parameterization is not general support
for metals, covalent ligands or arbitrary cofactors. Start a fresh checkout for a
new input set to prevent unrelated previous job artifacts from being reused.

See the complete [parameter reference](docs/PARAMETERS.md) for meanings, units and constraints.

## Parameters and independent modules

Edit scientific YAMLs before a new run. Obsolete per-descriptor switches, backend fallback labels, version expectations and duplicate dynamics settings were removed because they did not control execution:

| File | Main controls | Units / defaults |
|---|---|---|
| config/config.yaml | pocket residue score, C-alpha clustering, minimum size | 0.10; 8 Å; 3 residues |
| config/screening.yaml | box dimensions; Vina sampling and seed | 20 Å each; exhaustiveness 8; 9 modes; seed 20261007 |
| config/ranking.yaml | ranking weights and hit definition | inspect exact YAML values |
| config/chemoinformatics.yaml | zero-heavy-atom rejection | fixed RDKit descriptor set; score/heavy atoms is not measured affinity |
| config/candidate_gate.yaml | rank, score, hit fraction and ligand-efficiency criteria | production promotion gate; never relax to make fixture pass |
| config/dynamics.yaml | force fields, solvent, minimization, equilibration, production and analysis | distances explicitly Å or nm; time ps; 100000 ps production; 20 ps fixture |
| config/local.yaml | executables, AmberTools root and heavy output location | local installation only |

M01 initializes folders; M02 normalizes supported inputs; M03 maps pockets from
structure alone; M04 builds the job matrix. M05A checks executables, M05B prepares
PDBQT through Meeko, and M05C runs Vina with provenance-aware reuse. M06 parses
scores; M07 ranks candidates; M08 computes descriptors; M09 applies the production
gate. M10A makes dynamics jobs, M10B checks MD tools, and M10C reconstructs selected
poses using SDF chemistry. M11 parameterizes; M12 solvates and minimizes; M13
performs NVT/NPT; M14 runs segmented production. M15 preprocesses trajectories;
M16 calculates structural metrics; M17 estimates MM/GBSA; M18 performs PCA; M19
transforms sampled occupancy; M20 calculates interactions; M21 builds the archive.
The canonical script/log mapping is `scripts/p2d_steps.py`.

Each script can be called independently, for example:

```bash
python scripts/03_map_pockets.py
python scripts/09_candidate_gate.py
python scripts/14_production_md.py --help
python scripts/16_analyze_trajectory.py --profile fixture
```

Independent execution requires the upstream manifests and artifacts. M11–M21
accept explicit manifest/output/log options (inspect `--help`). Early modules read
project directories and YAML settings. Stop after any module to inspect TSV/JSON,
then adjust scientific settings and rerun affected stages and dependents. Changing
settings is not a license to reuse old downstream artifacts. Changing simulation
engine requires adapting M11 topology conversion, M12–M15 simulation/checkpoint
and trajectory handling and associated tests; M01–M09 concepts and tabular outputs
are reusable. Nextflow, apo-MD/MDpocket and alternative pocket detectors are future
extensions, not implemented capabilities.

## Checks, recovery and results

```bash
python tests/test_core_regressions.py
python tests/test_pipeline_failures.py
python tests/test_portability.py
# Only after a successful full fixture:
python tests/test_m14_resume_integration.py
```

CI runs isolated regression tests. The other `test_m*.py` scripts are stage-specific
artifact QC and are run by the fixture launcher, not a standalone pytest suite.
PASS means the module's checks passed; SKIP means no eligible upstream work; FAIL
means an error. A production rejection is expected and must not be bypassed.
Logs are under `logs/audit_PROFILE_TIMESTAMP/`; machine-readable status is in
`manifest/audit_PROFILE.json`. MD artifacts are under the resolved heavy root.
Historical manuscript validation records are under `docs/validation/` and are
separate from newly generated run evidence.

After correcting a failure, resume at the failed module only if upstream inputs,
code and parameters are still appropriate:

```bash
bash scripts/run_pipeline.sh --profile fixture --resume-audit M15
```

Resume checks upstream log hashes and selected downstream artifact hashes;
review the audit's source hashes when code changes. M14 additionally verifies
segment/checkpoint provenance. Archived absolute manifests cannot simply be moved
and resumed: use a fresh run after relocation. M21's extracted archive verifier
checks contents independently of original paths. SHA-256 detects changes; it does
not establish scientific validity.

Distances are nm in trajectory metrics (Å in docking RMSD), time ps, surface area
nm², endpoint energies kcal/mol and occupancy-derived landscapes kJ/mol. MM/GBSA
omits entropy; the 20 ps fixture's three energetic frames and PCA bins are not
converged thermodynamic evidence. Conservation is a separate unweighted family
annotation, not an input to M03 or docking rank. See the manuscript and
`docs/validation/{adk,adk_multi,evolution}` for methods and archived evidence.

See [release instructions](docs/RELEASE_ZENODO.md) before tagging or archiving.
