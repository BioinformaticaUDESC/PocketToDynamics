# Parameter reference

Read this together with the README input contract. Defaults are in the committed
YAML files. Change settings before a new run; rerun affected stages and downstream
consumers. A setting being accepted does not establish that it is scientifically
appropriate. The fixture QC intentionally checks the published fixture geometry,
size and duration; use production for different systems. All paths below are
relative to the checkout unless configured as absolute in local.yaml.

## Machine settings (config/local.yaml)

| Setting | Meaning |
|---|---|
| heavy_root | Directory for large MD outputs; default work/dynamics_artifacts. Use a unique writable location per project. |
| ambertools_root | Complete AmberTools prefix. Overrides AMBERHOME and PATH discovery; used by preflight, parameterization and MM/GBSA. |
| executables.NAME | Executable name on PATH or explicit path. Use setup --tool for gmx, vina, concavity, obabel or Meeko entry points. AmberTools programs always use the common prefix. |

## Pocket mapping (config/config.yaml)

| Setting | Meaning and units |
|---|---|
| project.name, project.version | Descriptive metadata, not execution switches. |
| pockets.score_threshold | Dimensionless ConCavity residue-score threshold; default 0.10. |
| pockets.spatial_cutoff_angstrom | Positive C-alpha clustering distance in Å; default 8.0. |
| pockets.min_residues | Minimum residues per cluster; positive integer, default 3. |

M03 supplies structure only to ConCavity. Changing these heuristics changes pocket
membership and the downstream job matrix; conservation annotations are separate.

## Screening (config/screening.yaml)

| Setting | Meaning and units |
|---|---|
| screening.default_engine | Only vina is implemented by M05C. Detection of another program is not an execution backend. |
| engines.vina, preparation.openbabel | Empty containers populated by the shared executable resolver, not path overrides. |
| box.size_x, size_y, size_z | Positive docking-box dimensions in Å; default 20 per axis, centered on each mapped pocket. |
| vina.exhaustiveness | Positive integer search effort; default 8, greater values increase work. |
| vina.num_modes | Maximum poses returned, positive integer; default 9. |
| vina.energy_range | Maximum energy range of returned modes in kcal/mol; default 4. |
| vina.seed | Vina random seed; default 20261007. Identical seeds do not imply bitwise equality across builds/platforms. |
| execution.resume | Reuse an existing task only after its provenance/output checks; boolean, default true. |
| execution.overwrite | Rerun despite an existing result; boolean, default false. |

M05B uses Meeko. There is no automatic Open Babel fallback for PDBQT preparation.
Versions and executable hashes are recorded; an unused expected-version label has
been removed. No automatic retry-count switch is advertised.

## Ranking, descriptors and gate

| File / setting | Meaning and units |
|---|---|
| ranking.yaml: hit_threshold_kcal_mol | Score cutoff defining a docking hit; default −7.0 kcal/mol. A heuristic, not measured affinity. |
| ranking.yaml: integrated_rank.rank_best_weight, rank_mean_weight, rank_hit_fraction_weight, rank_robustness_weight | Relative weights for component ranks; default 1.0 each. Use finite nonnegative weights with at least one nonzero weight. No per-metric enable/disable switches. |
| chemoinformatics.yaml: qc.reject_zero_heavy_atoms | Reject molecules without heavy atoms; default true. All documented descriptors are always computed. |
| candidate_gate.yaml: criteria.max_integrated_rank | Maximum accepted integrated rank; default 20. |
| candidate_gate.yaml: criteria.max_best_score_kcal_mol | Best-score upper bound, default −7.0 kcal/mol. |
| candidate_gate.yaml: criteria.min_hit_fraction | Minimum fraction of poses meeting the hit definition, default 0.25 (range 0–1). |
| candidate_gate.yaml: criteria.min_docking_ligand_efficiency | Minimum −score/heavy-atom count, default 0.20 kcal/mol per heavy atom; not experimental ligand efficiency. |
| candidate_gate.yaml: logic.mode | all requires all criteria; any requires at least one. The published production gate uses all and is unchanged. |
| candidate_gate.yaml: output.promote_failed_candidates | Must remain false; true is rejected. |

## Dynamics (config/dynamics.yaml)

GROMACS is the implemented engine. M10A consumes the standard promoted-candidate
manifest and selects the best mode; an ignored generic engine/input/output section
has been removed. CLI manifest/output options on later modules are documented by
--help. The following groups contain the active scientific controls.

| Group / fields | Meaning and units |
|---|---|
| parameterization.protein_forcefield, ligand_forcefield | AmberTools leaprc names; ff19SB and gaff2 defaults. The selected force field must support the system. |
| parameterization.charge_method | Antechamber charge method; bcc default. |
| receptor_preparation.strip_crystallographic_waters, water_residue_names | Boolean removal of residues named HOH/WAT/SOL by default. Review required structural waters separately. |
| system_setup.water_model, water_box | TIP3P / TIP3PBOX defaults for solvent construction. |
| system_setup.box_shape, buffer_angstrom | octahedral default; buffer 12 Å. Shape must be supported by the solvation implementation. |
| system_setup.neutralize, positive_ion, negative_ion | Neutralize by default using Na+ and Cl−. This is not an explicit bulk salt-concentration setup. |
| energy_minimization.integrator, emtol_kj_mol_nm, emstep_nm, nsteps | steep; stopping force 1000 kJ/mol/nm; step 0.01 nm; at most 5000 steps. |
| energy_minimization.cutoff_scheme, nstlist | Verlet neighbor scheme; list update every 20 steps. |
| energy_minimization.rlist_nm, rcoulomb_nm, rvdw_nm, coulombtype | Neighbor/Coulomb/van der Waals cutoffs 1 nm, PME electrostatics. |
| energy_minimization.ntmpi, ntomp | MPI ranks and OpenMP threads for mdrun; defaults 1 and 8. |
| equilibration.temperature_k, pressure_bar, timestep_ps | 300 K, 1 bar, 0.002 ps. |
| equilibration.nvt.duration_ps, tau_t_ps | NVT duration 20 ps and thermostat time constant 0.1 ps. |
| equilibration.npt.duration_ps, tau_t_ps, tau_p_ps, compressibility_bar_inv | NPT 20 ps; temperature coupling 0.1 ps; pressure coupling 2 ps; compressibility 4.5e−5 bar−1. |
| equilibration.thermostat, barostat, constraints | V-rescale, C-rescale and h-bonds. Valid options depend on the installed GROMACS and protocol. |
| equilibration.nstxout_compressed, nstenergy, nstlog | Output intervals in integration steps; 500, 100, 100. |
| equilibration.ntmpi, ntomp | Parallel execution controls; 1 rank, 8 threads. |
| production.timestep_ps, total_duration_ps, segment_duration_ps | 0.002 ps step, 100000 ps (100 ns) configured duration, 10000 ps segments. No 100 ns completion is asserted. |
| production.temperature_k, pressure_bar, thermostat, barostat, tau_t_ps, tau_p_ps, compressibility_bar_inv, constraints | Same meanings as equilibration, with production-specific values. |
| production.nstxout_compressed, nstenergy, nstlog | Trajectory/energy/log output intervals in integration steps; 5000, 1000, 1000. |
| Checkpoint cadence | M14 uses the GROMACS default checkpoint interval and final checkpoint; the unused nstcheckpoint YAML keys were removed. |
| production.ntmpi, ntomp, resume | 1 rank, 8 threads; resume true, guarded by checkpoint and source-artifact provenance. |
| production_fixture.total_duration_ps, segment_duration_ps | Explicit fixture-only overrides: 20 ps total, two 10 ps segments. |
| production_fixture.nstxout_compressed, nstenergy, nstlog | Fixture-only intervals: 500, 100, 100. |
| trajectory_preprocessing.ligand_resnames | Residue names used to identify ligand atoms; defaults LIG and UNL. |
| trajectory_preprocessing.pbc_nojump | Enable no-jump PBC step; default true. |
| trajectory_preprocessing.center_group, fit_group, output_group | Protein_Ligand, Backbone, System. Full System output is required to preserve topology indexing. |
| analysis.contact_cutoff_nm | Contact distance threshold, default 0.45 nm. |
| energetics.igb, saltcon | Generalized Born model 5 and salt concentration 0.15 M in the endpoint calculation. |
| energetics.start_frame, interval, max_frames | First frame 1, stride 10, cap 100. Integers referring to available trajectory frames. |
| energetics.fixture_interval, fixture_max_frames | Fixture stride 10 and cap 3; no convergence claim. |
| pca.stride, max_frames | Frame stride 1 and cap 10000; PCA is descriptive, not a validated reaction coordinate. |
| landscape.bins, fixture_bins | Bins per axis: 30 normally, 5 for fixture. Unsampled bins remain unsampled, not interpolated evidence. |

Not all possible parameter combinations are validated. GROMACS and AmberTools
retain their own input checks. The workflow currently has no complete YAML schema
validator; review generated input files and fail logs before accepting results.
