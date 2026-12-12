# Revision validation — Frontiers 2029481

Repository baseline: `30b60ea2b4ec0b73b33253a90bf477c3ee735de0`. Revision branch: `revision/frontiers-2029481`. Main was not overwritten.

## Executed checks

| Check | Observed result |
|---|---|
| Clean container, complete 20 ps fixture | PASS; {'PASS': 24, 'SKIP': 1}; summed module runtime 669.686 s |
| Clean container, ordinary production profile | PASS; {'PASS': 12, 'SKIP': 13}; summed module runtime 9.87 s; ethanol not promoted |
| Core regression suite | PASS |
| Deliberate-failure regression suite | PASS (expected failure messages are assertions) |
| Portability and input contract | PASS; alternate working directory, path with spaces, two separate ligand SDFs, invalid formats rejected |
| Real local checkpoint resume | PASS; completed segments skipped and interrupted segment resumed from checkpoint |
| Earlier local fixture | PASS; 24 PASS / 1 SKIP; 669.69 summed module seconds |
| Earlier local production | PASS; 12 PASS / 13 SKIP |
| GitHub Actions at tested scientific source | SUCCESS: https://github.com/BioinformaticaUDESC/PocketToDynamics/actions/runs/48865718839 |

Clean execution used scientific source commit `24fc5853c4eb24285fdd0b66415f53b8097a5534`. The image also contained uncommitted manuscript/document changes. `container-source-identity.json` and the audit source hashes identify the actual files; subsequent manuscript-builder edits do not alter the scientific pipeline, configuration or tests. The earlier local run was a working-tree revision and is not presented as execution of the final commit. Final documentation changes and their commit are identified in the delivery package.

## Commands and environment

```sh
docker build -t pockettodynamics:revision .
docker run --name p2d-revision-final pockettodynamics:revision bash -c 'python scripts/setup.py --fixture-dir /tmp/p2d-fixture && cd /tmp/p2d-fixture && bash scripts/run_pipeline.sh --profile fixture'
docker run --name p2d-production-final pockettodynamics:revision bash -c 'python scripts/setup.py --fixture-dir /tmp/p2d-production && cd /tmp/p2d-production && bash scripts/run_pipeline.sh --profile production'
```

Image ID: `sha256:ab0f1a3a9618c10a581c3a8df4b4a381e990a3f1d05303c1270b1112c98ca3a3`. No host scientific environment was mounted. Resolved environment includes AmberTools 25.3, GROMACS 2026.3, Vina 1.2.7, ConCavity 0.1, Open Babel 3.1.1, Meeko 0.8 and MDAnalysis 2.10. Full package versions are retained. Host: Intel Xeon E5-2696 v4, 88 logical CPUs and approximately 94 GiB RAM. These are observed executions on one host, not a hardware benchmark or independent-laboratory replication. Module runtimes exclude image construction, preparation and earlier failed attempts.

## Failures and corrections retained

The first local fixture exposed ConCavity's handling of long absolute input paths; invocation now uses staged basenames. The first container build exposed GROMACS activation references to missing completion scripts; the image uses explicit environment paths and skips activation hooks. Regression checks and the complete clean fixture were rerun after these fixes. An intermediate container fixture was deliberately stopped after removal of unused configuration labels so that the final configuration could be tested. The earlier logs remain in the private technical evidence archive; they are not counted as successful full runs.

## Scope and remaining limits

The fixture executes 20 ps of production MD (with separate equilibration), bypassing candidate promotion only through the explicit fixture branch at M10C. The ordinary production gate remains active. Configured 100 ns production was not executed. This does not establish convergence, affinity, biological efficacy, broad target coverage, Windows support or independent reproducibility. Historical ADP and Ap5A studies were not rerun in this revision; the comparison figure was regenerated from archived pilot data. Evolutionary analysis is a separate validation component. Dependency builds are not bitwise locked; resolved package lists and hashes document the tested environment. No Zenodo release or DOI was created.

The revised manuscript has 9 numbered figures, 7 numbered tables and 32 references. All 36 rendered manuscript pages and the 6-page response / 1-page reconsideration letter were visually inspected. Author order, affiliations, corresponding-author details and historical AI disclosure require author confirmation before submission. The new AI-assisted revision is disclosed. Reviewer correspondence is excluded from the public repository.
