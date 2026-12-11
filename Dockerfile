FROM mambaorg/micromamba:2.3.2
USER root
RUN apt-get update && apt-get install -y --no-install-recommends concavity autodock-vina openbabel git ca-certificates && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER
COPY --chown=$MAMBA_USER:$MAMBA_USER config/environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
WORKDIR /workspace/PocketToDynamics
COPY --chown=$MAMBA_USER:$MAMBA_USER . .
# GROMACS 2026.3 package activation references absent completion scripts.
# Use the installed prefix directly; scientific executables remain unchanged.
ENV MAMBA_SKIP_ACTIVATE=1
ENV PATH=/opt/conda/bin:$PATH
ENV AMBERHOME=/opt/conda
RUN python scripts/setup.py && python tests/test_core_regressions.py && python tests/test_pipeline_failures.py && python tests/test_portability.py
CMD ["python", "scripts/setup.py", "--help"]
