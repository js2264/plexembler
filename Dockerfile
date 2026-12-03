# The image of plexembler (CONVENTIONS.md § 15), which release.yml
# builds from the released wheel (dist/*.whl): it holds what PyPI holds, and
# the programs pip cannot install. Dependabot updates the base.
ARG BASE=ghcr.io/mamba-org/micromamba:2.10.0
FROM ${BASE}

# samtools: the pipeline's steps stream alignments into plexembler's commands
# (`samtools view | plexembler split -`, docs/plan.md, T1). procps: ps, which
# Nextflow runs in every step's container to measure it. numpy, scipy and
# HMMER: Codetta's (below), HMMER 3.4 for both platforms (bioconda has 3.3.2,
# Codetta's own, for amd64 alone).
RUN micromamba install -y -n base -c conda-forge -c bioconda python=3.14 pip procps-ng samtools=1.22.1 \
        numpy=2.5 scipy=1.18 hmmer=3.4 \
    && micromamba clean --all --yes

# Codetta (Shulgina and Eddy 2021), which infers a genome's genetic code
# (docs/plan.md, M4): no package of its own, so its source at v2.0's commit,
# run by the image's Python. It runs HMMER's programs from beside itself
# (hmmer-3.3.2/bin), which is the environment's. numpy 2 dropped the dtype
# 'a1' it reads alignments with: 'S1', the same type.
ARG CODETTA_COMMIT=b3152cb6f482a5f9541b5d396a334f224d80969a
ADD --chown=$MAMBA_USER:$MAMBA_USER https://github.com/kshulgina/codetta.git#${CODETTA_COMMIT} /opt/codetta
ENV CODETTA_HOME=/opt/codetta CODETTA_VERSION=2.0
RUN rm -f /opt/codetta/hmmer.tar.gz \
    && sed -i "s/dtype='a1'/dtype='S1'/" /opt/codetta/helper_functions.py \
    && ! grep -q "dtype='a1'" /opt/codetta/helper_functions.py \
    && mkdir -p /opt/codetta/hmmer-3.3.2 \
    && ln -s /opt/conda/bin /opt/codetta/hmmer-3.3.2/bin \
    && printf '#!/bin/sh\nexec /opt/conda/bin/python /opt/codetta/codetta.py "$@"\n' > /opt/conda/bin/codetta \
    && chmod +x /opt/conda/bin/codetta

COPY --chown=$MAMBA_USER:$MAMBA_USER dist/*.whl /tmp/dist/
RUN micromamba run -n base pip install --no-cache-dir /tmp/dist/*.whl \
    && rm -rf /tmp/dist

# The environment on PATH without the entrypoint too: Nextflow runs a step's
# script with bash, and Apptainer and Singularity skip the entrypoint.
ENV PATH=/opt/conda/bin:$PATH

WORKDIR /home/mambauser
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh"]
