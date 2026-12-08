ARG MINIFORGE_VERSION=26.9.4-2
FROM condaforge/miniforge3:${MINIFORGE_VERSION}
LABEL org.opencontainers.image.authors="kananen.13@osu.edu"

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

# Keep dependency installation cached when only the package source changes.
COPY docker/environment.yml /tmp/phylogenize-environment.yml
RUN conda config --system --set channel_priority strict \
    && mamba env create --yes --file /tmp/phylogenize-environment.yml \
    && conda clean --all --yes

COPY docker/install-r-dependencies.R /tmp/install-r-dependencies.R
RUN conda run --no-capture-output -n phylogenize Rscript /tmp/install-r-dependencies.R

# Build the checkout, including local changes, instead of a remote release.
COPY package/phylogenize /opt/phylogenize-src
COPY docker/check-image.R /opt/phylogenize/check-image.R
RUN conda run --no-capture-output -n phylogenize R CMD INSTALL /opt/phylogenize-src \
    && ln -s /opt/conda/envs/phylogenize/bin/appspam /usr/local/bin/appspam \
    && conda run --no-capture-output -n phylogenize Rscript /opt/phylogenize/check-image.R

ENV XDG_CACHE_HOME=/tmp/phylogenize-cache
WORKDIR /work
ENTRYPOINT ["tini", "--", "conda", "run", "--no-capture-output", "-n", "phylogenize"]
CMD ["/bin/bash"]
