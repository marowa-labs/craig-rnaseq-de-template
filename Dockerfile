# Reproducible runtime for the airway differential-expression template.
# Build from the repository root:
#   docker build -t craig-rnaseq-de-template .
#   docker run --rm -v "$PWD/docs:/workspace/docs" craig-rnaseq-de-template

FROM bioconductor/bioconductor_docker:RELEASE_3_24

ARG QUARTO_VERSION=1.11.9

RUN apt-get update \
    && apt-get install -y --no-install-recommends curl ca-certificates \
    && curl -fsSL -o /tmp/quarto.deb \
        "https://github.com/quarto-dev/quarto-cli/releases/download/v${QUARTO_VERSION}/quarto-${QUARTO_VERSION}-linux-amd64.deb" \
    && apt-get install -y /tmp/quarto.deb \
    && rm -f /tmp/quarto.deb \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /workspace

# Restore packages from the lockfile before copying the rest of the project,
# so dependency layers stay cached when only analysis scripts change.
COPY renv.lock /workspace/renv.lock
COPY .Rprofile /workspace/.Rprofile
COPY renv/activate.R /workspace/renv/activate.R
COPY renv/settings.json /workspace/renv/settings.json

RUN R -e "install.packages('renv', repos = 'https://cloud.r-project.org')" \
    && R -e "renv::restore(prompt = FALSE)"

COPY . /workspace

CMD ["make", "all"]
