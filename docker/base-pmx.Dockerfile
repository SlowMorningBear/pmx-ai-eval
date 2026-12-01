# Reproducible Pharmacometrics Sandbox Image for pmx-ai-eval
# Contains R 4.4 (nlmixr2, rxode2, mrgsolve, PKNCA, vpc) + Python 3.11 + pmx-eval harness deps
FROM rocker/r-ver:4.4.1

LABEL org.opencontainers.image.title="pmx-ai-eval-sandbox"
LABEL org.opencontainers.image.description="Isolated R + Python pharmacometrics runtime for agent-agnostic AI evaluation"
LABEL org.opencontainers.image.licenses="Apache-2.0"

ENV DEBIAN_FRONTEND=noninteractive
ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1

RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 python3-pip python3-venv \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libfontconfig1-dev libharfbuzz-dev libfribidi-dev \
    libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
    cmake git ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Install core open-source pharmacometrics R packages
RUN Rscript -e "options(repos = c(CRAN = 'https://cloud.r-project.org')); \
    install.packages(c('renv', 'dplyr', 'tidyr', 'readr', 'jsonlite', 'ggplot2', \
                       'mrgsolve', 'rxode2', 'nlmixr2', 'nlmixr2data', 'PKNCA', 'vpc'), \
                     Ncpus = parallel::detectCores())"

# Install Python scientific & harness dependencies
RUN pip3 install --no-cache-dir --break-system-packages \
    numpy scipy pandas pyyaml jsonschema

WORKDIR /workspace
CMD ["/bin/bash"]
