#!/usr/bin/env bash
### Install R and the system libraries needed by the experiments on a fresh
### Ubuntu 24.04 machine. Needs sudo.
### Usage: bash inst/code/setup-ubuntu.sh
### R packages are installed separately with inst/code/install-packages.R and
### the Python environment for LPCMCI with inst/code/setup-python.sh.

set -euo pipefail
export DEBIAN_FRONTEND=noninteractive

# R from the CRAN Ubuntu repository (current R 4.x release).
sudo apt-get update -qq
sudo apt-get install -y -qq --no-install-recommends \
  software-properties-common dirmngr wget ca-certificates gnupg
wget -qO- https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc |
  sudo tee /etc/apt/trusted.gpg.d/cran_ubuntu_key.asc > /dev/null
echo "deb https://cloud.r-project.org/bin/linux/ubuntu noble-cran40/" |
  sudo tee /etc/apt/sources.list.d/cran.list
sudo apt-get update -qq

# Build tools and libraries required by the R packages. OpenBLAS is needed by
# the binary 'float' package (a MatrixExtra dependency); libgit2 by 'gert'.
sudo apt-get install -y -qq --no-install-recommends \
  r-base r-base-dev build-essential gfortran \
  libcurl4-openssl-dev libssl-dev libxml2-dev libglpk-dev libgmp-dev \
  libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev \
  libpng-dev libtiff5-dev libjpeg-dev libopenblas0-pthread libgit2-1.7

# Python for the LPCMCI competitor (environment: setup-python.sh).
sudo apt-get install -y -qq --no-install-recommends python3 python3-venv python3-dev

R --version | head -1
