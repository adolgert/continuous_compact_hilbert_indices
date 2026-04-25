# Dockerfile --- reproducible build of the Hilbert-curve reference
# implementation and verification harness that accompanies
# "Gluing the Seam of a Hilbert Curve" (Dolgert).
#
# ---------------------------------------------------------------------------
# Build:
#   docker build -t hilbert-artifact .
#
# Run the tests:
#   docker run --rm -it hilbert-artifact make test
#
# Drop into a shell inside the built image:
#   docker run --rm -it hilbert-artifact
# ---------------------------------------------------------------------------
#
# Pinning strategy
#   - Each `apt-get install` and `pip install` line below has a "TODO: pin"
#     comment.  When the image reproduces cleanly, replace the loose
#     package names with `name=version` for apt and `name==version` for pip.
#   - `requirements.txt` currently uses `>=`; flip those to `==` to lock
#     Python deps.  The container will still build either way.

# --- Base image ------------------------------------------------------------
FROM ubuntu:24.04

LABEL org.opencontainers.image.title="Gluing the Seam of a Hilbert Curve --- artifact"
LABEL org.opencontainers.image.authors="Andrew Dolgert <adolgert@andrew.cmu.edu>"
LABEL org.opencontainers.image.licenses="MIT"
LABEL org.opencontainers.image.source="https://github.com/TODO/TODO"

ENV DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    USE_SYSTEM_PYTHON=1

# --- System toolchain ------------------------------------------------------
# TODO: pin versions with `apt-cache policy <pkg>` once the image builds.
# Ubuntu 24.04 ships gcc 13, HDF5 1.10.10, Python 3.12 at time of writing.
RUN apt-get update && apt-get install --no-install-recommends -y \
        build-essential \
        gcc \
        g++ \
        make \
        pkg-config \
        libhdf5-dev \
        hdf5-tools \
        libboost-dev \
        python3 \
        python3-pip \
        python3-venv \
        ca-certificates \
        git \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# --- Python dependencies ---------------------------------------------------
# Ubuntu 24.04 marks the system Python as externally-managed (PEP 668).
# Inside a throwaway container we accept that and install directly into the
# system site-packages, which keeps the runtime environment simple (no venv
# activation needed).
#
# TODO: pin versions by replacing `>=` with `==` in requirements.txt.
COPY requirements.txt /tmp/requirements.txt
RUN pip install --break-system-packages --no-cache-dir -r /tmp/requirements.txt \
 && rm /tmp/requirements.txt

# --- Project sources -------------------------------------------------------
WORKDIR /work
COPY . /work

# Build the C and C++ targets up front so `docker run make test` is fast.
# The root Makefile delegates to src/Makefile. `make clean` first guards
# against any stray host-side build artifacts that might survive .dockerignore.
RUN make clean && make all

# --- Default command -------------------------------------------------------
# Interactive shell in the work tree; reviewers can run `make test`,
# `make quicktest`, `make plots`, etc. from here.
CMD ["/bin/bash"]
