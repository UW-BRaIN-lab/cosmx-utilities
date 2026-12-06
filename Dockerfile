# Multi-stage Dockerfile for napari-cosmx-fork
# Builds two targets:
# 1. headless: CLI tools + AWS CLI for Fargate (stitch-images, read-targets)
# 2. gui: Full napari with Qt for desktop environments (Klone)

# =============================================================================
# Stage 1: Base - Common dependencies
# =============================================================================
FROM astral/uv:python3.10-bookworm AS base

WORKDIR /app

# Install minimal build dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    libpcre3-dev \
    build-essential \
    && rm -rf /var/lib/apt/lists/*

# Both images install from uv.lock into /app/.venv, without the dev group (pytest and
# the test tools). UV_NO_DEV stays set at runtime too, so the headless ENTRYPOINT's
# `uv run` checks the venv against the same group set and has nothing to install.
ENV UV_NO_DEV=1

# =============================================================================
# Stage 2: Headless - CLI tools only (NO Qt, NO napari GUI)
# =============================================================================
FROM base AS headless

# AWS CLI v2 for process-slide.py's `aws s3 sync`, from AWS's own installer. Debian's
# awscli package (2.9.19 in bookworm) predates 2.13, the first release that honours
# AWS_ENDPOINT_URL, so the worker could not be pointed at a local S3 such as the Floci
# container the tests run it against. The version is pinned so the build is reproducible,
# and Renovate bumps it (customManagers in renovate.json).
# renovate: datasource=github-tags depName=aws/aws-cli
ARG AWS_CLI_VERSION=2.43.3
# The installer is checked against the AWS CLI Team's PGP key. Key and fingerprint come
# from https://docs.aws.amazon.com/cli/latest/userguide/getting-started-install.html
# (the key expires 2027-07-01; replace the file from that page when AWS rotates it).
ARG AWS_CLI_KEY_FINGERPRINT=FB5DB77FD5C118B80511ADA8A6310ACC4672475C
COPY util/aws-cli-public-key.asc /tmp/aws-cli-public-key.asc
RUN set -eux; \
    apt-get update; \
    apt-get install -y --no-install-recommends ca-certificates curl gnupg unzip; \
    arch="$(uname -m)"; \
    case "$arch" in x86_64|aarch64) ;; *) echo "no AWS CLI installer for $arch" >&2; exit 1 ;; esac; \
    cd /tmp; \
    url="https://awscli.amazonaws.com/awscli-exe-linux-${arch}-${AWS_CLI_VERSION}.zip"; \
    curl -fsSL -o awscliv2.zip "$url"; \
    curl -fsSL -o awscliv2.sig "$url.sig"; \
    export GNUPGHOME="$(mktemp -d)"; \
    gpg --batch --import /tmp/aws-cli-public-key.asc; \
    gpg --batch --with-colons --fingerprint | grep -qx "fpr:::::::::${AWS_CLI_KEY_FINGERPRINT}:"; \
    # Pin the signer, not just the keyring: VALIDSIG names the key that made a good
    # signature. Status goes to a file, not a pipe, because sh has no pipefail.
    gpg --batch --status-fd 1 --verify awscliv2.sig awscliv2.zip > gpg-status; \
    grep -q "^\[GNUPG:\] VALIDSIG ${AWS_CLI_KEY_FINGERPRINT} " gpg-status; \
    unzip -q awscliv2.zip; \
    ./aws/install --bin-dir /usr/local/bin --install-dir /usr/local/aws-cli; \
    rm -rf "$GNUPGHOME" /tmp/aws /tmp/awscliv2.zip /tmp/awscliv2.sig /tmp/gpg-status /tmp/aws-cli-public-key.asc; \
    rm -rf /var/lib/apt/lists/*; \
    aws --version

# Dependencies first, from the lock files alone, so this slow layer is rebuilt only when
# pyproject.toml or uv.lock change. Then the fork's source, a small layer that a code
# change rebuilds on its own. No [gui] extra means no napari and no Qt.
COPY pyproject.toml uv.lock ./
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --frozen --no-install-workspace
COPY napari-cosmx-fork/ ./napari-cosmx-fork/
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --frozen

# Copy wrapper scripts for Fargate orchestration
COPY scripts/ /app/scripts/
RUN chmod +x /app/scripts/*.sh

# Set default entrypoint
ENTRYPOINT ["uv", "run"]
CMD ["stitch-images", "--help"]

# =============================================================================
# Stage 3: GUI - Full napari with Qt support (for Klone)
# =============================================================================
FROM base AS gui

# Install X11 and OpenGL libraries for GUI support
# PyQt6 bundles Qt6 in the wheel, so no Qt dev tools needed
RUN apt-get update && apt-get install -y --no-install-recommends \
    # OpenGL libraries
    libgl1-mesa-glx \
    libgl1-mesa-dev \
    libglib2.0-0 \
    # X11 and xcb libraries (required for Qt on Linux)
    libxkbcommon-x11-0 \
    libxcb-icccm4 \
    libxcb-image0 \
    libxcb-keysyms1 \
    libxcb-randr0 \
    libxcb-render-util0 \
    libxcb-xinerama0 \
    libxcb-xfixes0 \
    libxcb-shape0 \
    libxcb-cursor0 \
    libx11-xcb1 \
    libxrender1 \
    libxi6 \
    libsm6 \
    libice6 \
    # Font libraries
    libfontconfig1 \
    libfreetype6 \
    # DBus (needed by Qt6)
    libdbus-1-3 \
    && rm -rf /var/lib/apt/lists/*

# Python dependencies including napari and Qt (the [gui] extra), installed once, into
# /app/.venv, from the lock. Dependencies first and the fork's source last, as in headless.
COPY pyproject.toml uv.lock ./
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --frozen --extra gui --no-install-workspace
COPY napari-cosmx-fork/ ./napari-cosmx-fork/
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --frozen --extra gui

# Configure for GUI operation (can be overridden at runtime)
ENV QT_QPA_PLATFORM=xcb
ENV MPLBACKEND=QtAgg

# The venv's napari, run directly rather than through `uv run`, so nothing re-syncs at start
ENV PATH="/app/.venv/bin:$PATH"
ENTRYPOINT ["napari"]
CMD []
