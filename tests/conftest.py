"""Shared fixtures for the integration tests under tests/ (tests/s3 and tests/fargate).

The tests here run against Floci (https://github.com/floci-io/floci), a local AWS emulator,
started once per session with Testcontainers. They never reach real AWS or Kopah:

- ``isolated_aws_env`` (autouse) clears every ``AWS_*`` and ``KOPAH_*`` variable, hides
  ~/.aws, sets dummy credentials and a region, and points the generic ``AWS_ENDPOINT_URL``
  at a dead local port, so a client the test did not aim at Floci fails fast instead of
  calling AWS.
- ``floci`` refuses an endpoint that is not loopback or a private (bridge) address.

Without a reachable Docker or Podman daemon every test that uses ``floci`` is skipped with
"no container runtime". Set ``COSMX_REQUIRE_CONTAINERS=1`` (CI does) to fail instead.
"""

from __future__ import annotations

import importlib.util
import ipaddress
import os
import re
import socket
import sys
import uuid
from urllib.parse import urlparse

import boto3
import pytest
from botocore.client import Config

from cosmx_test_helpers import REPO_ROOT, list_keys

# renovate: datasource=docker depName=floci/floci
FLOCI_IMAGE = "floci/floci:2.6.0"

REQUIRE_CONTAINERS_ENV = "COSMX_REQUIRE_CONTAINERS"

# Dummy values matching Floci's defaults; Floci does not check signatures.
DUMMY_ACCESS_KEY = "test"
DUMMY_SECRET_KEY = "test"
DUMMY_REGION = "us-east-1"

# Port 9 (discard) on loopback: nothing listens, so a stray client fails at once, locally.
GUARD_ENDPOINT = "http://127.0.0.1:9"

_ENV_PREFIXES_TO_CLEAR = ("AWS_", "KOPAH_")


@pytest.fixture(autouse=True)
def isolated_aws_env(monkeypatch):
    """Strip the caller's AWS and Kopah settings, and set dummy ones, for every test here.

    Clears AWS_PROFILE, AWS_DEFAULT_PROFILE, AWS_SOURCE_*, AWS_ENDPOINT_URL* and KOPAH_*
    (with every other AWS_* variable), and points the shared config and credentials files at
    an empty file so no profile from ~/.aws is read.
    """
    for key in list(os.environ):
        if key.startswith(_ENV_PREFIXES_TO_CLEAR):
            monkeypatch.delenv(key)
    monkeypatch.setenv("AWS_CONFIG_FILE", os.devnull)
    monkeypatch.setenv("AWS_SHARED_CREDENTIALS_FILE", os.devnull)
    monkeypatch.setenv("AWS_EC2_METADATA_DISABLED", "true")
    monkeypatch.setenv("AWS_ACCESS_KEY_ID", DUMMY_ACCESS_KEY)
    monkeypatch.setenv("AWS_SECRET_ACCESS_KEY", DUMMY_SECRET_KEY)
    monkeypatch.setenv("AWS_DEFAULT_REGION", DUMMY_REGION)
    monkeypatch.setenv("AWS_ENDPOINT_URL", GUARD_ENDPOINT)


def _container_runtime_problem() -> str | None:
    """Why no container runtime can be used, or None when one answers a ping."""
    try:
        from testcontainers.core.docker_client import DockerClient
    except ImportError as exc:  # the dev group installs it on Python >=3.10 only
        return f"testcontainers is not installed ({exc})"
    try:
        DockerClient().client.ping()
    except Exception as exc:  # noqa: BLE001 - any failure means "not reachable"
        return f"{type(exc).__name__}: {exc}"
    return None


@pytest.fixture(scope="session")
def container_runtime() -> None:
    """Skip (or, with COSMX_REQUIRE_CONTAINERS=1, fail) when Docker/Podman is unreachable."""
    problem = _container_runtime_problem()
    if problem is None:
        return
    if os.environ.get(REQUIRE_CONTAINERS_ENV) == "1":
        pytest.fail(
            f"{REQUIRE_CONTAINERS_ENV}=1 but no container runtime (Docker or Podman) is "
            f"reachable: {problem}",
            pytrace=False,
        )
    pytest.skip(f"no container runtime ({problem})")


def _require_local_endpoint(url: str) -> None:
    """Refuse any endpoint that is not loopback or a private (Docker bridge) address."""
    host = urlparse(url).hostname or ""
    address = ipaddress.ip_address(socket.gethostbyname(host))
    if not (address.is_loopback or address.is_private):
        raise RuntimeError(f"Floci endpoint {url} is not local ({address}); refusing to use it")


@pytest.fixture(scope="session")
def floci(container_runtime):
    """A Floci container for the whole session, pinned to FLOCI_IMAGE.

    The host Docker socket is not mounted: these tests only need S3, and Floci's
    Docker-backed services (ECS, Lambda, ...) would otherwise get the workstation's daemon.
    """
    from floci import FlociContainer

    with FlociContainer(image=FLOCI_IMAGE).with_docker_socket(False) as container:
        _require_local_endpoint(container.get_endpoint())
        yield container


@pytest.fixture
def floci_env(monkeypatch, floci) -> str:
    """Point boto3's default S3 client at Floci through AWS_ENDPOINT_URL_S3; returns it.

    Only the S3-specific variable is set; the generic AWS_ENDPOINT_URL stays on the dead
    guard port, so a passing test also shows the S3 variable is the one honoured.
    """
    endpoint = floci.get_endpoint()
    monkeypatch.setenv("AWS_ENDPOINT_URL_S3", endpoint)
    monkeypatch.setenv("AWS_ACCESS_KEY_ID", floci.get_access_key())
    monkeypatch.setenv("AWS_SECRET_ACCESS_KEY", floci.get_secret_key())
    monkeypatch.setenv("AWS_DEFAULT_REGION", floci.get_region())
    return endpoint


@pytest.fixture
def s3_client(floci):
    """A boto3 S3 client aimed explicitly at Floci, for seeding and checking buckets."""
    return boto3.client(
        "s3",
        endpoint_url=floci.get_endpoint(),
        region_name=floci.get_region(),
        aws_access_key_id=floci.get_access_key(),
        aws_secret_access_key=floci.get_secret_key(),
        config=Config(s3={"addressing_style": "path"}),
    )


@pytest.fixture
def bucket(s3_client):
    """A fresh, uniquely named bucket per test, emptied and deleted afterwards."""
    name = f"cosmx-test-{uuid.uuid4().hex[:16]}"
    s3_client.create_bucket(Bucket=name)
    yield name
    for key in list_keys(s3_client, name):
        s3_client.delete_object(Bucket=name, Key=key)
    s3_client.delete_bucket(Bucket=name)


@pytest.fixture(scope="session")
def load_script():
    """Load a repo file (e.g. a hyphenated script) by path, once per session.

    Returns ``load(relative_path)``. Module-level state such as a cached client survives
    between tests, so tests reset it themselves (e.g. ``monkeypatch.setattr(mod, "_s3", None)``).
    """
    cache = {}

    def load(relative_path: str):
        if relative_path not in cache:
            path = REPO_ROOT / relative_path
            name = "cosmx_it_" + re.sub(r"\W", "_", path.stem)
            spec = importlib.util.spec_from_file_location(name, path)
            if spec is None or spec.loader is None:
                raise ImportError(f"cannot load {path}")
            module = importlib.util.module_from_spec(spec)
            # Registered first, as a normal import would be: @dataclass looks its own
            # module up in sys.modules (process-slide.py's SlideContext needs this).
            sys.modules[name] = module
            spec.loader.exec_module(module)
            cache[relative_path] = module
        return cache[relative_path]

    return load


@pytest.fixture
def process_slides(load_script, monkeypatch):
    """scripts/process-slides.py, with its cached clients (``_s3``, ``_ecs``) cleared."""
    module = load_script("scripts/process-slides.py")
    monkeypatch.setattr(module, "_s3", None)
    monkeypatch.setattr(module, "_ecs", None)
    return module
