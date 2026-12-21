"""Run the headless worker image against Floci, as a Fargate task would run it.

Fargate itself (scheduling, IAM, VPC) is not under test; what our code owns is the image
and the command ``launch_fargate_task`` gives it. So this test:

1. uses ``cosmx-utilities:worker-image-test``, building the Dockerfile's ``headless`` target
   only when that tag is missing (CI builds it in its own job; delete the tag locally,
   ``docker rmi cosmx-utilities:worker-image-test``, to pick up Dockerfile or code changes).
   The tag is this test's own, so ``util/smoke-test.sh --build`` never replaces it;
2. seeds a one-FOV, 4x4-pixel slide into a Floci bucket;
3. runs the image with the exact container command ``launch_fargate_task`` sends to ECS
   (taken from a stubbed ``run_task``), with ``AWS_ENDPOINT_URL`` at Floci's alias;
4. checks the exit code, the outputs under ``Slide.output_prefix`` and ``_SUCCESS``.

The worker sits on an ``internal`` Docker network that Floci also joins: it has no route
out, so a call that ignored the endpoint would fail rather than reach AWS with dummy
credentials. Floci keeps its ordinary port mapping, which the host uses to seed and check.
Without a route out, uv cannot re-sync at start-up as it does on Fargate, so the worker
gets ``UV_NO_SYNC=1`` (see the comment at the run).
"""

from __future__ import annotations

import csv
import io
import json
import re
import subprocess

import numpy as np
import pytest
import tifffile
from assertpy import assert_that

from cosmx_test_helpers import REPO_ROOT, gz_csv, list_keys
from fargate_setup import BASE_PATH, OUTPUT_PREFIX, RUN, SLIDE, STUDY

pytestmark = [pytest.mark.container, pytest.mark.worker_image]

IMAGE = "cosmx-utilities:worker-image-test"
FLOCI_ALIAS = "floci"
WORKER_TIMEOUT_S = 900

SEG_ID = "0b9a1d2c-0000-4000-8000-000000000001"
CELL_TYPE_COLUMN = "RNA_RNA_Cell.Typing.InSituType.1_1_clusters"
FOV_PIXELS = 4
KIT = (("B", "Histone"), ("G", "Empty"), ("Y", "rRNA"), ("R", "GFAP"), ("U", "DAPI"))


# ── The image ───────────────────────────────────────────────────────────────


@pytest.fixture(scope="session")
def worker_image(container_runtime) -> str:
    """The headless image tag, built from the repo's Dockerfile only if it is missing."""
    from testcontainers.core.docker_client import DockerClient
    import docker.errors

    try:
        DockerClient().client.images.get(IMAGE)
    except docker.errors.ImageNotFound:
        # The Dockerfile uses BuildKit cache mounts, which docker-py cannot build, so use
        # the docker CLI (it needs the buildx plugin). linux/amd64 is what Fargate runs
        # (the task definition sets no runtimePlatform) and what CI builds; natively on
        # arm64 the build fails, as vaex-core has no aarch64 wheel and will not compile.
        subprocess.run(
            ["docker", "build", "--platform", "linux/amd64", "--target", "headless",
             "--tag", IMAGE, str(REPO_ROOT)],
            check=True,
        )
    return IMAGE


# ── The slide ───────────────────────────────────────────────────────────────


def _tiff(planes: list[np.ndarray], description: str | None = None) -> bytes:
    buffer = io.BytesIO()
    with tifffile.TiffWriter(buffer) as tif:
        for index, plane in enumerate(planes):
            tif.write(plane, description=description if index == 0 else None)
    return buffer.getvalue()


def _labels() -> bytes:
    """Two cells, one in each corner."""
    labels = np.zeros((FOV_PIXELS, FOV_PIXELS), dtype=np.uint16)
    labels[:2, :2] = 1
    labels[2:, 2:] = 2
    return _tiff([labels])


def _morphology() -> bytes:
    """Five channels, with the MorphologyKit description stitch-images names layers from."""
    kit = {"MorphologyKit": {"MorphologyReagents": [
        {"Fluorophore": {"ChannelId": channel}, "BiologicalTarget": target}
        for channel, target in KIT]}}
    planes = [np.full((FOV_PIXELS, FOV_PIXELS), fill, dtype=np.uint16)
              for fill in (10, 20, 30, 40, 50)]
    return _tiff(planes, description=json.dumps(kit))


def slide_objects() -> dict[str, bytes]:
    """The smallest slide process-slide.py accepts, keyed by S3 key.

    No ``CellStatsDir/Segmentation_*`` prefix, so detection settles on the base CellLabels
    without the DuckDB manifest query. One AnalysisResults subdirectory, as the download
    step requires. The run's flatFiles metadata feeds generate-slide-metadata.py.
    """
    return {
        f"{BASE_PATH}/CellStatsDir/FOV00001/CellLabels_F00001.tif": _labels(),
        f"{BASE_PATH}/CellStatsDir/Morphology2D/Run_C902_P99_N99_F00001.TIF": _morphology(),
        # Legacy headerless layout: Slide,X_mm,Y_mm,Z_mm,ZOffset_mm,ROI,FOV,Order.
        f"{BASE_PATH}/RunSummary/latest.fovs.csv": b"0,0.0,0.0,0.0,0.0,0,1,0\n",
        f"{BASE_PATH}/AnalysisResults/abc123/Run_abc__complete_code_cell_target_call_coord.csv": (
            b"fov,CellId,x,y,target,CellComp\n"
            b"1,1,0.5,0.5,GFAP,Nuclear\n"
            b"1,2,2.5,2.5,APOE,Cytoplasm\n"
        ),
        f"{STUDY}/{RUN}/flatFiles/{SLIDE}/{SLIDE}_metadata_file.csv.gz": gz_csv(
            ["cell_id", "fov", "cellSegmentationSetId", CELL_TYPE_COLUMN],
            [["c_1_1_1", "1", SEG_ID, "Astrocyte"], ["c_1_1_2", "1", SEG_ID, "Neuron"]],
        ),
    }


# ── The launch command ──────────────────────────────────────────────────────


def _fargate_command(ps, ecs, slide) -> list[str]:
    """The container command launch_fargate_task sends, read from the stubbed run_task."""
    ecs.stubber.add_response("run_task", {"tasks": [{"taskArn": "arn:aws:ecs:x:1:task/c/t"}]})
    ps.launch_fargate_task(slide, whatif=False)
    (request,) = ecs.params
    return request["overrides"]["containerOverrides"][0]["command"]


# ── The network ─────────────────────────────────────────────────────────────


@pytest.fixture
def sealed_network(floci):
    """An internal network (no route out) with Floci attached as ``floci``."""
    from testcontainers.core.docker_client import DockerClient
    from testcontainers.core.network import Network

    network = Network(docker_network_kw={"internal": True}).create()
    network.connect(floci.get_container_id(), network_aliases=[FLOCI_ALIAS])
    try:
        yield network
    finally:
        # Floci outlives this test (session fixture); detach it so the network can go.
        DockerClient().client.networks.get(network.name).disconnect(floci.get_container_id())
        network.remove()


# ── The run ─────────────────────────────────────────────────────────────────


def _read(s3_client, bucket: str, key: str) -> bytes:
    return s3_client.get_object(Bucket=bucket, Key=key)["Body"].read()


def test_worker_image_processes_a_tiny_slide_from_floci(
        worker_image, floci, sealed_network, s3_client, bucket, ps, ecs):
    from testcontainers.core.container import DockerContainer

    for key, body in slide_objects().items():
        s3_client.put_object(Bucket=bucket, Key=key, Body=body)
    slide = ps.Slide(bucket=bucket, base_path=BASE_PATH)
    assert_that(slide.output_prefix).is_equal_to(OUTPUT_PREFIX)
    command = _fargate_command(ps, ecs, slide)
    assert_that(command).is_equal_to(
        ["uv", "run", "python", "/app/scripts/process-slide.py", bucket, BASE_PATH])

    endpoint = f"http://{FLOCI_ALIAS}:{floci.DESCRIPTOR.port}"
    worker = (
        DockerContainer(worker_image)
        .with_network(sealed_network)
        # As on Fargate: the ECS command override replaces CMD, the ENTRYPOINT stays.
        .with_command(command)
        .with_envs(
            AWS_ENDPOINT_URL=endpoint,
            AWS_ACCESS_KEY_ID=floci.get_access_key(),
            AWS_SECRET_ACCESS_KEY=floci.get_secret_key(),
            AWS_DEFAULT_REGION=floci.get_region(),
            NAPARI_HEADLESS="1",  # from the task definition's environment
            # The one difference from Fargate. There, each `uv run` (the ENTRYPOINT and
            # the worker's nested ones) re-syncs and rebuilds the editable
            # napari-cosmx-fork, fetching hatchling from PyPI: the image needs the
            # internet at every start. The sealed network has none, so use the
            # environment the image build already synced, as `uv run --no-sync` would.
            UV_NO_SYNC="1",
        )
    )
    with worker:
        try:
            exit_code = worker.get_wrapped_container().wait(timeout=WORKER_TIMEOUT_S)["StatusCode"]
        finally:
            # Printed, so pytest shows the logs with any failure, a wait() timeout included.
            stdout, stderr = worker.get_logs()
            print(stdout.decode(errors="replace") + stderr.decode(errors="replace"))

    assert_that(exit_code).described_as("worker exit code (logs: captured stdout)").is_equal_to(0)

    keys = list_keys(s3_client, bucket, OUTPUT_PREFIX + "/")
    relative = [key[len(OUTPUT_PREFIX) + 1:] for key in keys]
    assert_that(relative).contains("targets.hdf5", "_metadata.csv", "_SUCCESS")
    assert_that([k for k in relative if k.startswith("images/")]).is_not_empty()
    benchmarks = [k for k in relative if re.fullmatch(r"benchmark_\d+cpu_\d*mb\.csv", k)]
    assert_that(benchmarks).is_length(1)

    benchmark = list(csv.DictReader(io.StringIO(
        _read(s3_client, bucket, f"{OUTPUT_PREFIX}/{benchmarks[0]}").decode())))
    assert_that(benchmark).is_length(1)
    assert_that(benchmark[0]).contains_entry(
        {"slide_name": SLIDE}, {"status": "success"}, {"failed_step": ""}, {"fov_count": "1"})

    metadata = _read(s3_client, bucket, f"{OUTPUT_PREFIX}/_metadata.csv").decode()
    rows = list(csv.reader(io.StringIO(metadata)))
    assert_that(rows[0]).is_equal_to(["cell_ID", "cell_type", "hex_color"])
    assert_that([row[:2] for row in rows[1:]]).is_equal_to(
        [["c_1_1_1", "Astrocyte"], ["c_1_1_2", "Neuron"]])

    marker = json.loads(_read(s3_client, bucket, f"{OUTPUT_PREFIX}/_SUCCESS"))
    assert_that(marker).contains_entry({"slide": SLIDE}, {"output_prefix": OUTPUT_PREFIX})
    # No ECS metadata endpoint and no git checkout in the image, so provenance is unknown.
    assert_that(marker).contains_entry({"code_version": "unknown"})
    assert_that(marker["completed_at"]).matches(r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ$")
