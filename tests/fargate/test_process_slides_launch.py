"""Characterization tests for the Fargate launch path of scripts/process-slides.py.

Floci has no Fargate, and none is needed: what our code owns is the request it sends to
ECS. So the ECS client is a real botocore client wrapped in a ``Stubber``: every call is
checked against the exact parameters below and answered locally, and nothing reaches
AWS or the network. A call the test did not queue fails the test.

The S3-backed helpers (``is_already_processed``, ``auto_fargate_size``) are checked
against Floci and carry the ``container`` marker; everything else runs without Docker.
"""

from __future__ import annotations

import argparse
import copy
import json

import pytest
from assertpy import assert_that

from cosmx_test_helpers import REPO_ROOT
from fargate_setup import (
    ACCOUNT_ID,
    BASE_PATH,
    BUCKET,
    CLUSTER,
    OUTPUT_PREFIX,
    REGION,
    SECURITY_GROUP,
    SUBNETS,
    stubbed,
)

TEMPLATE_PATH = REPO_ROOT / "fargate" / "fargate-task-process-slide.json"
TX_FILE_KEY = "CosMx-Test/RUN_A/flatFiles/SLIDE1/SLIDE1_tx_file.csv.gz"
TASK_ARN = f"arn:aws:ecs:{REGION}:{ACCOUNT_ID}:task/{CLUSTER}/0123456789abcdef"
WORKER = ["uv", "run", "python", "/app/scripts/process-slide.py"]


@pytest.fixture
def slide(ps):
    return ps.Slide(bucket=BUCKET, base_path=BASE_PATH)


def _run_task_request(command, *, spot=False, cpu=None, memory=None) -> dict:
    """The full run_task request, written out by hand."""
    overrides = {"containerOverrides": [{"name": "process-slide", "command": command}]}
    if cpu is not None:
        overrides["cpu"] = cpu
    if memory is not None:
        overrides["memory"] = memory
    request = {
        "cluster": CLUSTER,
        "taskDefinition": "cosmx-process-slide",
        "networkConfiguration": {
            "awsvpcConfiguration": {
                "subnets": list(SUBNETS),
                "securityGroups": [SECURITY_GROUP],
                "assignPublicIp": "DISABLED",
            },
        },
        "overrides": overrides,
    }
    if spot:
        request["capacityProviderStrategy"] = [{"capacityProvider": "FARGATE_SPOT", "weight": 1}]
    else:
        request["launchType"] = "FARGATE"
    return request


RUN_TASK_RESPONSE = {"tasks": [{"taskArn": TASK_ARN}], "failures": []}


# ── launch_fargate_task ─────────────────────────────────────────────────────


def test_on_demand_launch_sends_the_exact_run_task_request(ps, ecs, slide):
    flags = ["--input-ndim", "3", "--channel-name", "B=AT8"]
    # Stubber compares the whole request, so any extra or missing key fails here.
    ecs.stubber.add_response(
        "run_task", RUN_TASK_RESPONSE,
        expected_params=_run_task_request(WORKER + flags + [BUCKET, BASE_PATH]),
    )

    task_id = ps.launch_fargate_task(slide, whatif=False, extra_flags=flags)

    assert_that(task_id).is_equal_to("0123456789abcdef")


def test_spot_launch_uses_the_fargate_spot_provider_and_no_launch_type(ps, ecs, slide):
    request = _run_task_request(WORKER + [BUCKET, BASE_PATH], spot=True)
    ecs.stubber.add_response("run_task", RUN_TASK_RESPONSE, expected_params=request)

    task_id = ps.launch_fargate_task(slide, whatif=False, spot=True)

    assert_that(task_id).is_equal_to("0123456789abcdef")


@pytest.mark.parametrize(
    ("cpu", "memory"),
    [(None, None), ("16384", "122880"), ("2048", "16384")],
    ids=["task-definition-default", "large-profile", "small-profile"],
)
def test_cpu_and_memory_overrides_are_sent_only_when_given(ps, ecs, slide, cpu, memory):
    request = _run_task_request(WORKER + [BUCKET, BASE_PATH], cpu=cpu, memory=memory)
    ecs.stubber.add_response("run_task", RUN_TASK_RESPONSE, expected_params=request)

    # The Stubber fails the call unless the request matches, overrides included.
    ps.launch_fargate_task(slide, whatif=False, cpu=cpu, memory=memory)


def test_whatif_makes_no_ecs_call_and_prints_the_command(ps, ecs, slide, capsys):
    task_id = ps.launch_fargate_task(
        slide, whatif=True, cpu="16384", memory="122880", spot=True,
        extra_flags=["--input-ndim", "3"],
    )

    assert_that(task_id).is_none()
    assert_that(ecs.calls).is_empty()
    assert_that(capsys.readouterr().out).contains(
        "[whatif] would launch FARGATE_SPOT task (16 vCPU, 120 GB) with command: "
        + " ".join(WORKER + ["--input-ndim", "3", BUCKET, BASE_PATH])
    )


# ── worker_flags ────────────────────────────────────────────────────────────


def _args(**overrides) -> argparse.Namespace:
    """The attributes main()'s parser gives worker_flags, at their defaults."""
    values = dict(segmentation_version=None, channel_name=[], input_ndim=None,
                  output_ndim=None, column=[], annotations_prefix="", fill_from="")
    values.update(overrides)
    return argparse.Namespace(**values)


ALL_FLAGS_ARGS = dict(
    segmentation_version="Segmentation_aaaa_002",
    channel_name=["B=AT8", "G=6E10"],
    input_ndim=3,
    output_ndim=2,
    column=["cell_type=InSituType|nb_clus", "region=Region"],
    annotations_prefix="s3://cosmx-test-bucket/annotations/",
    fill_from="CosMx-Test/RUN_B",
)
ALL_FLAGS = [
    "--segmentation-version", "Segmentation_aaaa_002",
    "--channel-name", "B=AT8",
    "--channel-name", "G=6E10",
    "--input-ndim", "3",
    "--output-ndim", "2",
    "--column", "cell_type=InSituType|nb_clus",
    "--column", "region=Region",
    "--annotations-prefix", "s3://cosmx-test-bucket/annotations/",
    "--fill-from", "CosMx-Test/RUN_B",
]


def test_worker_flags_forwards_every_flag_verbatim_and_in_order(ps):
    assert_that(ps.worker_flags(_args(**ALL_FLAGS_ARGS))).is_equal_to(ALL_FLAGS)


def test_worker_flags_is_empty_at_the_defaults(ps):
    assert_that(ps.worker_flags(_args())).is_empty()


def test_worker_parses_every_forwarded_flag(load_script, monkeypatch):
    """process-slide.py accepts what worker_flags builds, in the order launch sends it."""
    worker = load_script("scripts/process-slide.py")
    received = {}
    monkeypatch.setattr(worker, "process_slide",
                        lambda ctx, **kwargs: received.update(ctx=ctx, **kwargs))
    monkeypatch.setattr("sys.argv", ["process-slide.py", *ALL_FLAGS, BUCKET, BASE_PATH])

    worker.main()

    assert_that(received.pop("ctx").output_prefix).is_equal_to(OUTPUT_PREFIX)
    assert_that(received).is_equal_to(dict(
        whatif=False,
        seg_version_override="Segmentation_aaaa_002",
        channel_names=["B=AT8", "G=6E10"],
        replace_output=True,
        input_ndim=3,
        output_ndim=2,
        columns=["cell_type=InSituType|nb_clus", "region=Region"],
        fill_from="CosMx-Test/RUN_B",
        annotations_prefix="s3://cosmx-test-bucket/annotations/",
    ))


# ── task_definition_drift ───────────────────────────────────────────────────


def _registered_from_template() -> dict:
    """What describe_task_definition returns after register-task-defs.sh ran on the template."""
    task_def = json.loads(TEMPLATE_PATH.read_text().replace("ACCOUNT_ID", ACCOUNT_ID))
    task_def.update(
        taskDefinitionArn=f"arn:aws:ecs:{REGION}:{ACCOUNT_ID}:task-definition/cosmx-process-slide:7",
        revision=7,
        status="ACTIVE",
    )
    return task_def


DESCRIBE_REQUEST = {"taskDefinition": "cosmx-process-slide"}


def test_no_drift_when_the_registration_matches_the_template(ps, ecs):
    ecs.stubber.add_response("describe_task_definition",
                             {"taskDefinition": _registered_from_template()},
                             expected_params=DESCRIBE_REQUEST)

    assert_that(ps.task_definition_drift()).is_empty()


DRIFTS = {
    "image": ("containerDefinitions", "image",
              "ghcr.io/keene-lab/cosmx-utilities:headless-latest"),
    "taskRoleArn": (None, "taskRoleArn", f"arn:aws:iam::{ACCOUNT_ID}:role/OldRole"),
    "executionRoleArn": (None, "executionRoleArn", f"arn:aws:iam::{ACCOUNT_ID}:role/OldExec"),
    "ephemeralStorage": (None, "ephemeralStorage", {"sizeInGiB": 21}),
}


@pytest.mark.parametrize("pinned", list(DRIFTS))
def test_drift_in_a_pinned_field_is_reported(ps, ecs, pinned):
    template = _registered_from_template()
    registered = copy.deepcopy(template)
    where, key, value = DRIFTS[pinned]
    target = registered["containerDefinitions"][0] if where else registered
    expected = (template["containerDefinitions"][0] if where else template)[key]
    target[key] = value
    ecs.stubber.add_response("describe_task_definition", {"taskDefinition": registered},
                             expected_params=DESCRIBE_REQUEST)

    assert_that(ps.task_definition_drift()).is_equal_to([(key, value, expected)])


def test_cpu_and_memory_are_not_pinned(ps, ecs):
    """--cpu/--memory override them per run, so a different default is not drift."""
    registered = _registered_from_template()
    registered.update(cpu="2048", memory="16384")
    ecs.stubber.add_response("describe_task_definition", {"taskDefinition": registered},
                             expected_params=DESCRIBE_REQUEST)

    assert_that(ps.task_definition_drift()).is_empty()


def test_unreadable_registration_reports_no_drift(ps, ecs, capsys):
    ecs.stubber.add_client_error("describe_task_definition",
                                 service_error_code="ClientException",
                                 service_message="Unable to describe task definition.",
                                 expected_params=DESCRIBE_REQUEST)

    assert_that(ps.task_definition_drift()).is_empty()
    assert_that(capsys.readouterr().err).contains(
        "WARNING: could not read task definition cosmx-process-slide")


# ── expected_code_version ───────────────────────────────────────────────────


@pytest.fixture
def digests(ps, monkeypatch):
    """Replace the ghcr.io lookup; records each image reference it is asked about."""
    asked = []

    def fake_registry_digest(image_ref):
        asked.append(image_ref)
        return "sha256:" + "d" * 64

    monkeypatch.setattr(ps, "_registry_digest", fake_registry_digest)
    return asked


def test_code_version_override_wins_without_any_lookup(ps, ecs, digests, monkeypatch):
    monkeypatch.setenv("COSMX_CODE_VERSION", "sha256:override")

    assert_that(ps.expected_code_version()).is_equal_to("sha256:override")
    assert_that(ecs.calls).is_empty()
    assert_that(digests).is_empty()


def test_code_version_resolves_the_registered_image(ps, ecs, digests):
    registered = _registered_from_template()
    image = registered["containerDefinitions"][0]["image"]
    ecs.stubber.add_response("describe_task_definition", {"taskDefinition": registered},
                             expected_params=DESCRIBE_REQUEST)

    assert_that(ps.expected_code_version()).is_equal_to("sha256:" + "d" * 64)
    assert_that(digests).is_equal_to([image])


def test_code_version_is_unknown_when_the_task_definition_is_unreadable(ps, ecs, digests):
    ecs.stubber.add_client_error("describe_task_definition",
                                 service_error_code="ClientException",
                                 expected_params=DESCRIBE_REQUEST)

    assert_that(ps.expected_code_version()).is_equal_to("")
    assert_that(digests).is_empty()


# ── auto_fargate_size, large case (stubbed head_object) ─────────────────────


def test_transcript_file_at_the_threshold_gets_the_large_profile(ps, slide, monkeypatch):
    """A multi-GB object is impractical to seed, so head_object is stubbed here."""
    s3 = stubbed("s3")
    monkeypatch.setattr(ps, "_s3", s3.client)
    s3.stubber.add_response("head_object",
                            {"ContentLength": ps.LARGE_SLIDE_TX_FILE_BYTES},
                            expected_params={"Bucket": BUCKET, "Key": TX_FILE_KEY})

    assert_that(ps.auto_fargate_size(slide)).is_equal_to(("16384", "122880"))
    s3.stubber.assert_no_pending_responses()


# ── _get_s3 ─────────────────────────────────────────────────────────────────


def test_get_s3_caches_one_client(process_slides):
    first = process_slides._get_s3()

    assert_that(process_slides._get_s3()).is_same_as(first)


# ── S3 helpers against Floci ────────────────────────────────────────────────


@pytest.fixture
def floci_slide(ps, floci_env, bucket):
    """A Slide in a fresh Floci bucket, read through the script's default S3 client."""
    return ps.Slide(bucket=bucket, base_path=BASE_PATH)


CURRENT = "sha256:" + "c" * 64
OLDER = "sha256:" + "0" * 64


def _put_marker(s3_client, slide, body: bytes) -> None:
    s3_client.put_object(Bucket=slide.bucket, Key=f"{OUTPUT_PREFIX}/_SUCCESS", Body=body)


@pytest.mark.container
def test_slide_without_a_marker_is_not_processed(ps, floci_slide):
    assert_that(ps.read_success_marker(floci_slide)).is_none()
    assert_that(ps.is_already_processed(floci_slide, CURRENT)).is_false()


@pytest.mark.container
def test_legacy_empty_marker_counts_as_processed(ps, floci_slide, s3_client):
    _put_marker(s3_client, floci_slide, b"")

    assert_that(ps.read_success_marker(floci_slide)).is_equal_to({})
    assert_that(ps.is_already_processed(floci_slide, CURRENT)).is_true()


@pytest.mark.container
def test_marker_from_the_same_code_counts_as_processed(ps, floci_slide, s3_client):
    _put_marker(s3_client, floci_slide, json.dumps({"code_version": CURRENT}).encode())

    assert_that(ps.is_already_processed(floci_slide, CURRENT)).is_true()


@pytest.mark.container
def test_marker_from_different_code_is_not_processed(ps, floci_slide, s3_client, capsys):
    _put_marker(s3_client, floci_slide, json.dumps({"code_version": OLDER}).encode())

    assert_that(ps.is_already_processed(floci_slide, CURRENT)).is_false()
    assert_that(capsys.readouterr().out).contains(
        "SLIDE1: output was produced by different code")


@pytest.mark.container
def test_small_transcript_file_keeps_the_default_size(ps, floci_slide, s3_client):
    s3_client.put_object(Bucket=floci_slide.bucket, Key=TX_FILE_KEY, Body=b"x" * 1024)

    assert_that(ps.tx_file_bytes(floci_slide)).is_equal_to(1024)
    assert_that(ps.auto_fargate_size(floci_slide)).is_equal_to((None, None))


@pytest.mark.container
def test_missing_transcript_file_keeps_the_default_size(ps, floci_slide, capsys):
    assert_that(ps.auto_fargate_size(floci_slide)).is_equal_to((None, None))
    assert_that(capsys.readouterr().err).contains("WARNING: could not size SLIDE1")
