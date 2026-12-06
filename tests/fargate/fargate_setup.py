"""The slide, the ECS settings and the stubbed boto3 client shared by tests/fargate.

conftest.py builds its fixtures from these; test modules import them from here, because a
test module cannot import from a conftest (see tests/cosmx_test_helpers.py).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import boto3
from botocore.stub import Stubber

REGION = "us-west-2"
ACCOUNT_ID = "123456789012"
CLUSTER = "cosmx-test-cluster"
SUBNETS = ("subnet-0aaa", "subnet-0bbb")
SECURITY_GROUP = "sg-0123"

BUCKET = "cosmx-test-bucket"
STUDY, RUN, SLIDE, SCAN = "CosMx-Test", "RUN_A", "SLIDE1", "20260101_000000_S1"
BASE_PATH = f"{STUDY}/{RUN}/DecodedFiles/{SLIDE}/{SCAN}"
OUTPUT_PREFIX = "napari-stitched/CosMx-Test/RUN_A/SLIDE1"


@dataclass
class StubbedClient:
    client: object
    stubber: Stubber
    calls: list = field(default_factory=list)  # operation names, in call order
    params: list = field(default_factory=list)  # each call's request parameters, same order


def stubbed(service: str) -> StubbedClient:
    """A real botocore client behind an active ``Stubber`` that records every call."""
    client = boto3.client(service, region_name=REGION)
    stub = StubbedClient(client=client, stubber=Stubber(client))

    def record(model, params, **_):
        stub.calls.append(model.name)
        stub.params.append(dict(params))  # a copy: later handlers may add defaults

    # Fires for every API call, before the Stubber answers or rejects it.
    client.meta.events.register(f"provide-client-params.{service}", record)
    stub.stubber.activate()
    return stub
