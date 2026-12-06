"""Fixtures shared by the tests/fargate modules: process-slides.py set up to launch tasks."""

from __future__ import annotations

import pytest

from fargate_setup import ACCOUNT_ID, CLUSTER, REGION, SECURITY_GROUP, SUBNETS, stubbed


@pytest.fixture
def ps(process_slides, monkeypatch):
    """process-slides.py with its cached clients cleared and every env() variable set."""
    monkeypatch.setenv("ECS_CLUSTER", CLUSTER)
    monkeypatch.setenv("FARGATE_SUBNETS", ",".join(SUBNETS))
    monkeypatch.setenv("FARGATE_SECURITY_GROUP", SECURITY_GROUP)
    monkeypatch.setenv("AWS_REGION", REGION)
    monkeypatch.setenv("AWS_ACCOUNT_ID", ACCOUNT_ID)
    monkeypatch.delenv("COSMX_CODE_VERSION", raising=False)
    return process_slides


@pytest.fixture
def ecs(ps, monkeypatch):
    """A stubbed ECS client injected as the script's cached ``_ecs``."""
    stub = stubbed("ecs")
    monkeypatch.setattr(ps, "_ecs", stub.client)
    yield stub
    stub.stubber.assert_no_pending_responses()
    stub.stubber.deactivate()
