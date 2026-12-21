"""Characterization tests for scripts/process-slides.py's S3 listing against Floci."""

from __future__ import annotations

import pytest
from assertpy import assert_that

pytestmark = pytest.mark.container


def test_s3_ls_lists_children_through_default_client(
        process_slides, floci_env, s3_client, bucket):
    for key in ("CosMx-Maddie/RUN_3D/flatFiles/x",
                "CosMx-Maddie/RUN_3D/DecodedFiles/y",
                "CosMx-Maddie/RUN_3D/run.json",
                "CosMx-Maddie/OTHER/z"):
        s3_client.put_object(Bucket=bucket, Key=key, Body=b"")

    children = process_slides.s3_ls(bucket, "CosMx-Maddie/RUN_3D")

    assert_that(children).is_equal_to(["DecodedFiles", "flatFiles"])
    # boto3's default client took the endpoint from AWS_ENDPOINT_URL_S3.
    assert_that(process_slides._s3.meta.endpoint_url).is_equal_to(floci_env)
