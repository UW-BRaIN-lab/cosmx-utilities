"""Characterization tests for pipeline/python/_clients.py against a Floci S3 emulator."""

from __future__ import annotations

import io
import os

import pytest
from assertpy import assert_that
from boto3.s3.transfer import TransferConfig

pytestmark = pytest.mark.container

MIB = 1024 * 1024


@pytest.fixture(scope="module")
def clients(load_script):
    return load_script("pipeline/python/_clients.py")


@pytest.fixture
def kopah(clients, floci):
    return clients.make_kopah_client(
        floci.get_endpoint(), floci.get_access_key(), floci.get_secret_key(),
    )


def _record_requests(client, operation: str) -> list:
    """Collect the prepared HTTP requests the client sends for one operation."""
    sent = []
    client.meta.events.register(
        f"before-send.s3.{operation}", lambda request, **_: sent.append(request),
    )
    return sent


# ---- make_kopah_client ------------------------------------------------------


def test_kopah_client_put_get_round_trip(kopah, bucket):
    kopah.put_object(Bucket=bucket, Key="slide/_metadata.csv", Body=b"cell_ID,cell_type\n")

    body = kopah.get_object(Bucket=bucket, Key="slide/_metadata.csv")["Body"].read()

    assert_that(body).is_equal_to(b"cell_ID,cell_type\n")


def test_kopah_client_lists_with_path_style_addressing(kopah, bucket, floci):
    for key in ("run/slide_a/x.tif", "run/slide_b/y.tif", "run/top.csv", "other/z"):
        kopah.put_object(Bucket=bucket, Key=key, Body=b"")
    sent = _record_requests(kopah, "ListObjectsV2")

    response = kopah.list_objects_v2(Bucket=bucket, Prefix="run/", Delimiter="/")

    assert_that(kopah.meta.config.s3).contains_entry({"addressing_style": "path"})
    # Path style: the bucket is the first path segment on the endpoint's own host.
    assert_that(sent).is_length(1)
    assert_that(sent[0].url).starts_with(f"{floci.get_endpoint()}/{bucket}?")
    assert_that([p["Prefix"] for p in response["CommonPrefixes"]]).is_equal_to(
        ["run/slide_a/", "run/slide_b/"])
    assert_that([o["Key"] for o in response["Contents"]]).is_equal_to(["run/top.csv"])


def test_kopah_client_multipart_upload_round_trips_byte_identical(kopah, bucket):
    # Floci cannot reproduce Ceph RGW's rejection of x-amz-checksum-* headers on UploadPart
    # (XAmzContentSHA256Mismatch), which is why make_kopah_client sets
    # request_checksum_calculation / response_checksum_validation to "when_required". The
    # closest check here is that the client does not send those headers at all.
    payload = os.urandom(12 * MIB)  # three 5 MiB-or-smaller parts
    config = TransferConfig(multipart_threshold=5 * MIB, multipart_chunksize=5 * MIB,
                            use_threads=False)
    parts = _record_requests(kopah, "UploadPart")

    kopah.upload_fileobj(io.BytesIO(payload), bucket, "big.bin", Config=config)

    assert_that(parts).is_length(3)
    for request in parts:
        checksum_headers = [h for h in request.headers
                            if h.lower().startswith(("x-amz-checksum-", "x-amz-sdk-checksum"))]
        assert_that(checksum_headers).is_empty()
    body = kopah.get_object(Bucket=bucket, Key="big.bin")["Body"].read()
    assert_that(body == payload).is_true()


# ---- make_source_client -----------------------------------------------------


def test_source_client_explicit_keys_reach_endpoint_from_env(
        clients, floci_env, s3_client, bucket, monkeypatch):
    monkeypatch.setenv("AWS_SOURCE_ACCESS_KEY_ID", "source-access-key")
    monkeypatch.setenv("AWS_SOURCE_SECRET_ACCESS_KEY", "source-secret-key")
    s3_client.put_object(Bucket=bucket, Key="study/flatFiles/a.csv.gz", Body=b"source bytes")

    source = clients.make_source_client()
    body = source.get_object(Bucket=bucket, Key="study/flatFiles/a.csv.gz")["Body"].read()

    assert_that(source.meta.endpoint_url).is_equal_to(floci_env)
    assert_that(body).is_equal_to(b"source bytes")


def test_source_client_explicit_keys_win_over_source_profile(
        clients, floci_env, s3_client, bucket, monkeypatch):
    monkeypatch.setenv("AWS_SOURCE_ACCESS_KEY_ID", "source-access-key")
    monkeypatch.setenv("AWS_SOURCE_SECRET_ACCESS_KEY", "source-secret-key")
    # No such profile exists (AWS_CONFIG_FILE is empty), so taking the profile branch would
    # raise ProfileNotFound.
    monkeypatch.setenv("AWS_SOURCE_PROFILE", "profile-that-does-not-exist")
    s3_client.put_object(Bucket=bucket, Key="k", Body=b"v")

    source = clients.make_source_client()

    # boto3 has no public accessor for a client's credentials.
    credentials = source._request_signer._credentials
    assert_that(credentials.access_key).is_equal_to("source-access-key")
    assert_that(credentials.secret_key).is_equal_to("source-secret-key")
    assert_that(source.get_object(Bucket=bucket, Key="k")["Body"].read()).is_equal_to(b"v")
