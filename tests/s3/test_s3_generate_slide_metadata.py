"""Characterization tests for scripts/generate-slide-metadata.py's S3 helpers against Floci."""

from __future__ import annotations

import uuid

import pytest
from assertpy import assert_that

from cosmx_test_helpers import gz_csv

pytestmark = pytest.mark.container

STUDY = "CosMx-Maddie/RUN_3D"
SLIDE = "UWA_599_657"
METADATA_KEY = f"{STUDY}/flatFiles/{SLIDE}/{SLIDE}_metadata_file.csv.gz"


@pytest.fixture(scope="module")
def gsm(load_script):
    return load_script("scripts/generate-slide-metadata.py")


def _random_rows(n_columns: int, n_rows: int):
    """Rows of random IDs, so the gzipped CSV does not compress below the header probe size."""
    for i in range(n_rows):
        yield [f"c_1_{i}_{uuid.uuid4().hex}"] + [uuid.uuid4().hex] * (n_columns - 1)


def test_s3_ls_prefixes_lists_immediate_children_only(gsm, s3_client, bucket):
    for key in (f"{STUDY}/flatFiles/{SLIDE}/a.csv.gz",
                f"{STUDY}/flatFiles/{SLIDE}/nested/b.csv.gz",
                f"{STUDY}/flatFiles/UWA_710_741/c.csv.gz",
                f"{STUDY}/flatFiles/readme.txt",
                f"{STUDY}/CellStatsDir/d.csv"):
        s3_client.put_object(Bucket=bucket, Key=key, Body=b"")

    without_slash = gsm.s3_ls_prefixes(s3_client, bucket, f"{STUDY}/flatFiles")
    with_slash = gsm.s3_ls_prefixes(s3_client, bucket, f"{STUDY}/flatFiles/")

    assert_that(without_slash).is_equal_to([SLIDE, "UWA_710_741"])
    assert_that(with_slash).is_equal_to(without_slash)


def test_s3_ls_prefixes_of_missing_prefix_is_empty(gsm, s3_client, bucket):
    assert_that(gsm.s3_ls_prefixes(s3_client, bucket, "no/such/prefix")).is_empty()


def test_s3_file_exists(gsm, s3_client, bucket):
    s3_client.put_object(Bucket=bucket, Key=METADATA_KEY, Body=b"x")

    assert_that(gsm.s3_file_exists(s3_client, bucket, METADATA_KEY)).is_true()
    assert_that(gsm.s3_file_exists(s3_client, bucket, METADATA_KEY + ".missing")).is_false()


def test_s3_download_writes_object_and_reports_success(gsm, s3_client, bucket, tmp_path):
    payload = gz_csv(["cell_id", "fov"], _random_rows(2, 10))
    s3_client.put_object(Bucket=bucket, Key=METADATA_KEY, Body=payload)
    local = tmp_path / "meta.csv.gz"

    ok = gsm.s3_download(s3_client, bucket, METADATA_KEY, str(local))

    assert_that(ok).is_true()
    assert_that(local.read_bytes() == payload).is_true()


def test_s3_download_of_missing_key_returns_false(gsm, s3_client, bucket, tmp_path):
    ok = gsm.s3_download(s3_client, bucket, "missing.csv.gz", str(tmp_path / "out.csv.gz"))

    assert_that(ok).is_false()


def test_read_gz_header_reads_only_the_probe_range(gsm, s3_client, bucket):
    header = ["cell_id", "fov", "cellSegmentationSetId",
              "RNA_RNA_Cell.Typing.InSituType.No.Refit_1_clusters"]
    payload = gz_csv(header, _random_rows(len(header), 5000))
    # The object must be larger than the probe for the ranged GET to truncate the stream.
    assert_that(len(payload)).is_greater_than(gsm.HEADER_PROBE_BYTES)
    s3_client.put_object(Bucket=bucket, Key=METADATA_KEY, Body=payload)
    ranges = []
    s3_client.meta.events.register(
        "before-call.s3.GetObject", lambda params, **_: ranges.append(params["headers"].get("Range")))

    result = gsm.read_gz_header(s3_client, bucket, METADATA_KEY)

    assert_that(result).is_equal_to(header)
    assert_that(ranges).is_equal_to([f"bytes=0-{gsm.HEADER_PROBE_BYTES - 1}"])


def test_read_gz_header_of_missing_key_is_empty(gsm, s3_client, bucket):
    assert_that(gsm.read_gz_header(s3_client, bucket, "missing.csv.gz")).is_empty()
