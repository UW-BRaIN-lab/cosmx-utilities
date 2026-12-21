"""Plain helpers shared by tests/conftest.py and the test modules under tests/.

They live here, not in conftest.py, because a test module cannot import from a conftest:
every conftest.py outside a package is imported as the module ``conftest``, so
``from conftest import ...`` gets whichever one pytest loaded last. pytest puts this
directory on ``sys.path`` when it loads tests/conftest.py, so ``import cosmx_test_helpers``
works from tests/s3 and tests/fargate alike.
"""

from __future__ import annotations

import csv
import gzip
import io
from collections.abc import Iterable
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


def list_keys(s3_client, bucket: str, prefix: str = "") -> list[str]:
    """Every key in ``bucket`` under ``prefix``, sorted, across all list pages."""
    pages = s3_client.get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=prefix)
    return sorted(obj["Key"] for page in pages for obj in page.get("Contents", []))


def gz_csv(header: list[str], rows: Iterable[list[str]]) -> bytes:
    """A gzipped CSV file: ``header``, then ``rows``."""
    text = io.StringIO()
    writer = csv.writer(text)
    writer.writerow(header)
    writer.writerows(rows)
    return gzip.compress(text.getvalue().encode())
