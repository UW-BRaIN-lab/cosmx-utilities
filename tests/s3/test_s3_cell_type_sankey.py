"""Characterization tests for scripts/cell-type-sankey.py's S3 helpers against Floci."""

from __future__ import annotations

import importlib.util
import sys
import types

import pytest
from assertpy import assert_that
from botocore.exceptions import ClientError

pytestmark = pytest.mark.container

PREFIX = "napari/RUN_3D"


@pytest.fixture(scope="module")
def sankey(load_script):
    """The script imports plotly at module level, which only its `uv run --with plotly`
    invocation provides. Neither helper under test touches it, so stand it in while loading."""
    if importlib.util.find_spec("plotly") is not None:
        return load_script("scripts/cell-type-sankey.py")
    plotly = types.ModuleType("plotly")
    graph_objects = types.ModuleType("plotly.graph_objects")
    setattr(plotly, "graph_objects", graph_objects)
    with pytest.MonkeyPatch.context() as mp:
        mp.setitem(sys.modules, "plotly", plotly)
        mp.setitem(sys.modules, "plotly.graph_objects", graph_objects)
        return load_script("scripts/cell-type-sankey.py")


def test_list_slides_lists_immediate_children(sankey, s3_client, bucket):
    for key in (f"{PREFIX}/UWA_599_657/_metadata.csv",
                f"{PREFIX}/UWA_599_657/images/x.zarr",
                f"{PREFIX}/UWA_710_741/_metadata.csv",
                f"{PREFIX}/notes.txt"):
        s3_client.put_object(Bucket=bucket, Key=key, Body=b"")

    assert_that(sankey.list_slides(s3_client, bucket, PREFIX)).is_equal_to(
        ["UWA_599_657", "UWA_710_741"])
    assert_that(sankey.list_slides(s3_client, bucket, PREFIX + "/")).is_equal_to(
        ["UWA_599_657", "UWA_710_741"])


def test_load_metadata_maps_cell_id_to_cell_type(sankey, s3_client, bucket):
    body = ("cell_ID,cell_type,hex_color\n"
            "c_1_1_1,Microglia.A,#aa0000\n"
            "c_1_1_2,Astrocyte.B,#00aa00\n")
    s3_client.put_object(Bucket=bucket, Key=f"{PREFIX}/UWA_599_657/_metadata.csv",
                         Body=body.encode())

    result = sankey.load_metadata(s3_client, bucket, PREFIX + "/", "UWA_599_657")

    assert_that(result).is_equal_to({"c_1_1_1": "Microglia.A", "c_1_1_2": "Astrocyte.B"})


def test_load_metadata_of_missing_slide_raises_client_error(sankey, s3_client, bucket):
    assert_that(sankey.load_metadata).raises(ClientError).when_called_with(
        s3_client, bucket, PREFIX, "no_such_slide")
