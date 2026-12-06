import importlib.util
import os
from pathlib import Path

# These test files import napari and qtpy at module level; both come from the
# optional `gui` extra. Without them, collection would error, so leave the files
# out of collection entirely. Install the extra (`uv sync --extra gui`) to run them.
collect_ignore = (
    ["test_dock_widget.py", "test_gemini.py", "test_stitch.py"]
    if any(importlib.util.find_spec(m) is None for m in ("napari", "qtpy"))
    else []
)


def pytest_configure(config):
    """Configure Qt for headless Linux test runs before qapp starts."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    os.environ.setdefault("QT_API", "pyqt5")

    runtime_dir = Path("/tmp/pytest-qt-runtime")
    runtime_dir.mkdir(parents=True, exist_ok=True)
    runtime_dir.chmod(0o700)
    os.environ.setdefault("XDG_RUNTIME_DIR", str(runtime_dir))