"""Optional local reference tests; ordinary tests never need vendor software."""

import os


def pytest_addoption(parser):
    group = parser.getgroup("vendor reference")
    group.addoption(
        "--vendor-dir",
        default=os.environ.get("PYX500R_VENDOR_DIR"),
        help="Directory containing the original SCIEX DLLs (opt in)",
    )
    group.addoption(
        "--vendor-artifact-root",
        default=os.environ.get("PYX500R_VENDOR_ARTIFACT_ROOT"),
        help="Additional local artifact tree for aliased SDK dependency resolution",
    )
    group.addoption(
        "--wiff-data-root",
        default=os.environ.get("PYX500R_DATA_ROOT"),
        help="Local WIFF2 directory for real-scan vendor comparisons",
    )
    group.addoption(
        "--vendor-all-scans",
        action="store_true",
        help="Compare every acquisition scan and qsession XIC instead of representative records",
    )
