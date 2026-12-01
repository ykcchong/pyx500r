"""Differential tests against unmodified SCIEX assemblies, never a port."""

import sqlite3
import struct
from pathlib import Path

import numpy as np
import pytest

from pyx500r import open_wiff2, tof
from pyx500r.centroid import centroid_spectrum
from pyx500r.centroid_fallback import centroid_spectrum as fallback_centroid
from pyx500r.crypto import decrypt_database
from pyx500r.tof import TofCalibration, decompress_tof

pytestmark = pytest.mark.vendor


def fixed(payload, start=1000):
    return b"\xff" * 4 + struct.pack("<I", start) + payload


VECTORS = [
    ("empty", b"", 1, 0),
    ("inline", bytes([0, 1, 123, 255]), 1, 0),
    ("wide-values", b"\x7c\xff\x7d\x00\x01\x7e\xff\xff\xff\xff\xff", 1, 0),
    (
        "zero-runs",
        b"\x83\x0a\xfc\xc8\x0b\xfd\x00\x01\x0c\xfe\x00\x00\x01\x00\x0d\xff",
        1,
        0,
    ),
    ("stop", b"\x05\xff\x06", 1, 0),
    ("minimum-bin", b"\x05\x06\x07\xff", 1, 2),
    ("fixed", fixed(b"\x05\x82\x06\xff"), 1, 0),
    ("binned", fixed(b"\x05\x82\x06\xff"), 4, 0),
    ("markerless-ignores-step", b"\x05\x82\x06\xff", 4, 0),
    ("fixed-zero-start", fixed(b"\x05\x06\xff", 0), 4, 0),
]


@pytest.mark.parametrize("backend", ["default", "python"])
@pytest.mark.parametrize(
    "name,stream,step,min_bin", VECTORS, ids=[v[0] for v in VECTORS]
)
def test_tof_tokens(vendor_oracle, monkeypatch, backend, name, stream, step, min_bin):
    if backend == "python":
        monkeypatch.setattr(tof, "_HAS_NUMBA", False)
    expected = vendor_oracle.decode(stream, step, min_bin)
    actual = decompress_tof(stream, step, min_bin, return_arrays=True)
    for got, want in zip(actual, expected):
        np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize(
    "a,t0,resolution", [(0.001, 0.01, 0.001), (0.02, -0.3, 0.0001)]
)
def test_calibration(vendor_oracle, a, t0, resolution):
    bins = np.array([1000, 1001, 5000, 100000], dtype=np.int64)
    expected = vendor_oracle.calibrate(bins, a, t0, resolution)
    actual = TofCalibration(a, t0, resolution).bins_to_masses(bins)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-10)


@pytest.mark.parametrize("coordinate", ["mz", "height", "area"])
@pytest.mark.parametrize(
    "implementation",
    [centroid_spectrum, fallback_centroid],
    ids=["dispatcher", "fallback"],
)
@pytest.mark.parametrize("step,percentage", [(0.001, 50), (0.1, 50), (0.001, 75)])
def test_centroid_uniform_profile(
    vendor_oracle, implementation, step, percentage, coordinate
):
    # A uniform grid makes the vendor step provider explicit and unambiguous.
    x = 100 + np.arange(201) * step
    y = 1000 * np.exp(-0.5 * ((np.arange(201) - 70) / 5) ** 2)
    y += 400 * np.exp(-0.5 * ((np.arange(201) - 140) / 8) ** 2)
    expected = vendor_oracle.centroid(
        x, y, step, percentage, output="area" if coordinate == "area" else "height"
    )
    actual = implementation(
        x,
        y,
        centroid_percentage=percentage,
        return_arrays=True,
        step_size=step,
        intensity_mode="area" if coordinate == "area" else "height",
    )
    axis = 0 if coordinate == "mz" else 1
    np.testing.assert_allclose(actual[axis], expected[axis], rtol=1e-9, atol=1e-8)


def test_real_scans(vendor_oracle, request, record_property):
    root = request.config.getoption("--wiff-data-root")
    if not root:
        pytest.skip("Supply --wiff-data-root for real scan comparisons")
    paths = sorted(Path(root).expanduser().rglob("*.wiff2"))
    assert paths, f"No WIFF2 acquisitions under {root}"
    checked = 0
    for path in paths:
        connection = sqlite3.connect(":memory:")
        connection.row_factory = sqlite3.Row
        try:
            connection.deserialize(decrypt_database(path))
            samples = dict(
                connection.execute("SELECT sample_id,sample_index FROM sample")
            )
            # Join on deviceRunInfo_id as experiment IDs may repeat between samples.
            rows = connection.execute(
                "SELECT s.*, e.timeBinsToSum FROM scanItems s "
                "JOIN sample p ON s.sample_id=p.sample_id "
                "JOIN experimentRunInfo e ON e.deviceRunInfo_id=p.deviceRunInfo_id "
                "AND e.experiment_id=s.experiment_index "
                "ORDER BY s.sample_id,s.experiment_index,s.cycleIndex"
            ).fetchall()
        finally:
            connection.close()
        assert rows, f"No scan records in {path}"
        groups = {}
        for row in rows:
            groups.setdefault((row["sample_id"], row["experiment_index"]), []).append(
                row
            )
        selected = []
        for group in groups.values():
            if request.config.getoption("--vendor-all-scans"):
                selected.extend(group)
            else:
                # Include temporal endpoints, middle, empty and largest records.
                picks = {
                    0,
                    len(group) // 2,
                    len(group) - 1,
                    max(range(len(group)), key=lambda i: group[i]["size"]),
                }
                picks.add(next((i for i, r in enumerate(group) if r["size"] == 0), -1))
                selected.extend(group[i] for i in sorted(picks) if i >= 0)
        scan = path.with_suffix(".wiff.scan").read_bytes()
        with open_wiff2(path) as reader:
            for row in selected:
                label = f"{path.name}: sample={row['sample_id']} exp={row['experiment_index']} cycle={row['cycleIndex']}"
                start, size = 44 + row["offset"], row["size"]
                assert 0 <= start <= start + size <= len(scan), label
                if size:
                    record = scan[start : start + size]
                    marker = record.find(b"\xff" * 4)
                    assert marker >= 0, f"Missing TOF marker: {label}"
                    stream = record[marker:]
                else:
                    stream = b""
                bins, counts = vendor_oracle.decode(stream, row["timeBinsToSum"] or 1)
                # Calibrate vendor-decoded bins using the vendor's calibration class.
                mz = (
                    vendor_oracle.calibrate(
                        bins, row["slope"], row["delay"], row["tdcResolution"]
                    )
                    if len(bins)
                    else bins
                )
                actual = reader.get_spectrum(
                    samples[row["sample_id"]],
                    row["experiment_index"],
                    row["cycleIndex"],
                    return_arrays=True,
                )
                np.testing.assert_array_equal(actual.intensities, counts, err_msg=label)
                np.testing.assert_allclose(
                    actual.mz, mz, rtol=1e-12, atol=1e-10, err_msg=label
                )
                assert actual.scan_time == row["retentionTime"], label
                checked += 1
    record_property("acquisitions", len(paths))
    record_property("scans_compared", checked)


@pytest.mark.parametrize(
    "implementation",
    [centroid_spectrum, fallback_centroid],
    ids=["dispatcher", "fallback"],
)
def test_centroid_asymmetric_mass(vendor_oracle, implementation):
    step = 0.001
    grid = np.arange(201)
    x = 100 + grid * step
    y = 1000 * np.exp(-0.5 * ((grid - 70) / 5) ** 2)
    y += 300 * np.exp(-0.5 * ((grid - 75) / 3) ** 2)
    expected_mz, _ = vendor_oracle.centroid(x, y, step)
    actual_mz, _ = implementation(x, y, step_size=step, return_arrays=True)
    np.testing.assert_allclose(actual_mz, expected_mz, rtol=1e-9, atol=1e-8)


@pytest.mark.parametrize(
    "implementation", [centroid_spectrum, fallback_centroid], ids=["numba", "python"]
)
@pytest.mark.parametrize("percentage", [0, 25, 50, 75, 90, 100])
@pytest.mark.parametrize("baseline", [False, True])
@pytest.mark.parametrize("grid", ["fine", "coarse", "calibrated"])
def test_centroid_sparse_overlaps(
    vendor_oracle, implementation, percentage, baseline, grid
):
    t = np.arange(181)
    y = np.rint(
        300 * np.exp(-0.5 * ((t - 48) / 5) ** 2)
        + 250 * np.exp(-0.5 * ((t - 57) / 3) ** 2)
        + 300 * np.exp(-0.5 * ((t - 125) / 6) ** 2)
    )
    if baseline:
        y += 7
    calibration = TofCalibration(0.002, 1.0, 0.001) if grid == "calibrated" else None
    kwargs = {"allow_non_zero_baseline": baseline}
    if calibration:
        x = np.asarray(calibration.bins_to_masses(5_000_000 + t * 4))
        kwargs.update(calibration=calibration, number_of_time_bins_to_sum=4)
    else:
        step = 0.001 if grid == "fine" else 0.1
        x = 100 + t * step
        kwargs["step_size"] = step
    keep = y > 0
    x, y = x[keep], y[keep]
    oracle_kwargs = {k: v for k, v in kwargs.items() if k != "step_size"}
    for output in ("height", "area"):
        want = vendor_oracle.centroid(
            x,
            y,
            kwargs.get("step_size", 1.0),
            percentage,
            output=output,
            **oracle_kwargs,
        )
        got = implementation(
            x,
            y,
            centroid_percentage=percentage,
            intensity_mode=output,
            return_arrays=True,
            **kwargs,
        )
        for actual, expected in zip(got, want):
            np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=1e-8)


def test_centroid_real_profiles(vendor_oracle, request, record_property):
    root = request.config.getoption("--wiff-data-root")
    if not root:
        pytest.skip("Supply --wiff-data-root for acquisition centroid comparisons")
    paths = sorted(Path(root).expanduser().rglob("*.wiff2"))
    assert paths, f"No WIFF2 acquisitions under {root}"
    checked = 0
    for path in paths:
        with open_wiff2(path) as reader:
            for sample in reader.list_samples():
                for experiment in reader.get_experiments(sample.index):
                    rows = reader._scan_by_experiment.get(
                        (sample.index, experiment.index), []
                    )
                    if not request.config.getoption("--vendor-all-scans") and rows:
                        picks = {
                            0,
                            len(rows) // 2,
                            len(rows) - 1,
                            max(range(len(rows)), key=lambda i: rows[i].size),
                        }
                        rows = [rows[i] for i in sorted(picks)]
                    for row in rows:
                        profile = reader.get_spectrum(
                            sample.index,
                            experiment.index,
                            row.cycle_index,
                            return_arrays=True,
                        )
                        calibration = (
                            TofCalibration(row.slope, row.delay, row.tdc_resolution)
                            if len(profile.mz)
                            else None
                        )
                        bins = reader._time_bins_to_sum(sample.index, experiment.index)
                        expected = vendor_oracle.centroid(
                            profile.mz,
                            profile.intensities,
                            calibration=calibration,
                            number_of_time_bins_to_sum=bins,
                        )
                        actual = reader.get_spectrum(
                            sample.index,
                            experiment.index,
                            row.cycle_index,
                            centroid=True,
                            return_arrays=True,
                        )
                        label = f"{path.name} exp={experiment.index} cycle={row.cycle_index}"
                        np.testing.assert_allclose(
                            actual.mz, expected[0], rtol=1e-9, atol=1e-8, err_msg=label
                        )
                        np.testing.assert_allclose(
                            actual.intensities,
                            expected[1],
                            rtol=1e-9,
                            atol=1e-8,
                            err_msg=label,
                        )
                        checked += 1
    record_property("centroid_scans_compared", checked)
