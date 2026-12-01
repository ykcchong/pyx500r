"""Compile and invoke the original managed assemblies in a separate process."""

import hashlib
import os
import select
import shutil
import struct
import subprocess
import time
from pathlib import Path

import numpy as np
import pytest


class VendorOracle:
    def __init__(self, command, vendor_dir, error_log, artifact_root=None):
        env = dict(os.environ, MONO_PATH=str(vendor_dir))
        self.error_log = error_log
        self.loaded_hashes = {}
        self.process = subprocess.Popen(
            command + [str(vendor_dir), str(artifact_root or vendor_dir)],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=error_log,
            env=env,
        )

    def close(self):
        try:
            self.process.stdin.close()
        except BrokenPipeError:
            pass
        try:
            self.process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            self.process.kill()
            self.process.wait()
        self.process.stdout.close()

    def _read(self, length):
        chunks = []
        deadline = time.monotonic() + 60
        while length:
            remaining = deadline - time.monotonic()
            if (
                remaining <= 0
                or not select.select([self.process.stdout], [], [], remaining)[0]
            ):
                pytest.fail("Vendor oracle response timed out after 60 seconds")
            chunk = os.read(self.process.stdout.fileno(), min(length, 1024 * 1024))
            if not chunk:
                self.error_log.seek(0)
                pytest.fail(
                    "Vendor oracle exited:\n"
                    + self.error_log.read().decode(errors="replace")
                )
            chunks.append(chunk)
            length -= len(chunk)
        return b"".join(chunks)

    def _call(self, payload):
        self.process.stdin.write(payload)
        self.process.stdin.flush()
        (n,) = struct.unpack("<i", self._read(4))
        assert 0 <= n <= 100_000_000, "Invalid oracle point count"
        values = np.frombuffer(self._read(16 * n), dtype="<f8")
        log = os.pread(
            self.error_log.fileno(), os.fstat(self.error_log.fileno()).st_size, 0
        ).decode(errors="replace")
        for line in log.splitlines():
            if line.startswith("PYX500R_ASSEMBLY "):
                _, name, digest = line.split()
                self.loaded_hashes[name] = digest
        return values[:n], values[n:]

    @staticmethod
    def _array(values):
        array = np.asarray(values, dtype="<f8")
        return struct.pack("<i", array.size) + array.tobytes()

    def decode(self, stream, step=1, min_bin=0):
        return self._call(struct.pack("<Biii", 0, step, min_bin, len(stream)) + stream)

    def quad(self, stream, dwell=()):
        return self._call(
            bytes([10]) + self._array(dwell) + struct.pack("<i", len(stream)) + stream
        )

    def zero_width(self, stream, transitions, zeros=False):
        return self._call(
            struct.pack("<Bi?i", 11, transitions, zeros, len(stream)) + stream
        )

    def processing(self, mode, x, y, parameter=0, option=True, derivative=0, degree=2):
        return self._call(
            struct.pack("<Bd?ii", mode, parameter, option, derivative, degree)
            + self._array(x)
            + self._array(y)
        )

    def regression(self, x, y, probes, kind=0, weighting=0):
        return self._call(
            struct.pack("<Bii", 30, kind, weighting)
            + self._array(x)
            + self._array(y)
            + self._array(probes)
        )

    def integrate(
        self, x, y, *, manual=None, baseline=0, noise=0.5, split=2, width=3, version=2
    ):
        mode = 31 if manual is not None else 32
        parameters = manual if manual is not None else (baseline, noise, split, 0)
        return self._call(
            struct.pack("<B4dii", mode, *parameters, width, version)
            + self._array(x)
            + self._array(y)
        )[0].reshape(-1, 11)

    def compress(self, bins, intensities, step=1, threshold=0):
        return bytes(
            self._call(
                struct.pack("<Bii", 12, step, threshold)
                + self._array(bins)
                + self._array(intensities)
            )[0].astype("uint8")
        )

    def mass_to_time(self, masses, slope, delay, resolution):
        return self._call(
            struct.pack("<Bddd", 13, slope, delay, resolution) + self._array(masses)
        )[0]

    def outliers(
        self,
        x,
        y,
        kind=0,
        weighting=0,
        max_remove=-1,
        accuracy=0.3,
        correlation=0.98,
        confidence=0.95,
        statistical=True,
    ):
        return self._call(
            struct.pack(
                "<Biiiddd?",
                40,
                kind,
                weighting,
                max_remove,
                accuracy,
                correlation,
                confidence,
                statistical,
            )
            + self._array(x)
            + self._array(y)
        )

    def automatic(self, x, y, options, kind=0, weighting=0):
        return self._call(
            struct.pack("<Bii", 41, kind, weighting)
            + self._array(options)
            + self._array(x)
            + self._array(y)
        )

    def signal(self, y, mode, window, noise=0, both=True, zeros=False):
        return self._call(
            struct.pack("<Bid??", mode, window, noise, both, zeros) + self._array(y)
        )[0]

    def automatic_models(self, x, y, options, candidates):
        kinds, weights = zip(*candidates)
        return self._call(
            bytes([43])
            + self._array(options)
            + self._array(kinds)
            + self._array(weights)
            + self._array(x)
            + self._array(y)
        )

    def pvalues(self, t, df):
        return self._call(bytes([42]) + self._array(t) + self._array(df))[1]

    def serialized_auto_options(self, options, candidates):
        kinds, weights = zip(*candidates)
        return (
            self._call(
                bytes([44])
                + self._array(options)
                + self._array(kinds)
                + self._array(weights)
            )[0]
            .astype("uint8")
            .tobytes()
        )

    def quantitation_noise(
        self,
        x,
        y,
        start,
        end,
        algorithm=0,
        regions=(),
        fraction=0.4,
        width=0,
        scale=True,
    ):
        return self._call(
            struct.pack("<Bi?4d", 49, algorithm, scale, fraction, width, start, end)
            + self._array(np.asarray(regions).ravel())
            + self._array(x)
            + self._array(y)
        )[0][0]

    def signal_finder(self, x, y, dwell=0.1, expected=1, half=0.5):
        return self._call(
            struct.pack("<Bddd", 50, dwell, expected, half)
            + self._array(x)
            + self._array(y)
        )

    def calibrate(self, bins, a, t0, resolution):
        return self._call(
            struct.pack("<Bddd", 1, a, t0, resolution) + self._array(bins)
        )[0]

    def centroid(
        self,
        x,
        y,
        step=1.0,
        percentage=50,
        *,
        output="height",
        calibration=None,
        number_of_time_bins_to_sum=1,
        allow_non_zero_baseline=False,
    ):
        modes = {"height": 2, "smoothed": 3, "assignments": 4, "area": 5}
        payload = struct.pack(
            "<Bdd?B",
            modes[output],
            step,
            percentage,
            allow_non_zero_baseline,
            int(calibration is not None),
        )
        if calibration is not None:
            payload += struct.pack(
                "<dddi",
                calibration.cal_a,
                calibration.cal_t0,
                calibration.time_resolution,
                number_of_time_bins_to_sum,
            )
        return self._call(payload + self._array(x) + self._array(y))


@pytest.fixture(scope="session")
def vendor_oracle(request, tmp_path_factory):
    option = request.config.getoption("--vendor-dir")
    if not option:
        pytest.skip("Opt in with --vendor-dir or PYX500R_VENDOR_DIR")
    vendor = Path(option).expanduser().resolve()
    names = [
        "Clearcore2.Compression",
        "Clearcore2.Domain.Acquisition",
        "Sciex.FMan",
        "Clearcore2.Data.CommonInterfaces",
        "Clearcore2.RawXYProcessing",
    ]
    for name in names:
        if not (vendor / (name + ".dll")).is_file():
            pytest.fail(f"Missing vendor assembly: {vendor / (name + '.dll')}")
    compiler, runtime = shutil.which("mcs"), shutil.which("mono")
    if not compiler or not runtime:
        pytest.fail("Vendor tests require Mono's mcs compiler and mono runtime")
    executable = tmp_path_factory.mktemp("vendor-oracle") / "Oracle.exe"
    source = Path(__file__).with_name("Oracle.cs")
    command = [compiler, f"-out:{executable}", str(source)]
    for name in ["Clearcore2.Data.CommonInterfaces", "Clearcore2.RawXYProcessing"]:
        command.append(f"-r:{vendor / (name + '.dll')}")
    result = subprocess.run(
        command, capture_output=True, text=True, timeout=60, check=False
    )
    if result.returncode:
        pytest.fail(f"Oracle compilation failed:\n{result.stdout}\n{result.stderr}")
    # Hashes in the JUnit report identify exactly which binaries supplied the reference.
    for name in names:
        path = vendor / (name + ".dll")
        request.config._vendor_hashes = getattr(request.config, "_vendor_hashes", {})
        request.config._vendor_hashes[name] = hashlib.sha256(
            path.read_bytes()
        ).hexdigest()
    with (executable.parent / "stderr.log").open("w+b") as errors:
        oracle = VendorOracle(
            [runtime, str(executable)],
            vendor,
            errors,
            request.config.getoption("--vendor-artifact-root"),
        )
        oracle.loaded_hashes.update(request.config._vendor_hashes)
        request.config._vendor_hashes = oracle.loaded_hashes
        try:
            yield oracle
        finally:
            oracle.close()


@pytest.fixture(autouse=True)
def vendor_provenance(request, record_property):
    yield
    for name, digest in getattr(request.config, "_vendor_hashes", {}).items():
        record_property(name + ".sha256", digest)


@pytest.fixture(scope="session")
def processing_vendor_oracle(vendor_oracle, request):
    if not request.config.getoption("--vendor-artifact-root"):
        pytest.skip(
            "Supply --vendor-artifact-root for QuantLibrary/SignalProcessing dependencies"
        )
    return vendor_oracle
