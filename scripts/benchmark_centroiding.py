"""Compare warmed centroiding runtime and MZmine agreement on local WIFF2 data.

Decode each profile once; times include centroid wrapper/validation, exclude
file I/O, TOF decompression and JIT compilation. Optional baseline module must
expose the previous centroid_spectrum API. No raw spectra are written out.
"""

import argparse
import importlib.util
import json
import platform
import sys
from collections import Counter
from pathlib import Path
from time import perf_counter

import numpy as np

from pyx500r import open_wiff2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_root", type=Path)
    parser.add_argument("--baseline-module", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    baseline = None
    if args.baseline_module:
        spec = importlib.util.spec_from_file_location(
            "centroid_baseline", args.baseline_module
        )
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        baseline = module.centroid_spectrum
    paths = sorted(args.data_root.rglob("*.wiff2"))
    if not paths:
        parser.error(f"No acquisitions under {args.data_root}")
    times = Counter()
    counts = Counter()
    errors = []
    warmed = False
    scans = points = no_reference = within = alternatives = 0
    for path in paths:
        with open_wiff2(path) as reader:
            for sample in reader.list_samples():
                for experiment in reader.get_experiments(sample.index):
                    for profile in reader.iter_spectra(
                        sample.index, experiment.index, return_arrays=True
                    ):
                        scans += 1
                        points += len(profile.mz)
                        if not len(profile.mz):
                            continue
                        if not warmed:
                            for method in ("sciex", "mzmine"):
                                reader.centroid_spectrum(profile, method=method)
                            if baseline:
                                baseline(
                                    profile.mz, profile.intensities, return_arrays=True
                                )
                            warmed = True
                        result = {}
                        for method in ("sciex", "mzmine", "previous"):
                            if method == "previous" and baseline is None:
                                continue
                            start = perf_counter()
                            if method == "previous":
                                mz, _ = baseline(
                                    profile.mz, profile.intensities, return_arrays=True
                                )
                            else:
                                mz, _ = reader.centroid_spectrum(profile, method=method)
                            times[method] += perf_counter() - start
                            counts[method] += len(mz)
                            result[method] = mz
                        reference, alternative = result["sciex"], result["mzmine"]
                        alternatives += len(alternative)
                        if not len(reference):
                            no_reference += len(alternative)
                        elif len(alternative):
                            index = np.searchsorted(reference, alternative)
                            lo = reference[np.clip(index - 1, 0, len(reference) - 1)]
                            hi = reference[np.clip(index, 0, len(reference) - 1)]
                            delta = np.minimum(
                                abs(alternative - lo), abs(alternative - hi)
                            )
                            ppm = delta / alternative * 1e6
                            within += int(np.count_nonzero(ppm <= 5))
                            errors.append(ppm)
    ppm = np.concatenate(errors) if errors else np.empty(0)
    summary = {
        "platform": platform.platform(),
        "python": platform.python_version(),
        "acquisitions": len(paths),
        "scans": scans,
        "profile_points": points,
        "seconds": dict(times),
        "centroid_counts": dict(counts),
        "mzmine_nearest_sciex": {
            "within_5ppm": within,
            "total_mzmine_peaks": alternatives,
            "peaks_in_scans_without_sciex_peaks": no_reference,
            "ppm_quantiles_50_95_99": np.quantile(ppm, [0.5, 0.95, 0.99]).tolist()
            if len(ppm)
            else [],
            "note": "Nearest peak comparison, not one-to-one matching or ground-truth accuracy.",
        },
        "timing_note": "One warmed pass; decode and compilation excluded. Outputs differ between algorithms.",
    }
    output = json.dumps(summary, indent=2)
    if args.output:
        args.output.write_text(output + "\n")
    print(output)


if __name__ == "__main__":
    main()
