"""Compare supported method replay with a local session's stored results.

This audit reports mismatches explicitly. Agreement on stored peaks is separate
from independent DLL comparisons and does not establish concentration parity.
"""

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

from pyx500r import integrate_method, open_qsession


def audit(path):
    counts, examples = Counter(), []
    with open_qsession(path) as session:
        compounds, samples = session.list_compounds(), session.list_samples()
        for ci, compound in enumerate(compounds):
            for sample in samples:
                stored = session.get_peak(sample.index, ci)
                chrom = session.get_chromatogram(sample.index, ci)
                if chrom is None:
                    counts["missing_xic"] += 1
                    continue
                counts["result_trace_pairs"] += 1
                result = integrate_method(
                    chrom.times,
                    chrom.intensities,
                    stored.integration_parameters or compound.integration_parameters,
                )
                mismatch = []
                if not result.is_good:
                    counts["flagged_method"] += 1
                    mismatch = [issue.message for issue in result.issues]
                else:
                    counts["stored_valid"] += bool(stored.valid_integration)
                    counts["found"] += bool(result.peaks)
                    agrees = bool(result.peaks) == bool(stored.valid_integration)
                    counts["presence_match"] += agrees
                    if not agrees:
                        mismatch.append("Peak presence differs")
                    if (
                        result.peaks
                        and stored.valid_integration
                        and not stored.modified
                    ):
                        counts["compared_unmodified"] += 1
                        peak = result.peaks[0]
                        for name, actual, expected in (
                            ("area", peak.area * result.area_scale_factor, stored.area),
                            ("height", peak.height, stored.height),
                            ("noise", peak.noise, stored.noise),
                        ):
                            matches = math.isclose(
                                actual, expected, rel_tol=1e-9, abs_tol=1e-7
                            )
                            counts[name + "_match"] += matches
                            if not matches:
                                mismatch.append(
                                    f"{name}: replay={actual}, stored={expected}"
                                )
                if mismatch and len(examples) < 20:
                    examples.append(
                        dict(
                            compound_index=ci,
                            sample_index=sample.index,
                            differences=mismatch,
                        )
                    )
        issues = [issue.code for issue in session.read_issues]
    return dict(
        counts=dict(counts),
        examples=examples,
        read_issues=issues,
        source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("session", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(audit(args.session), indent=2)
    if args.output:
        args.output.write_text(result + "\n", encoding="utf-8")
    print(result)


if __name__ == "__main__":
    main()
