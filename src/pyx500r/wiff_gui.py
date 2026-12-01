"""WIFF2 GUI — native Windows viewer for SCIEX X500R acquisitions.

Provides:
* Open ``.wiff2`` files and browse samples/experiments.
* Extract and display extracted ion chromatograms (XIC) from TOF-MS data
  by specifying a target m/z and tolerance.  The MS1 experiment is
  auto-selected — no manual experiment picking required.
* Input a chemical formula and adduct/ionization to calculate the
  monoisotopic m/z automatically (requires ``pyteomics``).
* Automatically find all MS/MS (TOFMSMS) spectra whose precursor m/z
  matches the target within tolerance, and display their stick spectra.

Usage::

    x500rgui
    # or
    python -m pyx500r.wiff_gui

Dependencies: ``matplotlib``.  Optional: ``pyteomics`` for formula mass calculation.
"""

from __future__ import annotations

import csv
import heapq
import json
import queue
import re
import threading
import tkinter as tk
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from typing import Any

import numpy as np

# ── matplotlib with TkAgg backend ──────────────────────────────────────────
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from matplotlib.transforms import Bbox
from matplotlib.ticker import FuncFormatter, MaxNLocator

from pyx500r.centroid import centroid_spectrum
from pyx500r.reader import WiffReader
from pyx500r.models import Chromatogram, ExperimentInfo, SampleInfo, SpectrumData

# ── optional: formula mass calculation ───────────────────────────────────
try:
    from pyteomics import mass as _pyteomics_mass
    _HAS_PYTEOMICS = True
except ImportError:
    _pyteomics_mass = None  # type: ignore[assignment]
    _HAS_PYTEOMICS = False

# Known adducts/ionizations for positive and negative ion modes.
_ADDUCTS = {
    "H+": {
        "formula": "H+", "charge": 1, "composition": {"H": 1},
    },
    "Na+": {
        "formula": "Na+", "charge": 1, "composition": {"Na": 1},
    },
    "NH4+": {
        "formula": "NH4+", "charge": 1, "composition": {"N": 1, "H": 4},
    },
    "[M-H]-": {
        "formula": "-H", "charge": -1, "composition": {"H": -1},
    },
    "[M+Cl]-": {
        "formula": "Cl", "charge": -1, "composition": {"Cl": 1},
    },
    "[M+HCOO]-": {
        "formula": "HCOO", "charge": -1,
        "composition": {"C": 1, "H": 1, "O": 2},
    },
    "[M+CH3COO]-": {
        "formula": "CH3COO", "charge": -1,
        "composition": {"C": 2, "H": 3, "O": 2},
    },
    "[M+Na-2H]-": {
        "formula": "Na-2H", "charge": -1,
        "composition": {"Na": 1, "H": -2},
    },
    "[M+TFA-H]-": {
        "formula": "C2F3O2", "charge": -1,
        "composition": {"C": 2, "F": 3, "O": 2},
    },
}

_DATA_DIR = Path(__file__).resolve().parents[2] / "data"
_SPECTRA_DIR = _DATA_DIR / "spectra"
_DEFAULT_CSV_LIBRARY = _SPECTRA_DIR / "highresnps april 2026 shimadzu.csv"
_DEFAULT_CENTROIDED_LIBRARY = _DATA_DIR / "library_centroided.ndjson"

_ELECTRON_MASS = 0.000548579909065
_PROTON_MASS = 1.007276466621
_MONOISOTOPIC_MASS = {
    "H": 1.00782503223,
    "C": 12.0,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "Na": 22.989769282,
    "P": 30.97376199842,
    "S": 31.9720711744,
    "F": 18.99840316273,
    "Cl": 34.968852682,
    "Br": 78.9183376,
    "I": 126.9044719,
    "B": 11.00930536,
    "Si": 27.97692653465,
}
_HALOGENS = {"F", "Cl", "Br", "I"}
_FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def _resolve_json_library() -> Path:
    """Find library.json in cwd, cwd/data, or the project data dir."""
    candidates = [
        Path.cwd() / "library.json",
        Path.cwd() / "data" / "library.json",
        _DATA_DIR / "library.json",
    ]
    for path in candidates:
        if path.exists():
            return path
    # Return the project default (for writing/conversion) even if it doesn't exist yet
    return _DATA_DIR / "library.json"


def _resolve_centroided_library() -> Path:
    """Find library_centroided.ndjson in cwd, cwd/data, or project data dir."""
    candidates = [
        Path.cwd() / "library_centroided.ndjson",
        Path.cwd() / "data" / "library_centroided.ndjson",
        _DEFAULT_CENTROIDED_LIBRARY,
    ]
    for path in candidates:
        if path.exists():
            return path
    return _DEFAULT_CENTROIDED_LIBRARY

# ── helpers ────────────────────────────────────────────────────────────────


def _calculate_formula_mass(formula: str, adduct: str) -> float | None:
    """Calculate monoisotopic m/z with charged adduct/ionization masses.

    Returns None if pyteomics is not installed or the formula is invalid.
    """
    if not _HAS_PYTEOMICS:
        return None
    try:
        neutral_mass = _pyteomics_mass.calculate_mass(formula=formula)  # type: ignore[union-attr]
        adduct_info = _ADDUCTS[adduct]
        charge = int(adduct_info["charge"])
        adduct_mass = _charged_adduct_mass(adduct)
        return (neutral_mass + adduct_mass) / abs(charge)
    except Exception:
        return None


def _charged_adduct_mass(adduct_key: str) -> float:
    """Return charged adduct mass, including electron-mass correction."""
    adduct_info = _ADDUCTS[adduct_key]
    charge = int(adduct_info["charge"])
    composition = adduct_info["composition"]
    neutral_mass = sum(
        _MONOISOTOPIC_MASS[element] * int(count)
        for element, count in composition.items()
    )
    return neutral_mass - charge * _ELECTRON_MASS


def _compute_isotopic_distribution(
    formula: str, adduct_key: str,
) -> list[tuple[float, float]]:
    """Compute theoretical isotopic distribution for formula + adduct.

    Returns list of (m/z, relative_abundance_pct) sorted by m/z, where the
    monoisotopic peak is normalised to 100 %.  Peaks below 0.1 % are dropped.
    """
    if not _HAS_PYTEOMICS:
        return []
    try:
        charge = int(_ADDUCTS[adduct_key]["charge"])
        adduct_mass = _charged_adduct_mass(adduct_key)

        isotopologues = _pyteomics_mass.isotopologues(formula=formula)  # type: ignore[union-attr]
        result: list[tuple[float, float]] = []
        for composition in isotopologues:
            neutral_mass = _pyteomics_mass.calculate_mass(composition=composition)  # type: ignore[union-attr]
            mz_val = (neutral_mass + adduct_mass) / abs(charge)
            abund = _pyteomics_mass.isotopic_composition_abundance(  # type: ignore[union-attr]
                formula=formula, composition=composition,
            )
            if abund >= 0.001:  # drop < 0.1 %
                result.append((mz_val, abund * 100.0))
        # Normalise so the most abundant isotopologue = 100 %
        if result:
            max_abund = max(a for _, a in result)
            result = [(mz, a / max_abund * 100.0) for mz, a in result]
        return sorted(result, key=lambda x: x[0])
    except Exception:
        return []


def _ppm_to_da(mz: float, ppm: float) -> float:
    """Convert ppm tolerance at a given m/z to a ± Da half-window."""
    return mz * ppm * 1e-6


def _compact_sci(value: float) -> str:
    """Return compact scientific notation such as 3e5 for axis labels."""
    if not np.isfinite(value) or value == 0:
        return "0"
    mantissa, exponent = f"{value:.1e}".split("e")
    mantissa = mantissa.rstrip("0").rstrip(".")
    return f"{mantissa}e{int(exponent)}"


def _style_dense_axes(ax: Any, *, grid: bool = True) -> None:
    """Use compact margins/ticks suitable for embedded Tk plots."""
    ax.tick_params(axis="both", which="major", labelsize=8, pad=1)
    ax.title.set_size(9)
    if grid:
        ax.grid(True, axis="both", color="#d0d0d0", linewidth=0.45, alpha=0.8)
    for spine in ax.spines.values():
        spine.set_linewidth(0.6)


def _remove_artists(artists: list[Any]) -> None:
    for artist in artists:
        try:
            artist.remove()
        except Exception:
            pass


def _label_bbox(
    ax: Any,
    x: float,
    y: float,
    text: str,
    fontsize: float,
    rotation: float,
    *,
    ha: str = "center",
    va: str = "bottom",
) -> Bbox:
    """Estimate a text label bbox in display pixels for collision checks."""
    x_px, y_px = ax.transData.transform((x, y))
    dpi_scale = ax.figure.dpi / 72.0
    char_w = fontsize * 0.58 * dpi_scale
    char_h = fontsize * 1.15 * dpi_scale
    if rotation % 180:
        width = char_h * 1.4
        height = max(char_w * len(text), char_h)
    else:
        width = max(char_w * len(text), char_h)
        height = char_h * 1.4

    if ha == "left":
        x0 = x_px
    elif ha == "right":
        x0 = x_px - width
    else:
        x0 = x_px - width / 2

    if va == "center":
        y0 = y_px - height / 2
    elif va == "top":
        y0 = y_px - height
    else:
        y0 = y_px

    return Bbox.from_bounds(x0, y0, width, height)


def _place_peak_labels(
    ax: Any,
    mz: np.ndarray,
    rel: np.ndarray,
    *,
    label_for: Any,
    y_values: np.ndarray | None = None,
    threshold_pct: float = 2.0,
    max_labels: int | None = None,
    color: str = "#333333",
    fontsize: int = 7,
    rotation: int = 90,
) -> list[Any]:
    """Place peak labels above visible peaks, skipping labels that would overlap."""
    if mz.size == 0 or rel.size == 0:
        return []
    y = rel if y_values is None else y_values

    x_lo, x_hi = ax.get_xlim()
    y_lo, y_hi = ax.get_ylim()
    visible = (mz >= x_lo) & (mz <= x_hi) & (rel >= threshold_pct) & (y > max(y_lo, 0))
    if not visible.any():
        return []

    candidates = np.flatnonzero(visible)
    candidates = candidates[np.argsort(rel[candidates])[::-1]]
    if max_labels is not None:
        candidates = candidates[:max_labels]

    y_span = max(y_hi - y_lo, 1.0)
    y_pad = max(y_span * 0.025, 1.0)
    axes_bbox = ax.bbox.padded(-2)
    accepted: list[Bbox] = []
    artists: list[Any] = []

    for idx in candidates:
        label = label_for(idx)
        x = float(mz[idx])
        peak_y = float(y[idx])
        y_text = min(peak_y + y_pad, y_hi - y_pad)

        x_px, y_px = ax.transData.transform((x, min(max(peak_y, y_lo), y_hi)))
        right_x = ax.transData.inverted().transform((x_px + 5, y_px))[0]
        left_x = ax.transData.inverted().transform((x_px - 5, y_px))[0]
        attempts = [
            (x, y_text, rotation, "center", "bottom"),
            (right_x, min(max(peak_y, y_lo), y_hi), 0, "left", "center"),
            (left_x, min(max(peak_y, y_lo), y_hi), 0, "right", "center"),
        ]

        for lx, ly, lrot, ha, va in attempts:
            bbox = _label_bbox(ax, lx, ly, label, fontsize, lrot, ha=ha, va=va)
            if not axes_bbox.contains(bbox.x0, bbox.y0) or not axes_bbox.contains(bbox.x1, bbox.y1):
                continue
            padded = bbox.padded(2)
            if any(padded.overlaps(existing) for existing in accepted):
                continue

            artist = ax.text(
                lx, ly, label,
                ha=ha, va=va, fontsize=fontsize, rotation=lrot,
                color=color, clip_on=True,
            )
            artists.append(artist)
            accepted.append(padded)
            break

    return artists


class _ExtractionCancelled(Exception):
    """Raised internally when the user cancels a running extraction."""


def _sum_sorted_window(mz_arr: np.ndarray, int_arr: np.ndarray, mz_lo: float, mz_hi: float) -> float:
    """Sum intensities in a sorted m/z half-open index window."""
    if mz_arr.size == 0:
        return 0.0
    lo = int(np.searchsorted(mz_arr, mz_lo, side="left"))
    hi = int(np.searchsorted(mz_arr, mz_hi, side="right"))
    if hi <= lo:
        return 0.0
    return float(int_arr[lo:hi].sum())


def _extract_xic_from_ms1(
    reader: WiffReader,
    sample_index: int,
    ms1_experiment_index: int,
    target_mz: float,
    mz_tolerance_da: float,
    rt_start: float | None = None,
    rt_end: float | None = None,
    progress_cb: Callable[[int, int], None] | None = None,
    cancel_event: threading.Event | None = None,
) -> Chromatogram | None:
    """Extract an XIC by summing intensities in the m/z window for every MS1 cycle."""
    mz_lo = target_mz - mz_tolerance_da
    mz_hi = target_mz + mz_tolerance_da

    try:
        cycle_times = reader.get_cycle_times(sample_index, ms1_experiment_index)
    except Exception:
        return None
    if not cycle_times:
        return None

    reader.prefetch_experiment(sample_index, ms1_experiment_index)

    times: list[float] = []
    intensities: list[float] = []
    total = len(cycle_times)

    for cycle in range(total):
        if cancel_event is not None and cancel_event.is_set():
            raise _ExtractionCancelled
        t = cycle_times[cycle]
        if rt_start is not None and t < rt_start:
            continue
        if rt_end is not None and t > rt_end:
            continue
        try:
            spec = reader.get_spectrum(
                sample_index, ms1_experiment_index, cycle,
                centroid=False, return_arrays=True,
            )
        except Exception:
            continue
        mz_arr = np.asarray(spec.mz)
        int_arr = np.asarray(spec.intensities)
        total_int = _sum_sorted_window(mz_arr, int_arr, mz_lo, mz_hi)
        times.append(t)
        intensities.append(total_int)
        if progress_cb is not None:
            progress_cb(cycle + 1, total)

    if not times:
        return None
    return Chromatogram(
        times=times,
        intensities=intensities,
        experiment_index=ms1_experiment_index,
        ms_level=1,
    )


@dataclass
class _MsMsMatch:
    """A single MS/MS spectrum whose precursor matches the target m/z."""
    experiment_index: int
    cycle_index: int
    scan_time: float
    precursor_mz: float
    tic_50_parent: float  # total ion current in [50, precursor_mz]


@dataclass
class _ExtractionResult:
    """Completed XIC extraction and MS/MS match payload."""
    xic: Chromatogram | None
    msms_matches: list[_MsMsMatch]
    target_mz: float
    tol_da: float
    ms1_idx: int


@dataclass
class _LibraryHit:
    """One matchms library search hit."""
    rank: int
    name: str
    formula: str
    database_id: str
    precursor_mz: float
    score: float
    matches: int
    num_peaks: int
    mz: np.ndarray
    intensity: np.ndarray


@dataclass
class _LibrarySearchIndex:
    """Flattened MS/MS library entries sorted by precursor m/z."""
    entries: list[dict[str, Any]]
    precursor_mz: np.ndarray
    source_name: str


@dataclass(frozen=True)
class _FormulaCandidate:
    """One possible fragment formula assignment for a peak."""
    formula: str
    ion_label: str
    mz: float
    ppm_error: float
    dbe: float | None


def _float_or_none(value: str | None) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _parse_formula_counts(formula: str) -> dict[str, int] | None:
    """Parse a simple chemical formula such as C17H21NO4 into element counts."""
    formula = formula.strip()
    if not formula:
        return None
    counts: dict[str, int] = {}
    pos = 0
    for match in _FORMULA_RE.finditer(formula):
        if match.start() != pos:
            return None
        element, count_text = match.groups()
        if element not in _MONOISOTOPIC_MASS:
            return None
        count = int(count_text) if count_text else 1
        if count <= 0:
            return None
        counts[element] = counts.get(element, 0) + count
        pos = match.end()
    if pos != len(formula) or not counts:
        return None
    return counts


def _format_formula_counts(counts: dict[str, int]) -> str:
    """Return a compact Hill-style formula string."""
    elements: list[str] = []
    if counts.get("C", 0) > 0:
        elements.append("C")
    if counts.get("H", 0) > 0:
        elements.append("H")
    elements.extend(sorted(e for e, n in counts.items() if n > 0 and e not in {"C", "H"}))
    return "".join(f"{element}{counts[element] if counts[element] != 1 else ''}" for element in elements)


def _add_formula_counts(base: dict[str, int], added: dict[str, int]) -> dict[str, int]:
    counts = dict(base)
    for element, count in added.items():
        counts[element] = counts.get(element, 0) + count
    return {element: count for element, count in counts.items() if count > 0}


def _same_formula_counts(left: dict[str, int], right: dict[str, int]) -> bool:
    return {
        element: count for element, count in left.items() if count > 0
    } == {
        element: count for element, count in right.items() if count > 0
    }


def _formula_dbe(counts: dict[str, int]) -> float | None:
    """Return double-bond equivalent for CHN-halogen formulas."""
    carbon = counts.get("C", 0)
    if carbon == 0:
        return None
    hydrogen = counts.get("H", 0)
    nitrogen = counts.get("N", 0)
    halogens = sum(counts.get(element, 0) for element in _HALOGENS)
    return carbon - (hydrogen + halogens) / 2.0 + nitrogen / 2.0 + 1.0


def _dbe_penalty(dbe: float | None) -> float:
    if dbe is None:
        return 0.5
    if dbe < -0.5:
        return 20.0 + abs(dbe)
    nearest_half = round(dbe * 2.0) / 2.0
    return abs(dbe - nearest_half) * 2.0


def _fragment_formula_candidates(
    parent_counts: dict[str, int],
    observed_mz: float,
    *,
    ppm_tolerance: float = 10.0,
    top_n: int = 3,
) -> list[_FormulaCandidate]:
    """Find plausible [fragment+H]+ formulas constrained by the parent formula."""
    if observed_mz <= _PROTON_MASS:
        return []

    neutral_target = observed_mz - _PROTON_MASS
    abs_tol = observed_mz * ppm_tolerance * 1e-6
    h_max = parent_counts.get("H", 0)
    non_h_elements = sorted(e for e in parent_counts if e != "H")
    candidates: list[_FormulaCandidate] = []

    def _walk(index: int, partial: dict[str, int], mass_without_h: float) -> None:
        if mass_without_h - abs_tol > neutral_target:
            return
        if index == len(non_h_elements):
            remaining = neutral_target - mass_without_h
            h_estimate = int(round(remaining / _MONOISOTOPIC_MASS["H"])) if h_max else 0
            for h_count in range(max(0, h_estimate - 2), min(h_max, h_estimate + 2) + 1):
                counts = {element: count for element, count in partial.items() if count > 0}
                if h_count:
                    counts["H"] = h_count
                if not counts:
                    continue
                neutral_mass = mass_without_h + h_count * _MONOISOTOPIC_MASS["H"]
                candidate_mz = neutral_mass + _PROTON_MASS
                if abs(candidate_mz - observed_mz) > abs_tol:
                    continue
                dbe = _formula_dbe(counts)
                if dbe is not None and dbe < -0.5:
                    continue
                formula = _format_formula_counts(counts)
                if _same_formula_counts(counts, parent_counts):
                    ion_label = "[M+H]+"
                else:
                    ion_label = f"{_format_formula_counts(_add_formula_counts(counts, {'H': 1}))}+"
                ppm_error = (candidate_mz - observed_mz) / observed_mz * 1e6
                candidates.append(_FormulaCandidate(formula, ion_label, candidate_mz, ppm_error, dbe))
            return

        element = non_h_elements[index]
        element_mass = _MONOISOTOPIC_MASS[element]
        for count in range(parent_counts[element] + 1):
            if count:
                partial[element] = count
            else:
                partial.pop(element, None)
            _walk(index + 1, partial, mass_without_h + count * element_mass)
        partial.pop(element, None)

    _walk(0, {}, 0.0)
    candidates.sort(key=lambda c: (abs(c.ppm_error) + _dbe_penalty(c.dbe), abs(c.ppm_error), c.formula))
    return candidates[:top_n]


def _top_peak_indices(mz: np.ndarray, intensities: np.ndarray, *, top_n: int = 20) -> np.ndarray:
    count = min(mz.size, intensities.size)
    if count == 0:
        return np.array([], dtype=np.int64)
    finite = np.isfinite(mz[:count]) & np.isfinite(intensities[:count])
    valid = np.flatnonzero(finite)
    if valid.size == 0:
        return valid
    top = valid[np.argsort(intensities[valid])[::-1][:top_n]]
    return top[np.argsort(mz[top])]


def _formula_labels_for_peaks(
    mz: np.ndarray,
    intensities: np.ndarray,
    parent_formula: str,
    *,
    ppm_tolerance: float = 10.0,
    top_n_peaks: int = 20,
) -> dict[int, str]:
    parent_counts = _parse_formula_counts(parent_formula)
    if parent_counts is None:
        return {}

    labels: dict[int, str] = {}
    for idx in _top_peak_indices(mz, intensities, top_n=top_n_peaks):
        candidates = _fragment_formula_candidates(
            parent_counts,
            float(mz[idx]),
            ppm_tolerance=ppm_tolerance,
            top_n=1,
        )
        if candidates:
            best = candidates[0]
            labels[int(idx)] = f"{best.ion_label} ({best.ppm_error:+.1f} ppm)"
    return labels


def _format_msms_peak_text(spec: SpectrumData) -> str:
    """Format the top 20 MS/MS peaks as two space-separated columns."""
    mz = np.asarray(spec.mz, dtype=np.float64)
    intensities = np.asarray(spec.intensities, dtype=np.float64)
    if not spec.centroided:
        mz, intensities = centroid_spectrum(mz, intensities, return_arrays=True)
    if mz.size == 0 or intensities.size == 0:
        return ""

    count = min(mz.size, intensities.size)
    finite = np.isfinite(mz[:count]) & np.isfinite(intensities[:count])
    mz = mz[:count][finite]
    intensities = intensities[:count][finite]
    if mz.size == 0:
        return ""

    top = _top_peak_indices(mz, intensities, top_n=20)
    return "\n".join(
        f"{mass:.6f} {intensity:.6g}"
        for mass, intensity in zip(mz[top], intensities[top])
    )


def _csv_row_to_matchms_json(row: dict[str, str]) -> dict[str, Any] | None:
    peaks: list[list[float]] = []
    for idx in range(1, 8):
        mz = _float_or_none(row.get(f"m/z {idx}"))
        intensity = _float_or_none(row.get(f"Intensity {idx}"))
        if mz is None or intensity is None or intensity <= 0:
            continue
        peaks.append([mz, intensity])
    if not peaks:
        return None
    peaks.sort(key=lambda item: item[0])

    precursor_mz = _float_or_none(row.get("Precursor m/z"))
    metadata: dict[str, Any] = {
        "compound_name": row.get("Compound Name", "").strip(),
        "formula": row.get("Formula", "").strip(),
        "precursor_mz": precursor_mz or 0.0,
        "ionmode": row.get("Polarity", "").strip().lower(),
        "adduct": row.get("Precursor Ion", "").strip(),
        "smiles": row.get("SMILES", "").strip(),
        "inchi": row.get("InChI", "").strip(),
        "database_id": row.get("Comment", "").strip(),
        "compound_class": row.get("Class", "").strip(),
        "theory_mw": _float_or_none(row.get("Theory MW")) or 0.0,
        "retention_time": _float_or_none(row.get("RT")) or 0.0,
        "collision_gas_voltage": _float_or_none(row.get("Collision Gas Vol.")) or 0.0,
        "peaks_json": peaks,
    }
    if row.get("CAS #"):
        metadata["cas"] = row["CAS #"].strip()
    return metadata


def _convert_csv_to_matchms_json(csv_path: Path, json_path: Path) -> int:
    """Convert the Shimadzu CSV library into MatchMS JSON."""
    spectra: list[dict[str, Any]] = []
    with csv_path.open("r", newline="", encoding="utf-8-sig", errors="replace") as handle:
        for row in csv.DictReader(handle):
            item = _csv_row_to_matchms_json(row)
            if item is not None:
                spectra.append(item)
    json_path.parent.mkdir(parents=True, exist_ok=True)
    with json_path.open("w", encoding="utf-8") as handle:
        json.dump(spectra, handle, ensure_ascii=False, separators=(",", ":"))
    return len(spectra)


def _ensure_matchms_json_library(csv_path: Path, json_path: Path) -> None:
    if not csv_path.exists():
        raise FileNotFoundError(f"CSV library not found: {csv_path}")
    if (
        not json_path.exists()
        or json_path.stat().st_mtime < csv_path.stat().st_mtime
    ):
        _convert_csv_to_matchms_json(csv_path, json_path)


def _prepare_library_entry(
    *,
    name: str,
    formula: str,
    database_id: str,
    precursor_mz: float,
    ionmode: str,
    mz: np.ndarray,
    intensity: np.ndarray,
) -> dict[str, Any] | None:
    if mz.size == 0 or intensity.size == 0 or mz.size != intensity.size:
        return None
    mask = np.isfinite(mz) & np.isfinite(intensity) & (intensity > 0)
    if not np.any(mask):
        return None
    mz = np.asarray(mz[mask], dtype=np.float64)
    intensity = np.asarray(intensity[mask], dtype=np.float64)
    order = np.argsort(mz)
    mz = mz[order]
    intensity = intensity[order]
    norm = float(np.linalg.norm(intensity))
    if norm <= 0:
        return None
    return {
        "name": name,
        "formula": formula,
        "database_id": database_id,
        "precursor_mz": precursor_mz,
        "ionmode": ionmode,
        "mz": mz,
        "intensity": intensity,
        "intensity_norm": intensity / norm,
        "num_peaks": int(len(mz)),
    }


def _build_library_index(entries: list[dict[str, Any]], source_name: str) -> _LibrarySearchIndex:
    entries.sort(key=lambda entry: float(entry.get("precursor_mz") or 0.0))
    precursor_mz = np.array(
        [float(entry.get("precursor_mz") or 0.0) for entry in entries],
        dtype=np.float64,
    )
    return _LibrarySearchIndex(entries=entries, precursor_mz=precursor_mz, source_name=source_name)


def _load_matchms_json_library(path: Path) -> _LibrarySearchIndex:
    with path.open("r", encoding="utf-8") as handle:
        raw = json.load(handle)
    library: list[dict[str, Any]] = []
    for item in raw:
        peaks = item.get("peaks_json", [])
        if not peaks:
            continue
        mz = np.array([float(p[0]) for p in peaks], dtype=np.float64)
        intensity = np.array([float(p[1]) for p in peaks], dtype=np.float64)
        entry = _prepare_library_entry(
            name=str(item.get("compound_name") or item.get("name") or ""),
            formula=str(item.get("formula") or ""),
            database_id=str(item.get("database_id") or ""),
            precursor_mz=float(item.get("precursor_mz") or 0.0),
            ionmode=str(item.get("ionmode") or ""),
            mz=mz,
            intensity=intensity,
        )
        if entry is not None:
            library.append(entry)
    return _build_library_index(library, path.name)


def _load_centroided_ndjson_library(path: Path) -> _LibrarySearchIndex:
    library: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            item = json.loads(line)
            compound_name = str(item.get("name") or item.get("identifier") or "")
            formula = str(item.get("formula") or "")
            database_id = str(item.get("identifier") or item.get("id") or "")
            for spectrum in item.get("spectra") or []:
                mz_values = spectrum.get("mz") or []
                intensity_values = spectrum.get("intensity") or []
                if not mz_values or not intensity_values:
                    continue
                entry = _prepare_library_entry(
                    name=compound_name,
                    formula=formula,
                    database_id=database_id or str(spectrum.get("id") or ""),
                    precursor_mz=float(spectrum.get("precursor_mz") or 0.0),
                    ionmode=str(spectrum.get("polarity") or ""),
                    mz=np.asarray(mz_values, dtype=np.float64),
                    intensity=np.asarray(intensity_values, dtype=np.float64),
                )
                if entry is not None:
                    library.append(entry)
    return _build_library_index(library, path.name)


def _cosine_greedy_score(
    query_mz: np.ndarray,
    query_intensity_norm: np.ndarray,
    ref_mz: np.ndarray,
    ref_intensity_norm: np.ndarray,
    tolerance_da: float,
) -> tuple[float, int]:
    """Return MatchMS-like greedy cosine score and matched peak count."""
    pairs: list[tuple[float, int, int]] = []
    for qi, mz in enumerate(query_mz):
        start = int(np.searchsorted(ref_mz, mz - tolerance_da, side="left"))
        stop = int(np.searchsorted(ref_mz, mz + tolerance_da, side="right"))
        for ri in range(start, stop):
            pairs.append((
                float(query_intensity_norm[qi] * ref_intensity_norm[ri]),
                qi,
                ri,
            ))

    if not pairs:
        return 0.0, 0

    pairs.sort(reverse=True)
    used_query: set[int] = set()
    used_ref: set[int] = set()
    score = 0.0
    matches = 0
    for contribution, qi, ri in pairs:
        if qi in used_query or ri in used_ref:
            continue
        used_query.add(qi)
        used_ref.add(ri)
        score += contribution
        matches += 1

    return min(score, 1.0), matches


def _search_json_library_with_matchms(
    query_mz: np.ndarray,
    query_intensity: np.ndarray,
    library: _LibrarySearchIndex,
    *,
    precursor_mz: float | None = None,
    precursor_ppm: float = 50.0,
    tolerance_da: float = 0.02,
    top_n: int = 10,
) -> list[_LibraryHit]:
    """Search a centroided MS/MS peak list against MatchMS-style JSON entries."""
    if query_mz.size == 0 or query_intensity.size == 0:
        return []

    query_mz = np.asarray(query_mz, dtype=np.float64)
    query_intensity = np.asarray(query_intensity, dtype=np.float64)
    order = np.argsort(query_mz)
    query_mz = query_mz[order]
    query_intensity = query_intensity[order]
    query_norm = float(np.linalg.norm(query_intensity))
    if query_norm <= 0:
        return []
    query_intensity_norm = query_intensity / query_norm

    scored: list[tuple[float, int, dict[str, Any]]] = []
    precursor_tol = (
        precursor_mz * precursor_ppm * 1e-6
        if precursor_mz is not None and precursor_mz > 0
        else None
    )

    if precursor_tol is not None:
        lo = float(precursor_mz - precursor_tol)
        hi = float(precursor_mz + precursor_tol)
        start = int(np.searchsorted(library.precursor_mz, lo, side="left"))
        stop = int(np.searchsorted(library.precursor_mz, hi, side="right"))
        candidates = library.entries[start:stop]
    else:
        candidates = library.entries

    for entry in candidates:
        ref_precursor = float(entry.get("precursor_mz") or 0.0)
        if precursor_tol is not None and ref_precursor <= 0:
            continue

        score, matches = _cosine_greedy_score(
            query_mz,
            query_intensity_norm,
            np.asarray(entry["mz"], dtype=np.float64),
            np.asarray(entry["intensity_norm"], dtype=np.float64),
            tolerance_da,
        )
        if score > 0 and matches > 0:
            scored.append((score, matches, entry))

    scored = heapq.nlargest(top_n, scored, key=lambda item: (item[0], item[1]))
    hits: list[_LibraryHit] = []
    for rank, (score, matches, entry) in enumerate(scored, start=1):
        hits.append(_LibraryHit(
            rank=rank,
            name=str(entry.get("name", "")),
            formula=str(entry.get("formula", "")),
            database_id=str(entry.get("database_id", "")),
            precursor_mz=float(entry.get("precursor_mz") or 0.0),
            score=score,
            matches=matches,
            num_peaks=int(entry.get("num_peaks", len(entry.get("mz", [])))),
            mz=np.asarray(entry.get("mz", []), dtype=np.float64),
            intensity=np.asarray(entry.get("intensity", []), dtype=np.float64),
        ))
    return hits


def _find_matching_msms(
    reader: WiffReader,
    sample_index: int,
    experiments: list[ExperimentInfo],
    target_mz: float,
    tol_da: float,
    cancel_event: threading.Event | None = None,
) -> list[_MsMsMatch]:
    """Find all MS/MS spectra whose precursor m/z falls within the window."""
    mz_lo = target_mz - tol_da
    mz_hi = target_mz + tol_da
    matches: list[_MsMsMatch] = []

    for exp in experiments:
        if exp.ms_level < 2:
            continue
        # Prefetch scan-item metadata in one batch (avoids per-cycle SQLite queries)
        try:
            reader.prefetch_experiment(sample_index, exp.index)
        except Exception:
            continue
        for ci in reader.get_cycle_indices(sample_index, exp.index):
            if cancel_event is not None and cancel_event.is_set():
                raise _ExtractionCancelled
            row = reader._prefetch_cache.get((sample_index, exp.index, ci))
            if row is None:
                continue
            precursor_mz = reader._precursor_mz(row)
            if precursor_mz is not None and mz_lo <= precursor_mz <= mz_hi:
                # Compute TIC in [50, precursor_mz] range
                tic = 0.0
                try:
                    spec = reader.get_spectrum(
                        sample_index, exp.index, ci,
                        centroid=False, return_arrays=True,
                    )
                    mz_arr = np.asarray(spec.mz)
                    int_arr = np.asarray(spec.intensities)
                    tic = _sum_sorted_window(mz_arr, int_arr, 50.0, precursor_mz)
                except Exception:
                    pass
                matches.append(_MsMsMatch(
                    experiment_index=exp.index,
                    cycle_index=ci,
                    scan_time=float(row["retentionTime"]),
                    precursor_mz=precursor_mz,
                    tic_50_parent=tic,
                ))
    # Sort by retention time (ascending)
    matches.sort(key=lambda m: m.scan_time)
    return matches


# ── main window ────────────────────────────────────────────────────────────


class WiffGuiApp(tk.Tk):
    """Native Windows GUI for browsing WIFF2 TOF-MS and MS/MS data."""

    def __init__(self) -> None:
        super().__init__()
        self.title("pyx500r — WIFF2 Viewer")
        self.geometry("1280x860")
        self.minsize(960, 700)

        # ── state ──
        self._reader: WiffReader | None = None
        self._current_path: Path | None = None
        self._file_label_var = tk.StringVar(value="No file opened")
        self._samples: list[SampleInfo] = []
        self._experiments: list[ExperimentInfo] = []
        self._current_sample_idx = 0
        self._current_xic: Chromatogram | None = None
        self._current_msms_spectrum: SpectrumData | None = None
        self._current_target_mz: float = 0.0
        self._current_ms1_idx: int = 0
        self._current_formula: str = ""
        self._current_adduct: str = "H+"
        self._xic_click_cid: int | None = None  # matplotlib event connection id
        self._iso_xlim_cid: int | None = None
        self._iso_ylim_cid: int | None = None
        self._iso_label_artists: list[Any] = []
        self._iso_label_data: tuple[np.ndarray, np.ndarray] | None = None
        self._msms_label_data: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None
        self._msms_formula_labels: dict[int, str] = {}
        self._msms_plot_data: dict[str, Any] | None = None
        self._msms_peak_hitboxes: list[dict[str, Any]] = []
        self._msms_last_tooltip_hit: dict[str, Any] | None = None
        self._msms_tooltip_bbox: tuple[float, float, float, float] | None = None
        self._msms_tooltip_text: str = ""
        self._msms_title_var = tk.StringVar(value="MS/MS Spectrum (select from left panel)")
        self._extraction_queue: queue.Queue[tuple[str, Any]] | None = None
        self._extraction_thread: threading.Thread | None = None
        self._extraction_cancel_event: threading.Event | None = None
        self._library_queue: queue.Queue[tuple[str, Any]] | None = None
        self._library_thread: threading.Thread | None = None
        self._json_library_cache: _LibrarySearchIndex | None = None
        self._library_hits_by_iid: dict[str, _LibraryHit] = {}
        self._current_library_hit: _LibraryHit | None = None

        # ── build UI ──
        self._build_menu()
        self._build_ui()

        # Keyboard shortcuts
        self.bind("<Control-o>", lambda _e: self._open_file())
        self.protocol("WM_DELETE_WINDOW", self._on_close)

    # ── menu ──────────────────────────────────────────────────────────────
    def _build_menu(self) -> None:
        menubar = tk.Menu(self)
        self.config(menu=menubar)

        file_menu = tk.Menu(menubar, tearoff=0)
        file_menu.add_command(label="Open WIFF2…", command=self._open_file, accelerator="Ctrl+O")
        file_menu.add_separator()
        file_menu.add_command(label="Exit", command=self._on_close)
        menubar.add_cascade(label="File", menu=file_menu)

        help_menu = tk.Menu(menubar, tearoff=0)
        help_menu.add_command(label="About", command=self._show_about)
        menubar.add_cascade(label="Help", menu=help_menu)

    # ── main layout ───────────────────────────────────────────────────────
    def _build_ui(self) -> None:
        # ── top toolbar ──
        toolbar = ttk.Frame(self, padding=4)
        toolbar.pack(side=tk.TOP, fill=tk.X)

        ttk.Button(toolbar, text="Open WIFF2…", command=self._open_file).pack(
            side=tk.LEFT, padx=(0, 8),
        )
        ttk.Label(toolbar, textvariable=self._file_label_var, foreground="#555").pack(
            side=tk.LEFT,
        )

        # ── main paned window ──
        paned = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
        paned.pack(side=tk.TOP, fill=tk.BOTH, expand=True, padx=4, pady=(0, 4))

        # Left panel
        left = ttk.Frame(paned, width=340)
        paned.add(left, weight=0)

        # Right panel — vertical stack (XIC top, MS/MS bottom)
        right = ttk.Frame(paned)
        paned.add(right, weight=1)

        self._build_left_panel(left)
        self._build_right_panel(right)

        # ── status bar ──
        self._status_var = tk.StringVar(value="Ready")
        status = ttk.Label(
            self, textvariable=self._status_var,
            relief=tk.SUNKEN, anchor=tk.W, padding=(4, 2),
        )
        status.pack(side=tk.BOTTOM, fill=tk.X)

    # ── left panel ────────────────────────────────────────────────────────
    def _build_left_panel(self, parent: ttk.Frame) -> None:
        # Formula → mass calculator
        formula_frame = ttk.LabelFrame(parent, text="Formula → m/z (optional, needs pyteomics)", padding=4)
        formula_frame.pack(fill=tk.X, padx=2, pady=(2, 4))

        frow1 = ttk.Frame(formula_frame)
        frow1.pack(fill=tk.X, pady=(0, 2))
        ttk.Label(frow1, text="Formula:").pack(side=tk.LEFT)
        self._formula_var = tk.StringVar(value="")
        self._formula_entry = ttk.Entry(frow1, textvariable=self._formula_var, width=14)
        self._formula_entry.pack(side=tk.LEFT, padx=(4, 8))
        ttk.Label(frow1, text="Adduct:").pack(side=tk.LEFT)
        self._adduct_var = tk.StringVar(value="H+")
        self._adduct_combo = ttk.Combobox(
            frow1, textvariable=self._adduct_var, state="readonly",
            values=list(_ADDUCTS.keys()), width=12,
        )
        self._adduct_combo.pack(side=tk.LEFT, padx=(4, 8))
        self._calc_btn = ttk.Button(
            frow1, text="→ m/z", command=self._on_calculate_formula,
        )
        self._calc_btn.pack(side=tk.LEFT)

        # Mass search
        search_frame = ttk.LabelFrame(parent, text="Extract XIC (auto TOF-MS → find MS/MS)", padding=4)
        search_frame.pack(fill=tk.X, padx=2, pady=(0, 4))

        row1 = ttk.Frame(search_frame)
        row1.pack(fill=tk.X, pady=(0, 2))
        ttk.Label(row1, text="Target m/z:").pack(side=tk.LEFT)
        self._mass_var = tk.StringVar(value="")
        self._mass_entry = ttk.Entry(row1, textvariable=self._mass_var, width=12)
        self._mass_entry.pack(side=tk.LEFT, padx=(4, 8))
        ttk.Label(row1, text="Tol (±ppm):").pack(side=tk.LEFT)
        self._tol_var = tk.StringVar(value="10")
        self._tol_entry = ttk.Entry(row1, textvariable=self._tol_var, width=6)
        self._tol_entry.pack(side=tk.LEFT, padx=(4, 0))

        row2 = ttk.Frame(search_frame)
        row2.pack(fill=tk.X)
        self._extract_btn = ttk.Button(
            row2, text="Extract XIC + Find MS/MS",
            command=self._extract_xic, state=tk.DISABLED,
        )
        self._extract_btn.pack(side=tk.LEFT)
        self._cancel_btn = ttk.Button(
            row2, text="Cancel", command=self._cancel_extraction, state=tk.DISABLED,
        )
        self._cancel_btn.pack(side=tk.LEFT, padx=(4, 0))

        # Progress bar
        self._progress = ttk.Progressbar(search_frame, mode="determinate")
        self._progress.pack(fill=tk.X, pady=(4, 0))

        # MS/MS match list
        msms_frame = ttk.LabelFrame(parent, text="Matching MS/MS Spectra", padding=4)
        msms_frame.pack(fill=tk.BOTH, expand=True, padx=2, pady=(0, 4))

        self._msms_tree = ttk.Treeview(
            msms_frame, columns=("time", "precursor", "tic"),
            show="headings", selectmode="browse", height=8,
        )
        self._msms_tree.heading("time", text="RT (min)")
        self._msms_tree.heading("precursor", text="Precursor m/z")
        self._msms_tree.heading("tic", text="TIC (50→prec)")
        self._msms_tree.column("time", width=65, anchor=tk.CENTER)
        self._msms_tree.column("precursor", width=100, anchor=tk.CENTER)
        self._msms_tree.column("tic", width=90, anchor=tk.CENTER)
        self._msms_tree.pack(fill=tk.BOTH, expand=True)
        self._msms_tree.bind("<<TreeviewSelect>>", self._on_msms_selected)

        lib_frame = ttk.LabelFrame(parent, text="HighResNPS Library Search", padding=4)
        lib_frame.pack(fill=tk.BOTH, expand=True, padx=2, pady=(0, 4))

        lib_row = ttk.Frame(lib_frame)
        lib_row.pack(fill=tk.X, pady=(0, 4))
        self._library_btn = ttk.Button(
            lib_row, text="LibSearch",
            command=self._search_current_msms_library, state=tk.DISABLED,
        )
        self._library_btn.pack(side=tk.LEFT)
        self._spectrum_text_btn = ttk.Button(
            lib_row, text="MS/MS Text",
            command=self._show_current_msms_text, state=tk.DISABLED,
        )
        self._spectrum_text_btn.pack(side=tk.LEFT, padx=(4, 0))
        self._formula_annotate_btn = ttk.Button(
            lib_row, text="Annotate Formulas",
            command=self._annotate_current_msms_formulas, state=tk.DISABLED,
        )
        self._formula_annotate_btn.pack(side=tk.LEFT, padx=(4, 0))

        self._library_tree = ttk.Treeview(
            lib_frame, columns=("score", "matches", "precursor", "formula"),
            show="tree headings", selectmode="browse", height=7,
        )
        self._library_tree.heading("#0", text="Hit")
        self._library_tree.heading("score", text="Score")
        self._library_tree.heading("matches", text="Peaks")
        self._library_tree.heading("precursor", text="Prec.")
        self._library_tree.heading("formula", text="Formula")
        self._library_tree.column("#0", width=130, minwidth=110)
        self._library_tree.column("score", width=55, anchor=tk.CENTER)
        self._library_tree.column("matches", width=45, anchor=tk.CENTER)
        self._library_tree.column("precursor", width=70, anchor=tk.CENTER)
        self._library_tree.column("formula", width=75, anchor=tk.CENTER)
        self._library_tree.pack(fill=tk.BOTH, expand=True)
        self._library_tree.bind("<<TreeviewSelect>>", self._on_library_hit_selected)

    # ── right panel (vertical stack: XIC top, MS/MS bottom) ───────────────
    def _build_right_panel(self, parent: ttk.Frame) -> None:
        # Split the right panel vertically with a PanedWindow
        self._right_pane = ttk.PanedWindow(parent, orient=tk.VERTICAL)
        self._right_pane.pack(fill=tk.BOTH, expand=True)

        # ── XIC + isotope (top, split 70/30) ──
        xic_frame = ttk.Frame(self._right_pane)
        self._right_pane.add(xic_frame, weight=1)

        xic_hpane = ttk.PanedWindow(xic_frame, orient=tk.HORIZONTAL)
        xic_hpane.pack(fill=tk.BOTH, expand=True)

        # XIC plot (70%)
        xic_plot_frame = ttk.Frame(xic_hpane)
        xic_hpane.add(xic_plot_frame, weight=7)

        self._xic_fig = Figure(figsize=(6, 3.5), dpi=100)
        self._xic_ax = self._xic_fig.add_subplot(111)
        self._xic_ax.set_title("Extracted Ion Chromatogram (TOF-MS)")
        _style_dense_axes(self._xic_ax)
        self._xic_fig.subplots_adjust(left=0.055, right=0.985, bottom=0.08, top=0.9)

        self._xic_canvas = FigureCanvasTkAgg(self._xic_fig, xic_plot_frame)
        self._xic_canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self._xic_toolbar = NavigationToolbar2Tk(self._xic_canvas, xic_plot_frame)
        self._xic_toolbar.update()

        # Isotope pattern at clicked RT (30%)
        iso_frame = ttk.Frame(xic_hpane, padding=2)
        xic_hpane.add(iso_frame, weight=3)

        self._iso_fig = Figure(figsize=(3, 3.5), dpi=100)
        self._iso_ax = self._iso_fig.add_subplot(111)
        self._iso_ax.set_xlabel("m/z")
        self._iso_ax.set_title("Click XIC to view isotope pattern")
        _style_dense_axes(self._iso_ax)
        self._iso_fig.subplots_adjust(left=0.12, right=0.985, bottom=0.12, top=0.9)

        self._iso_canvas = FigureCanvasTkAgg(self._iso_fig, iso_frame)
        self._iso_canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self._iso_toolbar = NavigationToolbar2Tk(self._iso_canvas, iso_frame)
        self._iso_toolbar.update()

        # ── MS/MS (bottom) ──
        msms_frame = ttk.Frame(self._right_pane)
        self._right_pane.add(msms_frame, weight=1)

        ttk.Label(msms_frame, textvariable=self._msms_title_var, anchor=tk.W).pack(
            side=tk.TOP, fill=tk.X, padx=4, pady=(2, 0),
        )
        self._msms_canvas = tk.Canvas(
            msms_frame,
            background="white",
            highlightthickness=1,
            highlightbackground="#c8c8c8",
        )
        self._msms_canvas.pack(side=tk.TOP, fill=tk.BOTH, expand=True, padx=2, pady=2)
        self._msms_canvas.bind("<Configure>", self._draw_msms_canvas)
        self._msms_canvas.bind("<Motion>", self._on_msms_canvas_motion)
        self._msms_canvas.bind("<Button-1>", self._on_msms_canvas_click)
        self._msms_canvas.bind("<Leave>", self._hide_msms_tooltip)

        # Force the sash to split the space evenly (prevents collapsed pane)
        self.update_idletasks()
        self._right_pane.update_idletasks()
        self.after(100, self._fix_pane_sash)

    # ── file open ─────────────────────────────────────────────────────────
    def _open_file(self) -> None:
        path = filedialog.askopenfilename(
            title="Open WIFF2 file",
            filetypes=[("WIFF2 files", "*.wiff2"), ("All files", "*.*")],
        )
        if not path:
            return
        self._load_file(Path(path))

    def _load_file(self, path: Path) -> None:
        self._set_status(f"Loading {path.name}…")
        self._close_reader()
        try:
            self._reader = WiffReader(path)
        except Exception as exc:
            messagebox.showerror("Error", f"Failed to open file:\n{exc}")
            self._set_status("Ready")
            return

        self._current_path = path
        self._file_label_var.set(path.name)
        self._samples = self._reader.list_samples()
        if self._samples:
            self._current_sample_idx = 0
            self._experiments = self._reader.get_experiments(self._current_sample_idx)
            self._extract_btn.config(state=tk.NORMAL if self._experiments else tk.DISABLED)
        else:
            self._experiments = []
            self._extract_btn.config(state=tk.DISABLED)
        self._set_status(f"Opened {path.name}")

    def _close_reader(self) -> None:
        if self._extraction_cancel_event is not None:
            self._extraction_cancel_event.set()
        if self._reader is not None:
            try:
                self._reader.close()
            except Exception:
                pass
            self._reader = None
        self._current_path = None
        self._samples = []
        self._experiments = []
        self._current_xic = None
        self._current_msms_spectrum = None
        self._clear_xic_plot()
        self._clear_msms_plot()
        self._msms_tree.delete(*self._msms_tree.get_children())
        self._library_tree.delete(*self._library_tree.get_children())
        self._library_hits_by_iid = {}
        self._current_library_hit = None
        self._library_btn.config(state=tk.DISABLED)
        self._spectrum_text_btn.config(state=tk.DISABLED)
        self._formula_annotate_btn.config(state=tk.DISABLED)
        self._extract_btn.config(state=tk.DISABLED)
        self._file_label_var.set("No file opened")
        self._current_formula = ""

    def _on_close(self) -> None:
        self._close_reader()
        self.destroy()

    def _get_ms1_experiment(self) -> ExperimentInfo | None:
        """Return the first TOF-MS (MS1) experiment, or None."""
        for exp in self._experiments:
            if exp.ms_level == 1:
                return exp
        return None

    # ── formula calculation ───────────────────────────────────────────────
    def _on_calculate_formula(self) -> None:
        formula = self._formula_var.get().strip()
        if not formula:
            return
        adduct = self._adduct_var.get()
        mass_val = _calculate_formula_mass(formula, adduct)
        if mass_val is None:
            if not _HAS_PYTEOMICS:
                messagebox.showwarning(
                    "pyteomics not installed",
                    "Formula calculation requires the 'pyteomics' package.\n\n"
                    "Install it with:  pip install pyteomics",
                )
            else:
                messagebox.showwarning(
                    "Invalid formula",
                    f"Could not parse formula '{formula}'.\n"
                    "Use standard Hill notation, e.g. C12H17NO2",
                )
            return
        self._mass_var.set(f"{mass_val:.6f}")
        self._current_formula = formula
        self._current_adduct = adduct
        self._set_status(f"Formula: {formula} + {adduct} → m/z {mass_val:.6f}")

    # ── XIC extraction + auto MS/MS matching ──────────────────────────────
    def _extract_xic(self) -> None:
        if self._reader is None or self._current_path is None:
            return

        if self._extraction_thread is not None and self._extraction_thread.is_alive():
            return

        ms1 = self._get_ms1_experiment()
        if ms1 is None:
            messagebox.showwarning("No TOF-MS", "No TOF-MS (MS1) experiment found in this file.")
            return

        try:
            target_mz = float(self._mass_var.get().strip())
        except ValueError:
            messagebox.showwarning("Invalid m/z", "Please enter a valid numeric m/z value.")
            return
        try:
            tol_ppm = float(self._tol_var.get().strip())
        except ValueError:
            messagebox.showwarning("Invalid tolerance", "Please enter a valid numeric ppm tolerance.")
            return

        if target_mz <= 0 or tol_ppm <= 0:
            messagebox.showwarning("Invalid value", "m/z and tolerance must be positive.")
            return

        tol_da = _ppm_to_da(target_mz, tol_ppm)

        result_queue: queue.Queue[tuple[str, Any]] = queue.Queue()
        cancel_event = threading.Event()
        self._extraction_queue = result_queue
        self._extraction_cancel_event = cancel_event
        self._extract_btn.config(state=tk.DISABLED)
        self._cancel_btn.config(state=tk.NORMAL)
        self._progress.config(maximum=100, value=0)
        self._set_status(f"Extracting XIC: m/z {target_mz:.4f} ± {tol_da:.4f} Da…")

        worker_args = (
            self._current_path,
            self._current_sample_idx,
            list(self._experiments),
            ms1.index,
            target_mz,
            tol_da,
            result_queue,
            cancel_event,
        )
        self._extraction_thread = threading.Thread(
            target=self._run_extraction_worker,
            args=worker_args,
            daemon=True,
        )
        self._extraction_thread.start()
        self.after(50, self._poll_extraction_queue)

    @staticmethod
    def _run_extraction_worker(
        path: Path,
        sample_idx: int,
        experiments: list[ExperimentInfo],
        ms1_idx: int,
        target_mz: float,
        tol_da: float,
        result_queue: queue.Queue[tuple[str, Any]],
        cancel_event: threading.Event,
    ) -> None:
        try:
            def _progress_cb(current: int, total: int) -> None:
                result_queue.put(("progress", (current, total)))

            with WiffReader(path) as reader:
                xic = _extract_xic_from_ms1(
                    reader,
                    sample_idx,
                    ms1_idx,
                    target_mz,
                    tol_da,
                    progress_cb=_progress_cb,
                    cancel_event=cancel_event,
                )
                result_queue.put(("status", "Finding matching MS/MS spectra…"))
                msms_matches = _find_matching_msms(
                    reader,
                    sample_idx,
                    experiments,
                    target_mz,
                    tol_da,
                    cancel_event=cancel_event,
                )
            result_queue.put(("result", _ExtractionResult(
                xic=xic,
                msms_matches=msms_matches,
                target_mz=target_mz,
                tol_da=tol_da,
                ms1_idx=ms1_idx,
            )))
        except _ExtractionCancelled:
            result_queue.put(("cancelled", None))
        except Exception as exc:
            result_queue.put(("error", str(exc)))

    def _poll_extraction_queue(self) -> None:
        active_queue = self._extraction_queue
        if active_queue is None:
            return
        keep_polling = True
        while True:
            try:
                kind, payload = active_queue.get_nowait()
            except queue.Empty:
                break
            if kind == "progress":
                current, total = payload
                self._progress.config(maximum=total, value=current)
            elif kind == "status":
                self._set_status(str(payload))
            elif kind == "result":
                self._finish_extraction()
                self._handle_extraction_result(payload)
                keep_polling = False
            elif kind == "cancelled":
                self._finish_extraction()
                self._set_status("Extraction cancelled.")
                keep_polling = False
            elif kind == "error":
                self._finish_extraction()
                messagebox.showerror("Error", f"XIC extraction failed:\n{payload}")
                keep_polling = False

        if keep_polling and self._extraction_queue is active_queue:
            self.after(50, self._poll_extraction_queue)

    def _handle_extraction_result(self, result: _ExtractionResult) -> None:
        # ── Display XIC ──
        if result.xic is None or not result.xic.times:
            messagebox.showinfo("No data", "No intensities found in the specified m/z window.")
            return

        self._current_xic = result.xic
        self._current_target_mz = result.target_mz
        self._current_ms1_idx = result.ms1_idx
        self._plot_xic(result.xic, result.target_mz, result.tol_da)

        # ── Populate MS/MS match list ──
        self._populate_msms_matches(result.msms_matches)

        # ── Auto-select first MS/MS match if any ──
        if result.msms_matches:
            first = self._msms_tree.get_children()[0]
            self._msms_tree.selection_set(first)
            self._on_msms_selected()

        msg = (
            f"XIC: m/z {result.target_mz:.4f} ± {result.tol_da:.4f} Da — "
            f"{len(result.xic.times)} points, max={max(result.xic.intensities):.0f}"
        )
        if result.msms_matches:
            msg += f" | {len(result.msms_matches)} MS/MS match(es)"
        self._set_status(msg)

    def _cancel_extraction(self) -> None:
        if self._extraction_cancel_event is not None:
            self._extraction_cancel_event.set()
        self._cancel_btn.config(state=tk.DISABLED)
        self._set_status("Cancelling extraction…")

    def _finish_extraction(self) -> None:
        self._extract_btn.config(state=tk.NORMAL)
        self._cancel_btn.config(state=tk.DISABLED)
        self._extraction_cancel_event = None
        self._extraction_queue = None
        self._extraction_thread = None

    # ── XIC plotting ──────────────────────────────────────────────────────
    def _format_xic_axis(self, intensities: np.ndarray | None = None) -> None:
        self._xic_ax.set_xlabel("")
        self._xic_ax.set_ylabel("")
        self._xic_ax.xaxis.set_major_locator(MaxNLocator(nbins=9, prune=None))
        if intensities is not None and intensities.size:
            y_max = float(np.nanmax(intensities))
            if y_max > 0:
                y_top = y_max * 1.04
                self._xic_ax.set_ylim(0, y_top)
                self._xic_ax.set_yticks([y_top])
                self._xic_ax.set_yticklabels([_compact_sci(y_max)])
            else:
                self._xic_ax.set_ylim(0, 1)
                self._xic_ax.set_yticks([1])
                self._xic_ax.set_yticklabels(["0"])
        _style_dense_axes(self._xic_ax)

    def _plot_xic(self, xic: Chromatogram, target_mz: float, tol_da: float) -> None:
        self._xic_ax.clear()
        t = np.array(xic.times)
        y = np.array(xic.intensities)
        self._xic_ax.plot(t, y, linewidth=0.8, color="#1f77b4", picker=True, pickradius=3)
        self._xic_ax.set_title(
            f"XIC: m/z {target_mz:.4f} ± {tol_da:.4f} Da (TOF-MS)"
        )
        self._xic_ax.relim()
        self._xic_ax.autoscale_view()
        self._format_xic_axis(y)
        self._xic_fig.subplots_adjust(left=0.055, right=0.985, bottom=0.08, top=0.9)

        # Connect click handler (disconnect previous if any)
        if self._xic_click_cid is not None:
            self._xic_fig.canvas.mpl_disconnect(self._xic_click_cid)
        self._xic_click_cid = self._xic_fig.canvas.mpl_connect(
            "button_press_event", self._on_xic_click,
        )

        self._xic_canvas.draw_idle()

    def _clear_xic_plot(self) -> None:
        self._xic_ax.clear()
        self._xic_ax.set_title("Extracted Ion Chromatogram (TOF-MS)")
        self._format_xic_axis()
        self._xic_fig.subplots_adjust(left=0.055, right=0.985, bottom=0.08, top=0.9)
        self._xic_canvas.draw_idle()
        self._clear_isotope_plot()

    # ── XIC click → isotope pattern ──────────────────────────────────────
    def _on_xic_click(self, event: Any) -> None:
        """Handle click on XIC: read MS1 spectrum at nearest RT and show isotope pattern."""
        if event.inaxes != self._xic_ax:
            return
        if self._reader is None or self._current_xic is None:
            return
        if not self._current_xic.times:
            return

        # Find nearest retention time
        times_arr = np.array(self._current_xic.times)
        idx = int(np.argmin(np.abs(times_arr - event.xdata)))
        rt_clicked = times_arr[idx]
        cycle = self._reader.get_cycle_indices(
            self._current_sample_idx, self._current_ms1_idx
        )[idx]

        self._set_status(f"Loading spectrum at RT={rt_clicked:.2f} min (cycle {cycle})…")

        try:
            spec = self._reader.get_spectrum(
                self._current_sample_idx, self._current_ms1_idx, cycle,
                centroid=True, return_arrays=True,
            )
        except Exception as exc:
            self._set_status(f"Failed to load spectrum: {exc}")
            return

        self._plot_isotope(spec, rt_clicked)
        self._set_status(
            f"Isotope pattern at RT={rt_clicked:.2f} min (cycle {cycle}), "
            f"{len(spec.mz)} points"
        )

    def _clear_isotope_labels(self) -> None:
        _remove_artists(self._iso_label_artists)
        self._iso_label_artists = []

    def _refresh_isotope_labels(self, _ax: Any = None) -> None:
        if self._iso_label_data is None:
            return
        mz, rel = self._iso_label_data
        if mz.size == 0:
            return

        self._clear_isotope_labels()
        self._iso_label_artists = _place_peak_labels(
            self._iso_ax,
            mz,
            rel,
            label_for=lambda idx: f"{mz[idx]:.4f}",
            threshold_pct=2.0,
            max_labels=18,
            color="#165c26",
            rotation=90,
        )
        self._iso_canvas.draw_idle()

    def _plot_isotope(self, spec: SpectrumData, rt: float) -> None:
        """Plot isotope pattern: m/z in [target-0.5, target+2.5], relative abundance."""
        self._iso_ax.clear()
        self._clear_isotope_labels()
        self._iso_label_data = None

        target = self._current_target_mz
        mz_lo = target - 0.5
        mz_hi = target + 2.5

        mz_all = np.asarray(spec.mz)
        int_all = np.asarray(spec.intensities)
        mask = (mz_all >= mz_lo) & (mz_all <= mz_hi)
        mz = mz_all[mask]
        intensities = int_all[mask]

        if len(mz) == 0:
            self._iso_ax.set_title(f"No peaks in [{mz_lo:.2f}, {mz_hi:.2f}]")
            self._iso_ax.set_xlabel("m/z")
            self._iso_ax.set_ylabel("")
            _style_dense_axes(self._iso_ax)
            self._iso_fig.subplots_adjust(left=0.12, right=0.985, bottom=0.12, top=0.9)
            self._iso_canvas.draw_idle()
            return

        # Normalize to max = 100%
        max_int = float(intensities.max())
        if max_int > 0:
            rel = intensities / max_int * 100.0
        else:
            rel = np.zeros_like(intensities)

        self._iso_ax.vlines(mz, 0, rel, color="#2ca02c", linewidth=0.8)

        self._iso_ax.set_xlabel("m/z")
        self._iso_ax.set_ylabel("")
        self._iso_ax.set_title(f"Isotope pattern @ RT={rt:.2f} min")
        self._iso_ax.set_xlim(mz_lo, mz_hi)
        self._iso_ax.set_ylim(0, 105)
        self._iso_ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _pos: f"{v:.0f}%"))
        self._iso_ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        _style_dense_axes(self._iso_ax)
        self._iso_fig.subplots_adjust(left=0.12, right=0.985, bottom=0.12, top=0.9)

        # ── Overlay expected isotope distribution from formula ─────────
        if self._current_formula:
            expected = _compute_isotopic_distribution(
                self._current_formula, self._current_adduct,
            )
            for exp_mz, exp_abund in expected:
                if exp_abund < 0.05:
                    continue
                half_width_da = exp_mz * 10e-6  # ± 10 ppm half-width → 20 ppm total
                # Rectangle height matches expected abundance (ymax in axes coords 0-1)
                self._iso_ax.axvspan(
                    exp_mz - half_width_da, exp_mz + half_width_da,
                    ymin=0, ymax=exp_abund / 105.0,
                    alpha=0.25, color="#d62728", zorder=0,
                )
                # Label the monoisotopic peak
                if exp_abund > 99.0:
                    self._iso_ax.annotate(
                        f"{exp_mz:.4f}",
                        xy=(exp_mz, 102), ha="center", va="bottom",
                        fontsize=7, color="#d62728",
                    )

        self._iso_label_data = (mz, rel)
        if self._iso_xlim_cid is None:
            self._iso_xlim_cid = self._iso_ax.callbacks.connect(
                "xlim_changed", self._refresh_isotope_labels,
            )
        if self._iso_ylim_cid is None:
            self._iso_ylim_cid = self._iso_ax.callbacks.connect(
                "ylim_changed", self._refresh_isotope_labels,
            )
        self._refresh_isotope_labels()
        self._iso_canvas.draw_idle()

    def _clear_isotope_plot(self) -> None:
        self._iso_ax.clear()
        self._clear_isotope_labels()
        self._iso_label_data = None
        self._iso_ax.set_xlabel("m/z")
        self._iso_ax.set_ylabel("")
        self._iso_ax.set_title("Select MS/MS to view isotope pattern")
        _style_dense_axes(self._iso_ax)
        self._iso_fig.subplots_adjust(left=0.12, right=0.985, bottom=0.12, top=0.9)
        self._iso_canvas.draw_idle()

    # ── MS/MS matching ────────────────────────────────────────────────────
    def _populate_msms_matches(self, matches: list[_MsMsMatch]) -> None:
        self._msms_tree.delete(*self._msms_tree.get_children())
        self._current_msms_spectrum = None
        self._current_library_hit = None
        self._library_tree.delete(*self._library_tree.get_children())
        self._library_hits_by_iid = {}
        self._library_btn.config(state=tk.DISABLED)
        self._spectrum_text_btn.config(state=tk.DISABLED)
        self._formula_annotate_btn.config(state=tk.DISABLED)
        for m in matches:
            iid = f"{m.experiment_index}:{m.cycle_index}"
            tic_str = f"{m.tic_50_parent:.0f}" if m.tic_50_parent > 0 else "0"
            self._msms_tree.insert(
                "", tk.END, iid=iid,
                values=(f"{m.scan_time:.2f}", f"{m.precursor_mz:.4f}", tic_str),
            )

    def _on_msms_selected(self, _event: Any = None) -> None:
        sel = self._msms_tree.selection()
        if not sel or self._reader is None:
            return
        iid = sel[0]
        exp_idx_str, cycle_str = iid.split(":")
        exp_idx = int(exp_idx_str)
        cycle = int(cycle_str)

        try:
            spec = self._reader.get_spectrum(
                self._current_sample_idx, exp_idx, cycle,
                centroid=True, return_arrays=True,
            )
        except Exception as exc:
            messagebox.showerror("Error", f"Failed to load spectrum:\n{exc}")
            return

        self._current_msms_spectrum = spec
        self._current_library_hit = None
        self._msms_formula_labels = {}
        self._plot_msms(spec)
        self._library_tree.delete(*self._library_tree.get_children())
        self._library_hits_by_iid = {}
        self._library_btn.config(state=tk.NORMAL)
        self._spectrum_text_btn.config(state=tk.NORMAL)
        self._formula_annotate_btn.config(state=tk.NORMAL)

        # ── Auto-show isotope pattern from MS1 at this RT ────────────
        if self._current_target_mz > 0:
            self._show_isotope_at_rt(spec.scan_time)

        self._set_status(
            f"MS/MS: exp={exp_idx}, cycle={cycle}, "
            f"RT={spec.scan_time:.2f} min, "
            f"precursor={spec.precursor_mz or '?'}, {len(spec.mz)} points"
        )

    def _show_current_msms_text(self) -> None:
        if self._current_msms_spectrum is None:
            messagebox.showinfo("No MS/MS selected", "Select a matching MS/MS spectrum first.")
            return

        spec = self._current_msms_spectrum
        peak_text = _format_msms_peak_text(spec)
        if not peak_text:
            messagebox.showinfo("No peaks", "The selected MS/MS spectrum has no peaks to display.")
            return

        title = (
            f"Centroided MS/MS Text - RT {spec.scan_time:.2f} min"
            + (f", precursor {spec.precursor_mz:.4f}" if spec.precursor_mz else "")
        )
        window = tk.Toplevel(self)
        window.title(title)
        window.geometry("520x420")
        window.minsize(360, 240)

        body = ttk.Frame(window, padding=6)
        body.pack(fill=tk.BOTH, expand=True)

        text_frame = ttk.Frame(body)
        text_frame.pack(fill=tk.BOTH, expand=True)

        text = tk.Text(text_frame, wrap=tk.NONE, font=("Courier New", 10), undo=False)
        y_scroll = ttk.Scrollbar(text_frame, orient=tk.VERTICAL, command=text.yview)
        x_scroll = ttk.Scrollbar(text_frame, orient=tk.HORIZONTAL, command=text.xview)
        text.configure(yscrollcommand=y_scroll.set, xscrollcommand=x_scroll.set)

        text.grid(row=0, column=0, sticky="nsew")
        y_scroll.grid(row=0, column=1, sticky="ns")
        x_scroll.grid(row=1, column=0, sticky="ew")
        text_frame.rowconfigure(0, weight=1)
        text_frame.columnconfigure(0, weight=1)

        text.insert("1.0", peak_text)
        text.mark_set(tk.INSERT, "1.0")
        text.focus_set()

        button_row = ttk.Frame(body)
        button_row.pack(fill=tk.X, pady=(6, 0))
        ttk.Button(
            button_row,
            text="Copy",
            command=lambda: self._copy_msms_text(peak_text),
        ).pack(side=tk.LEFT)
        ttk.Button(button_row, text="Close", command=window.destroy).pack(side=tk.RIGHT)

    def _copy_msms_text(self, peak_text: str) -> None:
        self.clipboard_clear()
        self.clipboard_append(peak_text)
        self._set_status("Copied centroided MS/MS peak list to clipboard.")

    def _annotate_current_msms_formulas(self) -> None:
        if self._current_msms_spectrum is None or self._msms_label_data is None:
            messagebox.showinfo("No MS/MS selected", "Select a matching MS/MS spectrum first.")
            return

        parent_formula = self._formula_var.get().strip() or self._current_formula
        if not parent_formula:
            messagebox.showinfo(
                "No parent formula",
                "Enter a parent formula in the Formula box before annotating fragments.",
            )
            return
        if _parse_formula_counts(parent_formula) is None:
            messagebox.showwarning(
                "Invalid formula",
                f"Could not parse '{parent_formula}'. Use a simple formula such as C17H21NO4.",
            )
            return

        mz, intensities, _rel = self._msms_label_data
        labels = _formula_labels_for_peaks(
            mz,
            intensities,
            parent_formula,
            ppm_tolerance=12.0,
            top_n_peaks=40,
        )
        self._msms_formula_labels = labels
        self._refresh_msms_labels()
        self._set_status(
            f"Formula annotation: {len(labels)} top peak(s) matched within 12 ppm using {parent_formula}."
        )

    def _search_current_msms_library(self) -> None:
        if self._current_msms_spectrum is None:
            messagebox.showinfo("No MS/MS selected", "Select a matching MS/MS spectrum first.")
            return
        if self._library_thread is not None and self._library_thread.is_alive():
            return

        centroided_path = _resolve_centroided_library()
        json_path = _resolve_json_library()
        if (
            not centroided_path.exists()
            and not json_path.exists()
            and not _DEFAULT_CSV_LIBRARY.exists()
        ):
            messagebox.showerror(
                "Library not found",
                f"No library_centroided.ndjson or library.json found in cwd, cwd/data, or project data dir,\n"
                f"and no CSV library at:\n{_DEFAULT_CSV_LIBRARY}",
            )
            return

        spec = self._current_msms_spectrum
        query_mz = np.asarray(spec.mz, dtype=np.float64)
        query_intensity = np.asarray(spec.intensities, dtype=np.float64)
        precursor_mz = float(spec.precursor_mz or 0.0)
        result_queue: queue.Queue[tuple[str, Any]] = queue.Queue()
        self._library_queue = result_queue
        self._library_btn.config(state=tk.DISABLED)
        self._library_tree.delete(*self._library_tree.get_children())
        self._set_status("Searching HighResNPS MS/MS library...")

        def _worker() -> None:
            try:
                centroided_path_local = _resolve_centroided_library()
                json_path_local = _resolve_json_library()
                if self._json_library_cache is None:
                    if centroided_path_local.exists():
                        library = _load_centroided_ndjson_library(centroided_path_local)
                    else:
                        if not json_path_local.exists() and _DEFAULT_CSV_LIBRARY.exists():
                            _ensure_matchms_json_library(_DEFAULT_CSV_LIBRARY, json_path_local)
                        elif not json_path_local.exists():
                            raise FileNotFoundError(
                                f"No library found: {centroided_path_local} or {json_path_local}"
                            )
                        library = _load_matchms_json_library(json_path_local)
                    self._json_library_cache = library
                else:
                    library = self._json_library_cache
                hits = _search_json_library_with_matchms(
                    query_mz,
                    query_intensity,
                    library,
                    precursor_mz=precursor_mz or None,
                    tolerance_da=0.02,
                    top_n=10,
                )
                result_queue.put(("result", (hits, library.source_name, len(library.entries))))
            except Exception as exc:
                result_queue.put(("error", str(exc)))

        self._library_thread = threading.Thread(target=_worker, daemon=True)
        self._library_thread.start()
        self.after(50, self._poll_library_queue)

    def _poll_library_queue(self) -> None:
        active_queue = self._library_queue
        if active_queue is None:
            return
        keep_polling = True
        while True:
            try:
                kind, payload = active_queue.get_nowait()
            except queue.Empty:
                break
            if kind == "result":
                self._finish_library_search()
                hits, source_name, entry_count = payload
                self._populate_library_hits(hits, source_name, entry_count)
                keep_polling = False
            elif kind == "error":
                self._finish_library_search()
                messagebox.showerror("Library search failed", str(payload))
                keep_polling = False

        if keep_polling and self._library_queue is active_queue:
            self.after(50, self._poll_library_queue)

    def _finish_library_search(self) -> None:
        self._library_queue = None
        self._library_thread = None
        self._library_btn.config(state=tk.NORMAL if self._current_msms_spectrum is not None else tk.DISABLED)

    def _populate_library_hits(
        self,
        hits: list[_LibraryHit],
        source_name: str,
        entry_count: int,
    ) -> None:
        self._library_tree.delete(*self._library_tree.get_children())
        self._library_hits_by_iid = {}
        self._current_library_hit = None
        if not hits:
            self._set_status(f"HighResNPS library search ({source_name}, {entry_count:,} spectra): no hits.")
            return
        for hit in hits:
            display = f"{hit.rank}. {hit.name}"
            iid = f"hit:{hit.rank}"
            self._library_hits_by_iid[iid] = hit
            self._library_tree.insert(
                "", tk.END, iid=iid, text=display,
                values=(
                    f"{hit.score:.3f}",
                    str(hit.matches),
                    f"{hit.precursor_mz:.4f}" if hit.precursor_mz else "",
                    hit.formula,
                ),
            )
        best = hits[0]
        self._set_status(
            f"HighResNPS library search ({source_name}, {entry_count:,} spectra): best {best.name} "
            f"(score={best.score:.3f}, matched peaks={best.matches}, precursor={best.precursor_mz:.4f})"
        )

    def _on_library_hit_selected(self, _event: Any = None) -> None:
        sel = self._library_tree.selection()
        if not sel or self._current_msms_spectrum is None:
            return
        hit = self._library_hits_by_iid.get(sel[0])
        if hit is None:
            return
        self._current_library_hit = hit
        self._msms_formula_labels = {}
        self._plot_msms(self._current_msms_spectrum, library_hit=hit)
        self._set_status(
            f"Library comparison: {hit.name} "
            f"(score={hit.score:.3f}, matched peaks={hit.matches})"
        )

    def _show_isotope_at_rt(self, rt: float) -> None:
        """Load MS1 spectrum at the given retention time and display isotope pattern."""
        if self._reader is None or self._current_xic is None:
            return
        if not self._current_xic.times:
            return
        # Find nearest RT in the XIC → cycle index
        times_arr = np.array(self._current_xic.times)
        idx = int(np.argmin(np.abs(times_arr - rt)))
        cycle = self._reader.get_cycle_indices(
            self._current_sample_idx, self._current_ms1_idx
        )[idx]
        try:
            spec = self._reader.get_spectrum(
                self._current_sample_idx, self._current_ms1_idx, cycle,
                centroid=True, return_arrays=True,
            )
        except Exception:
            return
        self._plot_isotope(spec, self._current_xic.times[idx])

    # ── MS/MS plotting ────────────────────────────────────────────────────
    def _plot_msms(self, spec: SpectrumData, library_hit: _LibraryHit | None = None) -> None:
        self._msms_label_data = None
        self._msms_peak_hitboxes = []
        mz_all = np.asarray(spec.mz)
        intensities_all = np.asarray(spec.intensities)

        # Trim: only show m/z from 50 up to precursor+0.5
        precursor = spec.precursor_mz or 0.0
        mz_hi_data = max(precursor + 0.5, 50.0)
        mask = (mz_all >= 50.0) & (mz_all <= mz_hi_data)
        mz = mz_all[mask]
        intensities = intensities_all[mask]

        lib_mz = np.array([], dtype=np.float64)
        lib_plot = np.array([], dtype=np.float64)
        if library_hit is not None and library_hit.mz.size and library_hit.intensity.size:
            lib_mask = (library_hit.mz >= 50.0) & (library_hit.mz <= mz_hi_data)
            lib_mz = library_hit.mz[lib_mask]
            lib_intensities = library_hit.intensity[lib_mask]
            if lib_intensities.size:
                lib_max = float(np.nanmax(lib_intensities))
                if lib_max > 0:
                    scale_to = float(np.nanmax(intensities)) if len(intensities) else lib_max
                    lib_plot = lib_intensities / lib_max * scale_to

        # Fixed x-axis for uniform display: 50 to precursor+10
        x_hi = max(precursor + 10.0, 60.0)
        y_max = 0.0
        if len(intensities) > 0:
            y_max = float(np.nanmax(intensities))
            if y_max > 0:
                rel_pct = intensities / y_max * 100.0
                self._msms_label_data = (mz, intensities, rel_pct)

        title = f"MS/MS Spectrum — RT={spec.scan_time:.2f} min"
        if spec.precursor_mz:
            title += f", precursor m/z={spec.precursor_mz:.4f}"
        if library_hit is not None:
            title += f" | library: {library_hit.name[:36]}"
        self._msms_title_var.set(title)
        self._msms_plot_data = {
            "mz": mz,
            "intensities": intensities,
            "rel_pct": intensities / y_max * 100.0 if y_max > 0 else np.array([], dtype=np.float64),
            "lib_mz": lib_mz,
            "lib_intensities": lib_plot,
            "x_min": 50.0,
            "x_max": x_hi,
            "y_max": y_max,
            "has_library": library_hit is not None and lib_plot.size > 0,
            "library_hit": library_hit,
        }
        self._draw_msms_canvas()

    def _refresh_msms_labels(self, _event: Any = None) -> None:
        self._draw_msms_canvas()

    def _draw_msms_canvas(self, _event: Any = None) -> None:
        if not hasattr(self, "_msms_canvas"):
            return
        self._hide_msms_tooltip()
        canvas = self._msms_canvas
        canvas.delete("all")
        self._msms_peak_hitboxes = []

        width = max(canvas.winfo_width(), 2)
        height = max(canvas.winfo_height(), 2)
        canvas.create_rectangle(0, 0, width, height, fill="white", outline="")

        data = self._msms_plot_data
        if data is None:
            canvas.create_text(
                width / 2,
                height / 2,
                text="Select an MS/MS spectrum",
                fill="#666666",
                font=("TkDefaultFont", 10),
            )
            return

        left, right, top, bottom = 48, 14, 14, 32
        plot_w = max(width - left - right, 1)
        plot_h = max(height - top - bottom, 1)
        x0, y0 = left, top
        x1, y1 = left + plot_w, top + plot_h

        x_min = float(data["x_min"])
        x_max = float(data["x_max"])
        y_max = float(data["y_max"])
        y_top = y_max * 1.18 if y_max > 0 else 1.0
        y_bottom = -y_max * 1.12 if data["has_library"] and y_max > 0 else 0.0
        y_range = max(y_top - y_bottom, 1.0)

        def x_to_px(x: float) -> float:
            return x0 + (x - x_min) / max(x_max - x_min, 1e-9) * plot_w

        def y_to_px(y: float) -> float:
            return y0 + (y_top - y) / y_range * plot_h

        canvas.create_rectangle(x0, y0, x1, y1, outline="#cfcfcf", fill="#fbfbfb")

        for frac in np.linspace(0, 1, 5):
            y_px = y0 + frac * plot_h
            canvas.create_line(x0, y_px, x1, y_px, fill="#e5e5e5")
        for tick in np.linspace(x_min, x_max, 9):
            x_px = x_to_px(float(tick))
            canvas.create_line(x_px, y0, x_px, y1, fill="#eeeeee")
            canvas.create_text(x_px, y1 + 14, text=f"{tick:.0f}", fill="#444444", font=("TkDefaultFont", 8))

        baseline_y = y_to_px(0.0)
        canvas.create_line(x0, baseline_y, x1, baseline_y, fill="#555555", width=1)
        canvas.create_line(x0, y0, x0, y1, fill="#888888")
        canvas.create_text(x0 - 6, y_to_px(y_max), text=_compact_sci(y_max), anchor=tk.E, fill="#444444", font=("TkDefaultFont", 8))
        canvas.create_text((x0 + x1) / 2, height - 8, text="m/z", fill="#333333", font=("TkDefaultFont", 8))

        lib_mz = np.asarray(data["lib_mz"])
        lib_intensities = np.asarray(data["lib_intensities"])
        for mass, intensity in zip(lib_mz, lib_intensities):
            x_px = x_to_px(float(mass))
            y_px = y_to_px(-float(intensity))
            if x0 <= x_px <= x1:
                canvas.create_line(x_px, baseline_y, x_px, y_px, fill="#1f77b4", width=1)

        mz = np.asarray(data["mz"])
        intensities = np.asarray(data["intensities"])
        rel_pct = np.asarray(data["rel_pct"])
        for idx, (mass, intensity) in enumerate(zip(mz, intensities)):
            x_px = x_to_px(float(mass))
            if not (x0 <= x_px <= x1):
                continue
            y_px = y_to_px(float(intensity))
            canvas.create_line(x_px, baseline_y, x_px, y_px, fill="#d62728", width=1)
            tooltip = [
                f"m/z {float(mass):.6f}",
                f"intensity {float(intensity):.6g}",
            ]
            if idx < rel_pct.size:
                tooltip.append(f"relative {float(rel_pct[idx]):.1f}%")
            if idx in self._msms_formula_labels:
                tooltip.append(f"formula {self._msms_formula_labels[idx]}")
            self._msms_peak_hitboxes.append({
                "index": idx,
                "mz": float(mass),
                "intensity": float(intensity),
                "relative_pct": float(rel_pct[idx]) if idx < rel_pct.size else None,
                "formula_label": self._msms_formula_labels.get(idx),
                "x": x_px,
                "y_top": y_px,
                "y_base": baseline_y,
                "text": "\n".join(tooltip),
            })

        if self._msms_formula_labels:
            self._draw_msms_formula_labels(canvas, mz, intensities, rel_pct, x_to_px, y_to_px, x0, y0, x1, y1)

    def _draw_msms_formula_labels(
        self,
        canvas: tk.Canvas,
        mz: np.ndarray,
        intensities: np.ndarray,
        rel_pct: np.ndarray,
        x_to_px: Callable[[float], float],
        y_to_px: Callable[[float], float],
        x0: float,
        y0: float,
        x1: float,
        y1: float,
    ) -> None:
        placed: list[tuple[float, float, float, float]] = []
        leaders: list[tuple[tuple[float, float], tuple[float, float]]] = []

        def _segments_intersect(
            a: tuple[float, float],
            b: tuple[float, float],
            c: tuple[float, float],
            d: tuple[float, float],
        ) -> bool:
            def _orient(p: tuple[float, float], q: tuple[float, float], r: tuple[float, float]) -> float:
                return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

            return _orient(a, c, d) * _orient(b, c, d) < 0 and _orient(a, b, c) * _orient(a, b, d) < 0

        primary = [
            idx for idx in sorted(
                self._msms_formula_labels,
                key=lambda i: (
                    np.sqrt(max(float(intensities[i]), 0.0)) * float(mz[i])
                    if i < intensities.size and i < mz.size
                    else 0.0
                ),
                reverse=True,
            )
            if idx < intensities.size and idx < mz.size and intensities[idx] > 0
        ][:10]
        primary_set = set(primary)
        secondary = [
            idx for idx in sorted(
                self._msms_formula_labels,
                key=lambda i: rel_pct[i] if i < rel_pct.size else 0.0,
                reverse=True,
            )
            if (
                idx not in primary_set
                and idx < intensities.size
                and idx < mz.size
                and idx < rel_pct.size
                and rel_pct[idx] >= 5.0
            )
        ][:3]
        label_order = primary + secondary

        for idx in label_order:
            if idx >= mz.size or idx >= intensities.size:
                continue
            greedy_local = idx not in primary_set
            x_px = x_to_px(float(mz[idx]))
            peak_y = y_to_px(float(intensities[idx]))
            label = f"{mz[idx]:.4f}\n{self._msms_formula_labels[idx]}"
            text_w = max(54.0, len(max(label.splitlines(), key=len)) * 5.4 + 10)
            text_h = 30.0
            candidate_centers: list[tuple[float, float, float]] = []

            row_ys: list[float] = []
            for row_y in [peak_y - 34, peak_y - 62, peak_y - 90, peak_y - 118]:
                if y0 + text_h / 2 <= row_y <= y1 - text_h / 2:
                    row_ys.append(row_y)
            if not greedy_local:
                row_step = text_h + 8
                for row in range(8):
                    row_y = y0 + text_h / 2 + 8 + row * row_step
                    if y0 + text_h / 2 <= row_y <= y1 - text_h / 2:
                        row_ys.append(row_y)

            x_positions: list[float] = []
            x_multipliers = [0.0, -0.75, 0.75] if greedy_local else [0.0, -0.75, 0.75, -1.5, 1.5, -2.4, 2.4, -3.2, 3.2]
            for x_mult in x_multipliers:
                x_positions.append(x_px + x_mult * text_w)
            plot_w = max(x1 - x0, 1.0)
            if not greedy_local:
                for frac in [0.35, 0.45, 0.55, 0.65, 0.75, 0.84, 0.92]:
                    lane_x = x0 + plot_w * frac
                    if abs(lane_x - x_px) < text_w * 3.0:
                        x_positions.append(lane_x)

            for cy in row_ys:
                for cx in x_positions:
                    cost = abs(cx - x_px) * 0.18
                    cost += max(peak_y - cy, 0.0) * 0.10
                    cost += max(cy - peak_y, 0.0) * 0.90
                    if cy < peak_y - 80:
                        cost -= 18.0
                    candidate_centers.append((cx, cy, cost))

            if not greedy_local:
                for existing in placed:
                    ex0, ey0, ex1, _ey1 = existing
                    cx = (ex0 + ex1) / 2
                    if abs(cx - x_px) >= text_w * 2.1:
                        continue
                    for level in [1, 2, 3]:
                        cy = ey0 - level * (text_h + 8) + text_h / 2
                        if y0 + text_h / 2 <= cy <= y1 - text_h / 2:
                            candidate_centers.append((cx, cy, 20.0 + abs(cx - x_px) * 0.10 + level * 8.0))

            candidate_centers.sort(key=lambda item: item[2])

            best: tuple[float, float, float, float] | None = None
            best_cost = float("inf")
            best_leader: tuple[tuple[float, float], tuple[float, float]] | None = None

            def _peak_obstruction_cost(box: tuple[float, float, float, float]) -> float:
                bx0, by0, bx1, by1 = box
                cost = 0.0
                for other_idx, (other_mz, other_intensity) in enumerate(zip(mz, intensities)):
                    if other_idx == idx:
                        continue
                    other_x = x_to_px(float(other_mz))
                    if not (bx0 <= other_x <= bx1):
                        continue
                    other_peak_y = y_to_px(float(other_intensity))
                    if other_peak_y <= by1 and y1 >= by0:
                        rel = float(rel_pct[other_idx]) if other_idx < rel_pct.size else 0.0
                        cost += 80.0 + np.sqrt(max(rel, 0.0)) * (45.0 if greedy_local else 35.0)
                return cost

            for cx, cy, cost in candidate_centers:
                box = (
                    cx - text_w / 2,
                    cy - text_h / 2,
                    cx + text_w / 2,
                    cy + text_h / 2,
                )
                if box[0] < x0 or box[2] > x1 or box[1] < y0 or box[3] > y1:
                    continue
                padded = (box[0] - 3, box[1] - 3, box[2] + 3, box[3] + 3)
                if any(
                    not (
                        padded[2] < existing[0]
                        or padded[0] > existing[2]
                        or padded[3] < existing[1]
                        or padded[1] > existing[3]
                    )
                    for existing in placed
                ):
                    continue

                anchor_x = min(max(x_px, box[0] + 6), box[2] - 6)
                anchor_y = box[3] if cy < peak_y else box[1]
                leader = ((x_px, peak_y), (anchor_x, anchor_y))
                crossing_cost = sum(
                    180.0
                    for existing_leader in leaders
                    if _segments_intersect(leader[0], leader[1], existing_leader[0], existing_leader[1])
                )
                line_box_cost = 0.0
                for existing in placed:
                    ex0, ey0, ex1, ey1 = existing
                    edges = [
                        ((ex0, ey0), (ex1, ey0)),
                        ((ex1, ey0), (ex1, ey1)),
                        ((ex1, ey1), (ex0, ey1)),
                        ((ex0, ey1), (ex0, ey0)),
                    ]
                    if any(_segments_intersect(leader[0], leader[1], edge[0], edge[1]) for edge in edges):
                        line_box_cost += 220.0

                total_cost = cost + _peak_obstruction_cost(box) + crossing_cost + line_box_cost
                if total_cost < best_cost:
                    best = box
                    best_cost = total_cost
                    best_leader = leader

            if best is None or best_leader is None:
                continue

            placed.append(best)
            leaders.append(best_leader)
            bx0, by0, bx1, by1 = best
            label_x = (bx0 + bx1) / 2
            label_y = (by0 + by1) / 2
            canvas.create_line(
                best_leader[0][0],
                best_leader[0][1],
                best_leader[1][0],
                best_leader[1][1],
                fill="#8c1d1d",
                width=1,
                dash=(2, 2),
            )
            canvas.create_rectangle(
                bx0,
                by0,
                bx1,
                by1,
                fill="#fffafa",
                outline="#cc8a8a",
                width=1,
            )
            canvas.create_text(
                label_x,
                label_y,
                text=label,
                fill="#8c1d1d",
                font=("TkDefaultFont", 8),
                justify=tk.CENTER,
            )

    def _on_msms_canvas_motion(self, event: tk.Event) -> None:
        if self._msms_tooltip_bbox is not None:
            x0, y0, x1, y1 = self._msms_tooltip_bbox
            if x0 <= float(event.x) <= x1 and y0 <= float(event.y) <= y1:
                return

        nearest: dict[str, Any] | None = None
        best_dist = 9999.0
        for hit in self._msms_peak_hitboxes:
            dx = abs(float(event.x) - float(hit["x"]))
            if dx > 5:
                continue
            y_top = min(float(hit["y_top"]), float(hit["y_base"]))
            y_base = max(float(hit["y_top"]), float(hit["y_base"]))
            if not (y_top - 8 <= float(event.y) <= y_base + 8):
                continue
            if dx < best_dist:
                best_dist = dx
                nearest = hit
        if nearest is None:
            self._hide_msms_tooltip()
            return
        self._msms_last_tooltip_hit = dict(nearest)
        self._show_msms_tooltip(str(nearest.get("text", "")).strip(), event.x + 12, event.y + 12)

    def _show_msms_tooltip(self, text: str, x: int, y: int) -> None:
        if not text:
            self._hide_msms_tooltip()
            return

        canvas = self._msms_canvas
        canvas.delete("hover_tooltip")
        lines = text.splitlines()
        text_w = max(80, max(len(line) for line in lines) * 6 + 14)
        text_h = max(24, len(lines) * 15 + 10)
        canvas_w = max(canvas.winfo_width(), 1)
        canvas_h = max(canvas.winfo_height(), 1)
        x0 = min(max(float(x), 2.0), max(canvas_w - text_w - 2.0, 2.0))
        y0 = min(max(float(y), 2.0), max(canvas_h - text_h - 2.0, 2.0))
        x1 = x0 + text_w
        y1 = y0 + text_h

        canvas.create_rectangle(
            x0 + 4,
            y0 + 4,
            x1 + 4,
            y1 + 4,
            fill="#cfcfcf",
            outline="",
            stipple="gray50",
            tags=("hover_tooltip",),
        )
        canvas.create_rectangle(
            x0,
            y0,
            x1,
            y1,
            fill="#ffffe8",
            outline="#777777",
            width=1,
            tags=("hover_tooltip",),
        )
        canvas.create_text(
            x0 + 7,
            y0 + 5,
            text=text,
            fill="#222222",
            anchor=tk.NW,
            justify=tk.LEFT,
            font=("TkDefaultFont", 9),
            tags=("hover_tooltip",),
        )
        canvas.tag_raise("hover_tooltip")
        self._msms_tooltip_bbox = (x0, y0, x1, y1)
        self._msms_tooltip_text = text

    def _show_msms_tooltip_debug(self, _event: Any = None) -> None:
        hit = self._msms_last_tooltip_hit
        if not hit:
            messagebox.showinfo("MS/MS hover debug", "No stored hover hitbox.")
            return

        tooltip = str(hit.get("text", ""))
        lines = [
            "Stored MS/MS hover hitbox",
            "",
            f"index: {hit.get('index')}",
            f"m/z: {hit.get('mz')}",
            f"intensity: {hit.get('intensity')}",
            f"relative_pct: {hit.get('relative_pct')}",
            f"formula_label: {hit.get('formula_label')!r}",
            "",
            f"canvas x: {hit.get('x')}",
            f"canvas y_top: {hit.get('y_top')}",
            f"canvas y_base: {hit.get('y_base')}",
            "",
            f"tooltip repr: {tooltip!r}",
        ]
        if self._msms_tooltip_bbox is not None:
            lines.extend([
                "",
                f"canvas tooltip bbox: {self._msms_tooltip_bbox}",
                f"canvas tooltip text repr: {self._msms_tooltip_text!r}",
            ])
        messagebox.showinfo("MS/MS hover debug", "\n".join(lines))

    def _hide_msms_tooltip(self, _event: Any = None) -> None:
        if hasattr(self, "_msms_canvas"):
            self._msms_canvas.delete("hover_tooltip")
        self._msms_tooltip_bbox = None
        self._msms_tooltip_text = ""

    def _on_msms_canvas_click(self, event: tk.Event) -> None:
        if self._msms_tooltip_bbox is None:
            return
        x0, y0, x1, y1 = self._msms_tooltip_bbox
        if x0 <= float(event.x) <= x1 and y0 <= float(event.y) <= y1:
            self._show_msms_tooltip_debug(event)

    def _fix_pane_sash(self) -> None:
        """Ensure the vertical PanedWindow sash splits space evenly."""
        try:
            height = self._right_pane.winfo_height()
            if height > 50:
                self._right_pane.sashpos(0, height // 2)
        except Exception:
            pass

    def _clear_msms_plot(self) -> None:
        self._msms_label_data = None
        self._msms_formula_labels = {}
        self._msms_plot_data = None
        self._msms_peak_hitboxes = []
        self._msms_last_tooltip_hit = None
        self._hide_msms_tooltip()
        self._msms_title_var.set("MS/MS Spectrum (select from left panel)")
        self._draw_msms_canvas()

    # ── utils ─────────────────────────────────────────────────────────────
    def _set_status(self, text: str) -> None:
        self._status_var.set(text)

    def _show_about(self) -> None:
        messagebox.showinfo(
            "About pyx500r WIFF2 Viewer",
            "pyx500r WIFF2 Viewer\n\n"
            "Pure-Python SCIEX X500R acquisition browser.\n"
            "https://github.com/ykcchong/pyx500r",
        )


# ── entry point ────────────────────────────────────────────────────────────


def main() -> None:
    """Launch the WIFF2 GUI application."""
    app = WiffGuiApp()
    app.mainloop()


if __name__ == "__main__":
    main()
