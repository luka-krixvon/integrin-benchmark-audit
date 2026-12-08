#!/usr/bin/env python3
"""Export the Supporting Information tables that the manuscript promises as CSV.

Two of the SI items were described as CSV but existed only as Traditional-Chinese
console logs, which a reviewer cannot read and a journal cannot typeset. This script
writes them as structured English CSV, taking every value from the same source the
analysis uses rather than restating it:

  si_assay_conditions.csv      <- ASSAY in blind_baseline_diagnostics.py
  si_window_coverage_scan.csv  <- the 700/350 tiling arithmetic, recomputed here and
                                  checked against the closed form at every offset

Run:  python3 -I export_si.py
"""
import csv
import importlib.util
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# The PSICHIC featurisation window, as read from the pinned commit (see §6.4).
WINDOW = 700
STRIDE = 350


def load_assay():
    """Import ASSAY from the analysis script without running its main()."""
    path = os.path.join(HERE, "blind_baseline_diagnostics.py")
    spec = importlib.util.spec_from_file_location("_bbd", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["_bbd"] = mod
    spec.loader.exec_module(mod)
    return mod.ASSAY


SUBTYPE_LABEL = {
    "avb3": "alpha-v beta-3",
    "avb5": "alpha-v beta-5",
    "avb6": "alpha-v beta-6",
    "avb8": "alpha-v beta-8",
    "a5b1": "alpha-5 beta-1",
    "aIIbb3": "alpha-IIb beta-3",
}


def write_assay(assay):
    out = os.path.join(HERE, "si_assay_conditions.csv")
    with io.open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([
            "subtype_key", "subtype", "coating_protein", "coating_concentration_ug_per_ml",
            "internal_standard", "internal_standard_reference_IC50_nM",
        ])
        for key in ["avb3", "avb5", "avb6", "avb8", "a5b1", "aIIbb3"]:
            a = assay[key]
            conc = a["coat_ug_ml"]
            w.writerow([
                key,
                SUBTYPE_LABEL[key],
                a["coat"],
                "" if conc is None else ("%g" % conc),
                a["std"],
                "%g" % a["std_ref_nM"],
            ])
    print("wrote %s (6 subtypes)" % os.path.basename(out))
    return out


def safe_separation(i):
    """Largest j - i such that some 700-wide window starting at a multiple of 350
    contains both i and j. Window s covers [350 s, 350 s + 699]."""
    best = -1
    s = 0
    while 350 * s <= i:
        start = STRIDE * s
        if start <= i <= start + WINDOW - 1:
            best = max(best, start + WINDOW - 1 - i)
        s += 1
    return best


def write_window_scan():
    out = os.path.join(HERE, "si_window_coverage_scan.csv")
    rows, mismatches = [], 0
    for phase in range(STRIDE):
        measured = safe_separation(phase)
        predicted = WINDOW - 1 - phase          # closed form of §6.2
        agree = (measured == predicted)
        if not agree:
            mismatches += 1
        rows.append([phase, measured, predicted, "yes" if agree else "NO"])

    with io.open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["# PSICHIC featurisation window W = %d, stride = %d" % (WINDOW, STRIDE)])
        w.writerow(["# measured_max_separation: largest j-i for which some window holds both"])
        w.writerow(["# closed_form: W - 1 - (i mod stride), the prediction of Section 6.2"])
        w.writerow(["offset_i_mod_stride", "measured_max_separation",
                    "closed_form_prediction", "agree"])
        w.writerows(rows)

    measured_all = [r[1] for r in rows]
    guarantee = min(measured_all)
    mean = sum(measured_all) / float(len(measured_all))
    print("wrote %s (%d offsets)" % (os.path.basename(out), len(rows)))
    print("   closed form matches measurement at every offset : %s"
          % ("yes" if mismatches == 0 else "NO (%d mismatches)" % mismatches))
    print("   position-independent guarantee (worst offset)   : %d" % guarantee)
    print("   mean safe separation over offsets               : %.1f" % mean)
    if mismatches:
        raise SystemExit("closed form disagrees with measurement; refusing to ship this CSV")
    return out, guarantee, mean


def main():
    assay = load_assay()
    write_assay(assay)
    _, guarantee, mean = write_window_scan()
    # These two numbers appear in the manuscript; fail loudly if they ever drift.
    assert guarantee == 350, "guarantee drifted to %d" % guarantee
    assert abs(mean - 524.5) < 0.05, "mean drifted to %.2f" % mean
    print("\nboth SI tables written; the two manuscript numbers (350, 524.5) re-derived")


if __name__ == "__main__":
    main()
