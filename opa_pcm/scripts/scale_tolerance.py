"""How accurate must the phase-shifter model be? Tolerance of a 1D OPA to the phase-scale error.

A device sized by an approximate model realizes phi = s * q, where q is the wrapped command and
s = L_pi(model) / L_pi(true). Sweep s and the target angle for N = 16, 32, 64 and a lossless
shifter (losses would only add the separate amplitude effect studied in fem_and_levels.py), and
record the worst pointing error, the worst ratio of target power to the calibrated device, the
worst side-lobe level, and whether the global maximum leaves the target lobe.

Output: opa_pcm/results_jc/scale_tolerance.csv and a console summary of the |s - 1| at which
eta / eta_cal first drops below 0.9 and 0.5 and at which a false global maximum first appears.
Run: python opa_pcm/scripts/scale_tolerance.py
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fem_and_levels as F  # noqa: E402
import simulate_pcm_opa as S  # noqa: E402

OUT = S.RESULTS.parent / "results_jc"
OUT.mkdir(exist_ok=True)
SCALES = np.round(np.arange(0.50, 2.001, 0.01), 3)
TARGETS = np.arange(-60.0, 60.01, 5.0)


def main() -> None:
    rows = []
    for n in (16, 32, 64):
        for s in SCALES:
            lossless = F.FemShifter("lossless", 1.0, 0.0, 0.0, float(s), float(s))
            worst_err, worst_ratio, worst_sll, false = 0.0, 1.0, -99.0, 0
            for t in TARGETS:
                m, _, _ = F.evaluate_fem(n, float(t), lossless, "eim_tm")
                c, _, _ = F.evaluate_fem(n, float(t), lossless, "fem")
                err = abs(m.pointing_error_deg)
                worst_err = max(worst_err, err)
                worst_ratio = min(worst_ratio, m.eta_target / c.eta_target)
                worst_sll = max(worst_sll, m.sll_db)
                false += int(err > m.beamwidth_3db_deg / 2)
            rows.append(dict(N=n, scale=float(s), max_pointing_err_deg=worst_err,
                             min_eta_ratio=worst_ratio, worst_sll_db=worst_sll, false_targets=false,
                             n_targets=len(TARGETS)))
    path = OUT / "scale_tolerance.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("[out]", path)
    for n in (16, 32, 64):
        rs = [r for r in rows if r["N"] == n]
        for name, cond in (("eta/eta_cal < 0.9", lambda r: r["min_eta_ratio"] < 0.9),
                           ("eta/eta_cal < 0.5", lambda r: r["min_eta_ratio"] < 0.5),
                           ("false maximum", lambda r: r["false_targets"] > 0),
                           ("SLL above -10 dB", lambda r: r["worst_sll_db"] > -10.0)):
            bad = [abs(r["scale"] - 1.0) for r in rs if cond(r)]
            lo = [r["scale"] for r in rs if cond(r) and r["scale"] < 1]
            hi = [r["scale"] for r in rs if cond(r) and r["scale"] > 1]
            print("N=%2d %-18s first at s = %s (below 1), %s (above 1)"
                  % (n, name, ("%.2f" % max(lo)) if lo else "-", ("%.2f" % min(hi)) if hi else "-"))
    for s in (0.94, 0.99, 1.04, 1.11, 1.38, 1.75):
        r = min((r for r in rows if r["N"] == 32), key=lambda r: abs(r["scale"] - s))
        print("N=32 s=%.2f: max err %.2f deg, min eta ratio %.3f, worst SLL %.2f dB, false %d/%d"
              % (r["scale"], r["max_pointing_err_deg"], r["min_eta_ratio"], r["worst_sll_db"],
                 r["false_targets"], r["n_targets"]))


if __name__ == "__main__":
    main()
