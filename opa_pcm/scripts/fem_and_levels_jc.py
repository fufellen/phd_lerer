"""fem_and_levels.py with the 27.11.2026 phase-shifter data: Johnson-Christy gold, article geometry.

Same array model, metrics and figures as fem_and_levels.py; only the phase-shifter table changes and
the output goes to opa_pcm/results_jc. The source is the paper on the EIM applicability (reference
geometry: ridge 300 nm, PCM 120 nm, gold strip 100 x 10 nm, gold 0.524 + 10.742i):

  * FEM L_pi and attenuation - table 2 and 3 of that manuscript (COMSOL mode analysis);
  * EIM with TM on both stages - the same table (as in the paper, VIBR_T and APEDE-2026);
  * EIM with TE on the second stage - eim_geometry_series.csv of the 26.11.2026 recomputation
    (row base / ROOT / 300 / 120 / 10): L_pi = lambda / (2 dRe).

Run: python opa_pcm/scripts/fem_and_levels_jc.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fem_and_levels as F  # noqa: E402
import simulate_pcm_opa as S  # noqa: E402

LAM = 1.55


def lpi(na: float, nc: float) -> float:
    return LAM / (2.0 * abs(nc - na))


F.FEM = {
    "GSST": F.FemShifter("GSST", 0.9264, 0.0304, 7.3496, 1.0249,
                         lpi(2.1796577319987196, 2.9863919510402765)),
    "Sb2S3": F.FemShifter("Sb2S3", 2.7710, 0.0141, 0.0211, 4.8367,
                          lpi(1.8020333688600434, 2.0989211561440864)),
    "Sb2Se3": F.FemShifter("Sb2Se3", 2.1819, 0.0204, 0.0844, 3.0161,
                           lpi(2.0872991778854892, 2.446291569175458)),
}
S.RESULTS = S.RESULTS.parent / "results_jc"
S.RESULTS.mkdir(exist_ok=True)

if __name__ == "__main__":
    for k, v in F.FEM.items():
        print("%-7s Lpi FEM %.4f  EIM-TM %.4f (scale %.3f)  EIM-TE %.4f (scale %.3f)"
              % (k, v.lpi_fem_um, v.lpi_eim_tm_um, v.scale("eim_tm"), v.lpi_eim_te_um, v.scale("eim_te")))
    F.main()
