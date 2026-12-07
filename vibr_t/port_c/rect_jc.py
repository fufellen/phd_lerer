# -*- coding: utf-8 -*-
"""Столбики статьи 1 по программе для прямоугольных столбиков (vibr_rect) с оптическими постоянными
Джонсона и Кристи (Phys. Rev. B 6, 4370 (1972)) - пересчёт рисунков статьи по замечанию рецензента.

Таблицы - composite_ema (49 точек, 188-1937 нм), между узлами проницаемость интерполируется линейно
(те же функции lerer_grcwa.eps_*_jc, что в расчётах методом Фурье-мод).

Ряды:
  Au_MG, Au_Bruggeman, Au_MLWA15  - формулы (1), (2), (1) с поправкой (3) при радиусе 15 нм;
  Au_linear                       - исправленная формула (4): eps_m + C*chi, chi = 3 eps_m K;
  Cu_MG, Ag_MG                    - формула (1), другие металлы;
  Cu_MG_n2.5_h125, Cu_MG_n3.0_h125 - рис. 7: матрица столбиков и слоя n = 2,5 и 3, высота столбика 125 нм.

  python rect_jc.py spectra [потоков] [часов]   спектры 400-750 нм, шаг 5 нм -> results/port_c_rect_jc.csv
  python rect_jc.py point <ряд> <lambda>          одна точка на экран (проба и замер времени)
  python rect_jc.py fourier [nG]                  метод Фурье-мод для тех же рядов, шаг 50 нм -> results/port_c_rect_jc_fourier.csv
  python rect_jc.py compare                       сводка -> results/port_c_rect_jc_compare.txt

Файлы дозаписываются: прерванный прогон продолжается той же командой.
"""
import csv
import math
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent / "metasurface_grcwa" / "scripts")]
import lerer_grcwa as L  # noqa: E402
import vibr_rect as V  # noqa: E402

RES = HERE.parent / "results"
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

C_FILL = 0.10
BASIS = (50, 5, 5)
METAL = {"Au": L.eps_au_jc, "Cu": L.eps_cu_jc, "Ag": L.eps_ag_jc}
# ряд: (металл, правило, показатель матрицы, высота столбика нм)
SERIES = {
    "Au_MG": ("Au", "MG", 1.77, 100.0),
    "Au_Bruggeman": ("Au", "Bruggeman", 1.77, 100.0),
    "Au_MLWA15": ("Au", "MLWA15", 1.77, 100.0),
    "Au_linear": ("Au", "dilute", 1.77, 100.0),
    "Cu_MG": ("Cu", "MG", 1.77, 100.0),
    "Ag_MG": ("Ag", "MG", 1.77, 100.0),
    "Cu_MG_n2.5_h125": ("Cu", "MG", 2.5, 125.0),
    "Cu_MG_n3.0_h125": ("Cu", "MG", 3.0, 125.0),
}


MAIN = list(SERIES)
# дополнительный ряд: серебро с поправкой на конечный радиус частиц (3) - насколько резонанс формулы (1)
# с постоянными массивного металла уширяется при учёте размера
SERIES["Ag_MLWA15"] = ("Ag", "MLWA15", 1.77, 100.0)


def eps_series(name, lam):
    """Проницаемость композита ряда при Im eps >= 0 и решётка этого ряда."""
    metal, rule, n_m, h = SERIES[name]
    eh = complex(n_m ** 2, 0.0)
    return L.MIXING[rule](eh, METAL[metal](lam), C_FILL, lam), V.Grating(h_pillar=h)


def done_keys(path, names):
    if not path.exists():
        return set()
    with open(path, encoding="utf-8") as f:
        return {tuple(r[n] for n in names) for r in csv.DictReader(f)}


def solve_point(name, lam, basis=BASIS):
    e, g = eps_series(name, lam)
    # 400 нм = период: порог порядков (+-1, 0) в воздухе, Vvod.c уводит с него множителем 1.00001
    x = lam * 1.00001 if lam == g.period else lam
    try:
        r = V.solve(g, x, e, e, V.Basis(*basis), timeout=3000)
    except RuntimeError:
        # NaN на отдельной точной длине волны: сдвиг на 0,01 %
        r = V.solve(g, x * 1.0001, e, e, V.Basis(*basis), timeout=3000)
    return e, r


def spectra(workers=3, hours=6.0, fine=False, only=None):
    """fine=False: сетка 5 нм по всем рядам. fine=True: добавка для рисунков - шаг 1 нм на 600-750 нм для всех рядов
    (слой там частично прозрачен, спектры осциллируют с периодом 25-35 нм) и шаг 2 нм на 400-600 нм для серебра
    и для матрицы n = 2,5 и 3, у которых особенности есть и в коротковолновой части."""
    RES.mkdir(exist_ok=True)
    path = RES / "port_c_rect_jc.csv"
    head = "series lambda_nm N_g M_z M_xy Re_eps Im_eps R T A seconds".split()
    done = done_keys(path, head[:5])
    if fine:
        pairs = [(s, float(x)) for x in range(600, 751) for s in MAIN]
        pairs += [(s, float(x)) for x in range(400, 600, 2) for s in ("Ag_MG", "Cu_MG_n2.5_h125", "Cu_MG_n3.0_h125")]
    else:
        lams = [float(x) for x in range(400, 751, 5)]
        # сначала сетка 50 нм по всем рядам, затем 10 нм, затем 5 нм: прерванный прогон оставляет полные редкие спектры
        order = sorted(lams, key=lambda x: (0 if x % 50 == 0 else 1 if x % 10 == 0 else 2, x))
        pairs = [(s, lam) for lam in order for s in (only or MAIN)]
    jobs = [(s, lam) for s, lam in pairs
            if (s, "%g" % lam, str(BASIS[0]), str(BASIS[1]), str(BASIS[2])) not in done]
    print("заданий", len(jobs), "потоков", workers, "предел, ч", hours, flush=True)
    t0 = time.time()
    new = not path.exists()

    def one(j):
        if time.time() - t0 > hours * 3600:
            return j, None, None
        e, r = solve_point(*j)
        return j, e, r

    with open(path, "a", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        if new:
            w.writerow(head)
        with ThreadPoolExecutor(workers) as ex:
            for k, (j, e, r) in enumerate(ex.map(one, jobs)):
                if r is None:
                    continue
                w.writerow([j[0], "%g" % j[1], *BASIS, "%.6f" % e.real, "%.6f" % e.imag, r["R"], r["T"], r["A"],
                            round(r["seconds"], 1)])
                f.flush()
                if k % 8 == 0:
                    print(k, j, "A=%.4f, %.0f с на точку, всего %.0f с" % (r["A"], r["seconds"], time.time() - t0), flush=True)
    print("готово" if time.time() - t0 <= hours * 3600 else "остановлено по пределу времени", flush=True)


def fourier(ng=221):
    RES.mkdir(exist_ok=True)
    path = RES / "port_c_rect_jc_fourier.csv"
    head = "series lambda_nm nG R T A seconds".split()
    done = done_keys(path, head[:3])
    new = not path.exists()
    with open(path, "a", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        if new:
            w.writerow(head)
        for lam in [float(x) for x in range(400, 751, 50)]:
            for s in MAIN:
                if (s, "%g" % lam, str(ng)) in done:
                    continue
                e, g = eps_series(s, lam)
                layers = [L.Pillar(g.h_pillar / 1000.0, g.ax / 1000.0, g.ay / 1000.0, e, 1.0 + 0j, "square", 0.0, "pillars"),
                          L.Uniform(g.h_layer / 1000.0, e, "comp"),
                          L.Uniform(g.h_buffer / 1000.0, g.n_buffer ** 2 + 0j, "spacer")]
                t0 = time.time()
                r = L.solve(lam, g.period / 1000.0, layers, eps_sub=g.n_sub ** 2 + 0j, nG=ng)
                w.writerow([s, "%g" % lam, ng, "%.6f" % r.R, "%.6f" % r.T, "%.6f" % r.A, round(time.time() - t0, 1)])
                f.flush()
                print(s, lam, ng, "R=%.5f A=%.5f %.0f с" % (r.R, r.A, time.time() - t0), flush=True)


CONV_POINTS = [("Ag_MG", 440.0), ("Ag_MG", 450.0), ("Ag_MG", 600.0), ("Ag_MG", 750.0),
               ("Cu_MG_n3.0_h125", 450.0), ("Cu_MG_n3.0_h125", 690.0), ("Cu_MG_n3.0_h125", 750.0),
               ("Cu_MG_n2.5_h125", 640.0), ("Cu_MG_n2.5_h125", 750.0), ("Au_MG", 550.0), ("Au_MG", 700.0)]


def converge(what="prog", workers=5):
    """Сходимость в точках, где программа и метод Фурье-мод при 221 гармонике расходятся сильнее всего.
    what = prog: базисы программы; what = fmm: число гармоник метода Фурье-мод. -> results/port_c_rect_jc_convergence.csv"""
    RES.mkdir(exist_ok=True)
    # два файла: расчёты программы и метода Фурье-мод могут идти одновременно и не должны писать в один файл
    path = RES / ("port_c_rect_jc_convergence.csv" if what == "prog" else "port_c_rect_jc_convergence_fmm.csv")
    head = "series lambda_nm method param R T A seconds".split()
    done = done_keys(path, head[:4])
    new = not path.exists()
    with open(path, "a", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        if new:
            w.writerow(head)
        if what == "prog":
            bases = [(50, 5, 5), (50, 5, 7), (100, 5, 5), (100, 5, 9)]
            jobs = [(s, lam, b) for b in bases for s, lam in CONV_POINTS
                    if (s, "%g" % lam, "prog", "%d-%d-%d" % b) not in done]
            print("заданий", len(jobs), flush=True)

            def one(j):
                t0 = time.time()
                e, r = solve_point(j[0], j[1], j[2])
                return j, r, time.time() - t0

            with ThreadPoolExecutor(workers) as ex:
                for j, r, dt in ex.map(one, jobs):
                    w.writerow([j[0], "%g" % j[1], "prog", "%d-%d-%d" % j[2], r["R"], r["T"], r["A"], round(dt, 1)])
                    f.flush()
                    print(j, "A=%.4f %.0f с" % (r["A"], dt), flush=True)
        else:
            for ng, nx in ((221, 120), (441, 120), (841, 160)):
                for s, lam in CONV_POINTS:
                    if (s, "%g" % lam, "fmm", str(ng)) in done:
                        continue
                    e, g = eps_series(s, lam)
                    layers = [L.Pillar(g.h_pillar / 1000.0, g.ax / 1000.0, g.ay / 1000.0, e, 1.0 + 0j, "square", 0.0, "pillars"),
                              L.Uniform(g.h_layer / 1000.0, e, "comp"),
                              L.Uniform(g.h_buffer / 1000.0, g.n_buffer ** 2 + 0j, "spacer")]
                    t0 = time.time()
                    r = L.solve(lam, g.period / 1000.0, layers, eps_sub=g.n_sub ** 2 + 0j, nG=ng, nx=nx)
                    w.writerow([s, "%g" % lam, "fmm", ng, "%.6f" % r.R, "%.6f" % r.T, "%.6f" % r.A, round(time.time() - t0, 1)])
                    f.flush()
                    print(s, lam, ng, "A=%.5f %.0f с" % (r.A, time.time() - t0), flush=True)
    print("готово", flush=True)


def compare():
    prog, four = {}, {}
    for r in csv.DictReader(open(RES / "port_c_rect_jc.csv", encoding="utf-8")):
        prog.setdefault(r["series"], {})[float(r["lambda_nm"])] = (float(r["R"]), float(r["T"]), float(r["A"]))
    fpath = RES / "port_c_rect_jc_fourier.csv"
    if fpath.exists():
        for r in csv.DictReader(open(fpath, encoding="utf-8")):
            four.setdefault(r["series"], {})[float(r["lambda_nm"])] = (float(r["R"]), float(r["T"]), float(r["A"]))
    out = ["Программа для прямоугольных столбиков, базис (%d, %d, %d), постоянные Джонсона и Кристи." % BASIS, ""]
    for s in SERIES:
        if s not in prog:
            continue
        lams = sorted(prog[s])
        a = {x: prog[s][x][2] for x in lams}
        rdb = {x: 10 * math.log10(prog[s][x][0]) for x in lams if prog[s][x][0] > 0}
        line = "%-16s точек %d; A(700) %s, A(750) %s; min A %.4f при %g нм; max 10lgR %.2f дБ при %g нм" % (
            s, len(lams), "%.4f" % a[700.0] if 700.0 in a else "-", "%.4f" % a[750.0] if 750.0 in a else "-",
            min(a.values()), min(a, key=a.get), max(rdb.values()), max(rdb, key=rdb.get))
        below = [x for x in sorted(rdb) if rdb[x] < -18.0]
        line += "; ниже -18 дБ точек %d из %d" % (len(below), len(rdb))
        if s in four:
            common = [x for x in lams if x in four[s]]
            if common:
                d = [abs(prog[s][x][2] - four[s][x][2]) for x in common]
                i = d.index(max(d))
                line += "; |A - Фурье-мод| до %.4f (%g нм, точек %d)" % (d[i], common[i], len(common))
        out.append(line)
    text = "\n".join(out)
    (RES / "port_c_rect_jc_compare.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "extra":
        spectra(int(sys.argv[2]) if len(sys.argv) > 2 else 3, 1.0, only=["Ag_MLWA15"])
    elif cmd in ("spectra", "fine"):
        spectra(int(sys.argv[2]) if len(sys.argv) > 2 else 3, float(sys.argv[3]) if len(sys.argv) > 3 else 6.0, fine=(cmd == "fine"))
    elif cmd == "point":
        t = time.time()
        e, r = solve_point(sys.argv[2], float(sys.argv[3]))
        print(sys.argv[2], sys.argv[3], "eps = %.4f%+.4fi" % (e.real, e.imag),
              "R = %.5f (%.2f дБ), T = %.5f, A = %.4f, %.0f с" % (r["R"], 10 * math.log10(r["R"]), r["T"], r["A"], time.time() - t))
    elif cmd == "fourier":
        fourier(int(sys.argv[2]) if len(sys.argv) > 2 else 221)
    elif cmd == "converge":
        converge(sys.argv[2] if len(sys.argv) > 2 else "prog", int(sys.argv[3]) if len(sys.argv) > 3 else 5)
    elif cmd == "compare":
        compare()
