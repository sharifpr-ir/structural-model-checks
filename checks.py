"""Twelve small structures with exact answers, to check a structural model.

Build each one in your own software, read the listed result and compare it with
the exact value. Run this file to see the exact values next to the results of
the small solver in frame2d.py, and to write them to checks.csv.

Every member is an IPE 300 in steel, bending about its strong axis.
Units: kN, m, t, s.
"""
import csv
from math import floor, log10, pi, sqrt

from frame2d import Frame

E = 200e6  # kN/m2
A = 53.8e-4  # m2
I = 8356e-8  # m4
M = 0.0422  # t/m, the mass of the section only
L = 6.0  # m, span
H = 4.0  # m, column height
W = 10.0  # kN/m
P = 20.0  # kN
N = 8  # members per span
STEEL = {"E": E, "A": A, "I": I}


def simple_beam():
    f = Frame()
    n = f.line((0, 0), (L, 0), N, "xy", "y", w=-W, **STEEL)
    u, _, ends = f.solve()
    yield "Midspan deflection (mm)", 5 * W * L**4 / (384 * E * I) * 1e3, -u[n[N // 2], 1] * 1e3
    yield "Midspan moment (kN m)", W * L**2 / 8, abs(ends[N // 2, 2])


def cantilever():
    f = Frame()
    n = f.line((0, 0), (L, 0), N, "xyr", **STEEL)
    f.load(n[-1], fy=-P)
    u, r, _ = f.solve()
    yield "Tip deflection (mm)", P * L**3 / (3 * E * I) * 1e3, -u[n[-1], 1] * 1e3
    yield "Fixed-end moment (kN m)", P * L, r[n[0], 2]


def fixed_beam():
    f = Frame()
    n = f.line((0, 0), (L, 0), N, "xyr", "xyr", w=-W, **STEEL)
    u, r, _ = f.solve()
    yield "Midspan deflection (mm)", W * L**4 / (384 * E * I) * 1e3, -u[n[N // 2], 1] * 1e3
    yield "End moment (kN m)", W * L**2 / 12, r[n[0], 2]


def propped_cantilever():
    f = Frame()
    n = f.line((0, 0), (L, 0), N, "xyr", "y", w=-W, **STEEL)
    _, r, _ = f.solve()
    yield "Reaction at the roller (kN)", 3 * W * L / 8, r[n[-1], 1]
    yield "Fixed-end moment (kN m)", W * L**2 / 8, r[n[0], 2]


def two_spans():
    f = Frame()
    n = f.line((0, 0), (2 * L, 0), 2 * N, "xy", "y", w=-W, **STEEL)
    f.supports[3 * n[N] + 1] = 0.0
    _, r, ends = f.solve()
    yield "Middle reaction (kN)", 5 * W * L / 4, r[n[N], 1]
    yield "Moment over the middle support (kN m)", W * L**2 / 8, abs(ends[N, 2])


def settlement():
    f = Frame()
    n = f.line((0, 0), (L, 0), N, "xyr", "xyr", **STEEL)
    f.supports[3 * n[-1] + 1] = -0.010
    _, r, _ = f.solve()
    yield "End moment (kN m)", 6 * E * I * 0.010 / L**2, abs(r[n[0], 2])


def heated_bar():
    f = Frame()
    n = f.line((0, 0), (L, 0), N, "xyr", "xyr", strain=1.2e-5 * 30, **STEEL)
    _, r, _ = f.solve()
    yield "Axial compression (kN)", E * A * 1.2e-5 * 30, r[n[0], 0]


def portal_frame():
    f = Frame()
    rigid = {"E": E, "A": 1e4 * A, "I": I}  # the formula ignores axial strain
    a, b = f.node(0, 0, "xyr"), f.node(0, H)
    c, d = f.node(L, H), f.node(L, 0, "xyr")
    for i, j in ((a, b), (b, c), (c, d)):
        f.member(i, j, **rigid)
    f.load(b, fx=P)
    u, r, _ = f.solve()
    k = H / L
    yield "Base moment (kN m)", P * H / 2 * (3 * k + 1) / (6 * k + 1), r[a, 2]
    sway = P * H**3 / (12 * E * I) * (3 * k + 2) / (6 * k + 1)
    yield "Sway at beam level (mm)", sway * 1e3, u[b, 0] * 1e3


def two_bar_truss():
    f = Frame()
    # Pinned bars: free end rotations are removed because the bars carry no moment
    a, b = f.node(-3, 4, "xyr"), f.node(3, 4, "xyr")
    c = f.node(0, 0, "r")
    for i in (a, b):
        f.member(i, c, E, A, 0.0)
    f.load(c, fy=-P)
    u, _, ends = f.solve()
    yield "Bar tension (kN)", P / (2 * 0.8), ends[0, 3]
    yield "Joint deflection (mm)", P * 5 / (2 * E * A * 0.8**2) * 1e3, -u[c, 1] * 1e3


def column_buckling():
    cases = (
        ("pinned-pinned", "xy", "x", pi**2),
        ("fixed-free", "xyr", "", pi**2 / 4),
        ("fixed-pinned", "xyr", "x", 4.493409458**2),
        ("fixed-fixed", "xyr", "xr", 4 * pi**2),
    )
    for name, bottom, top, factor in cases:
        f = Frame()
        n = f.line((0, 0), (0, H), N, bottom, top, **STEEL)
        f.load(n[-1], fy=-1.0)
        yield f"Critical load, {name} (kN)", factor * E * I / H**2, f.buckling()[0]


def beam_vibration():
    f = Frame()
    f.line((0, 0), (L, 0), N, "xy", "y", m=M, **STEEL)
    exact = [(k * pi) ** 2 / (2 * pi) * sqrt(E * I / (M * L**4)) for k in (1, 2)]
    for k, (e, value) in enumerate(zip(exact, f.frequencies(2)), 1):
        yield f"Frequency of bending mode {k} (Hz)", e, value


def cantilever_vibration():
    f = Frame()
    f.line((0, 0), (0, H), N, "xyr", m=M, **STEEL)
    yield "First frequency (Hz)", 1.875104069**2 / (2 * pi) * sqrt(E * I / (M * H**4)), f.frequencies()[0]


CHECKS = [
    ("Simple beam, uniform load", simple_beam),
    ("Cantilever, tip load", cantilever),
    ("Fixed beam, uniform load", fixed_beam),
    ("Propped cantilever, uniform load", propped_cantilever),
    ("Two equal spans, uniform load", two_spans),
    ("Fixed beam, 10 mm settlement of one end", settlement),
    ("Bar fixed at both ends, heated by 30 K", heated_bar),
    ("Portal frame, side load at beam level", portal_frame),
    ("Two-bar truss, vertical load", two_bar_truss),
    ("Column buckling", column_buckling),
    ("Simple beam, natural frequencies", beam_vibration),
    ("Cantilever column, natural frequency", cantilever_vibration),
]


def results():
    for number, (title, check) in enumerate(CHECKS, 1):
        for quantity, exact, computed in check():
            yield number, title, quantity, exact, computed


def main():
    with open("checks.csv", "w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["check", "structure", "quantity", "exact", "frame2d", "difference_percent"])
        for number, title, quantity, exact, computed in results():
            difference = 100 * (computed / exact - 1)
            digits = max(0, 3 - floor(log10(exact)))
            row = [f"{exact:.{digits}f}", f"{computed:.{digits}f}", f"{abs(difference):.3f}"]
            writer.writerow([number, title, quantity, *row])
            print(f"{number:2d}  {title:41s} {quantity:39s}" + "".join(f"{v:>10s}" for v in row))


if __name__ == "__main__":
    main()
