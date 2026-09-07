"""
Regression tests for the deformed-area measurement.

Run:  python src/test_growth_metrics.py
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "function"))

import fenics as fe
from run_model import build_mesh, solve
from growth_metrics import (deformed_area, relative_growth, vacuole_perimeter,
                            vacuole_area, n_components, INITIAL_AREA)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GEO = {"fused": "single_cell_hvac.geo", "fragmented": "single_cell_fvac.geo"}

# Analytic geometry: one disc of r = 2.8 vs nine discs with these radii.
R_FUSED = 2.8
R_FRAG = [0.75, 0.76, 0.79, 0.82, 0.99, 0.99, 0.99, 1.09, 1.13]

# Published values at P = 0.075 MPa. The fused figure is what the original
# alpha-shape pipeline reported and the exact method reproduces; the fragmented
# figure is the corrected one (the paper as submitted reported 6.53 %).
EXPECTED = {"fused": 5.5489, "fragmented": 6.1766}

failures = []


def check(name, got, want, tol):
    ok = abs(got - want) <= tol
    print(f"  {'PASS' if ok else 'FAIL'}  {name:44s} {got:.6f} (want {want:.6f} +/- {tol:g})")
    if not ok:
        failures.append(name)


import math

print("Geometry")
for tag, geo in GEO.items():
    dom = build_mesh(os.path.join(REPO, "data/in", geo))
    mesh = dom.mesh
    r = [R_FUSED] if tag == "fused" else R_FRAG
    check(f"{tag}: tonoplast length", vacuole_perimeter(mesh),
          2 * math.pi * sum(r), 0.02)
    check(f"{tag}: vacuolar area", vacuole_area(mesh),
          math.pi * sum(x * x for x in r), 0.02)
    check(f"{tag}: cytoplasm is one component", n_components(mesh), 1, 0)

    # The undeformed outline must come back as the exact outer square.
    V = fe.VectorFunctionSpace(mesh, "P", 1, dim=3)
    check(f"{tag}: undeformed outline area", deformed_area(fe.Function(V)),
          INITIAL_AREA, 1e-9)

print("\nSolved growth at P = 0.075 MPa")
for tag, geo in GEO.items():
    dom = build_mesh(os.path.join(REPO, "data/in", geo))
    sol, _ = solve(dom, 0.075)
    check(f"{tag}: relative growth (%)", relative_growth(sol) * 100,
          EXPECTED[tag], 0.01)

print("\nThe fragmented advantage")
doms = {t: build_mesh(os.path.join(REPO, "data/in", g)) for t, g in GEO.items()}
g_fused = relative_growth(solve(doms["fused"], 0.075)[0])
g_frag = relative_growth(solve(doms["fragmented"], 0.075)[0])
check("fragmented exceeds fused (pp)", (g_frag - g_fused) * 100, 0.6277, 0.01)

# Equal force rather than equal pressure: the advantage should reverse.
L_ratio = (vacuole_perimeter(doms["fused"].mesh)
           / vacuole_perimeter(doms["fragmented"].mesh))
g_eqf = relative_growth(solve(doms["fragmented"], 0.075 * L_ratio)[0])
check("at equal force, fragmented is lower (pp)", (g_eqf - g_fused) * 100,
      -2.2549, 0.01)

print("\n" + ("FAILED: " + ", ".join(failures) if failures else "All checks passed."))
sys.exit(1 if failures else 0)
