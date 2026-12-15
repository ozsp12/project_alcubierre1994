"""Regression checks use Alcubierre's original shift throughout."""
import csv
from collections import Counter
from pathlib import Path
import re
import sys
import tempfile
import unittest

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
from checks import Audit
from geometry import beta, D, n, shift, t, x, y, z
from experiments import f, df
from probes import evaluate, POINTS
from reports import render
from results import CATALOG, FIGURES
from run import calculate, generate, verify_assets, compare_calculations


class CalculationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.run_data = calculate()
        cls.h, cls.audit, cls.samples, cls.probes, cls.results = cls.run_data
        cls.assets = ROOT/"assets"
        cls.guide = ROOT/"guide"

    def test_original_shift_and_normal(self):
        h = self.h
        self.assertEqual(shift, sp.Matrix([beta, 0, 0]))
        self.assertEqual(h.g[0, 1], beta)
        self.assertEqual(h.inverse[0, 1], beta)
        self.assertEqual(n, sp.Matrix([1, -beta, 0, 0]))
        self.assertEqual(h.g*n, sp.Matrix([-1, 0, 0, 0]))
        self.assertEqual(h.g.det(), -1)
        self.assertEqual(D(x), -beta)
        self.assertEqual(dict(self.results[12])["beta_c"], -sp.Symbol("v_s", positive=True))

    def test_cross_term_and_null_slopes(self):
        dt, dx, dy, dz = sp.symbols("dt dx dy dz")
        tangent = sp.Matrix([dt, dx, dy, dz])
        interval = -dt**2+(dx+beta*dt)**2+dy**2+dz**2
        self.assertEqual(sp.expand((tangent.T*self.h.g*tangent)[0]-interval), 0)
        for d, (k, _) in zip((1, -1), self.h.axial):
            self.assertEqual(k[1], -beta+d)
            self.assertEqual(sp.expand((k.T*self.h.g*k)[0]), 0)

    def test_shift_gradient_signs(self):
        h = self.h
        self.assertEqual(h.connection[0, 1, 1], -beta.diff(x))
        self.assertEqual(h.K[0, 0], beta.diff(x))
        self.assertEqual(h.K[0, 1], beta.diff(y)/2)
        self.assertEqual(h.theta, -beta.diff(x))
        self.assertEqual(sp.expand(16*sp.pi*h.momentum[0]-beta.diff(y,2)-beta.diff(z,2)), 0)
        self.assertEqual(sp.expand(32*sp.pi*h.energy+beta.diff(y)**2+beta.diff(z)**2), 0)

    def test_scalar_and_planar_burgers_sign(self):
        curvature = beta.diff(t, x)-beta.diff(x)**2-beta*beta.diff(x,2)
        scalar = -2*curvature + (beta.diff(y)**2 + beta.diff(z)**2)/2
        self.assertEqual(sp.expand(self.h.scalar-scalar), 0)
        b = sp.Function("beta")(t, x)
        planar = dict(self.results[31])
        self.assertEqual(planar["burgers"], b.diff(t)-b*b.diff(x))
        self.assertEqual(sp.expand(planar["G_plane"][2,2]-planar["burgers"].diff(x)), 0)
        solution = -x/(1+t)
        self.assertEqual(sp.simplify(planar["burgers"].subs(b, solution).doit()), 0)

    def test_space_independent_shift_is_flat(self):
        constant_in_space = sp.sin(t)
        self.assertTrue(all(v.subs(beta, constant_in_space).doit() == 0
                            for v in self.h.mixed.values()))

    def test_exact_stencil_coverage_and_values(self):
        expected = {"metric":16, "inverse":16, "connection":64,
                    "Riemann":256, "Ricci":16, "Einstein":16, "scalar":1}
        for point in POINTS:
            rows = [r for r in self.probes if r[3:7] == point]
            self.assertEqual(Counter(r[1] for r in rows), expected)
            self.assertEqual(len({(r[1], r[2]) for r in rows}), sum(expected.values()))
            for row in rows:
                self.assertTrue(row[8].is_Rational and row[9].is_Rational)
                self.assertEqual(row[8], row[9])
                self.assertEqual(row[10], 0)

    def test_reversed_cross_term_is_detected(self):
        from copy import copy
        mutated = copy(self.h)
        mutated.g = mutated.g.copy()
        mutated.g[0, 1] = mutated.g[1, 0] = -beta
        with self.assertRaisesRegex(ArithmeticError, "stencil / metric"):
            evaluate(mutated, Audit())

    def test_one_changed_riemann_component_is_detected(self):
        from copy import copy
        mutated = copy(self.h)
        mutated.mixed = dict(mutated.mixed)
        mutated.mixed[0, 1, 0, 1] += 1
        with self.assertRaisesRegex(ArithmeticError, "stencil / Riemann"):
            evaluate(mutated, Audit())

    def test_empty_nonfinite_and_failed_checks_are_rejected(self):
        audit = Audit()
        with self.assertRaises(ValueError):
            audit.zero(1, "empty", [])
        with self.assertRaises(ArithmeticError):
            audit.zero(1, "symbolic", [sp.Rational(1, 100000)])
        for bad in [np.nan, np.inf, -np.inf, -1e-9]:
            with self.assertRaises(ArithmeticError):
                audit.bound(1, "numerical", [bad], 1e-12)
        self.assertEqual(audit.rows, [])

    def test_profile_and_derivative(self):
        for k in (2, 4, 8):
            u = np.array([0., .4, .8, 1., 1.2, 1.9])
            du = 1e-6
            finite = (f(u+du,k)-f(u-du,k))/(2*du)
            np.testing.assert_allclose(df(u,k), finite, rtol=1e-7, atol=2e-10)
            self.assertEqual(f(0.,k), 1.)
            self.assertTrue(np.all(df(u[1:],k)<0))

    def test_oblique_ray_original_metric(self):
        for row in self.samples["oblique"]:
            time, xx, yy, zz, kt, kx, ky, kz = row[1:9]
            radius = np.linalg.norm([xx-.6*time, yy, zz])
            value = -.6*f(radius, 4)
            self.assertLess(abs(-kt**2+(kx+value*kt)**2+ky**2+kz**2), 2e-9)
            self.assertAlmostEqual(row[13]+.6*row[14], -1., delta=2e-9)

    def test_all_verifications_have_data_and_tests(self):
        self.assertEqual(set(self.results), set(range(1,35)))
        self.assertEqual(set(r[0] for r in self.audit.rows), set(self.results))
        counts = Counter(row[1] for row in self.audit.details)
        for number, name, kind, count, maximum, tolerance, status, group in self.audit.rows:
            self.assertEqual(counts[group], count)
            self.assertGreater(count, 0)
            self.assertEqual(status, "PASS")
            self.assertLessEqual(maximum, tolerance)
            self.assertTrue(self.results[number])

    def test_tex_contains_actual_expressions_and_test_ids(self):
        for number, (stem, _, _) in CATALOG.items():
            source = (self.guide/"tex"/(stem+".tex")).read_text()
            self.assertEqual(source, render(number, self.h, self.results[number],
                                            self.audit, self.probes, self.samples))
            self.assertIn(r"g_{tx}=\beta", source)
            self.assertNotRegex(source, r"\bB\b")
            for row in self.audit.rows:
                if row[0] == number:
                    self.assertIn(row[7]+" & ", source)
            self.assertTrue((self.guide/"pdf"/(stem+".pdf")).read_bytes().startswith(b"%PDF-"))
        self.assertFalse(list((ROOT/"src").glob("*.tex")))

    def test_data_and_guide_layout(self):
        self.assertEqual({p.name for p in self.assets.iterdir()}, {"data"})
        self.assertTrue(all(p.is_file() and p.suffix == ".csv"
                            for p in (self.assets/"data").iterdir()))
        names = {entry[0] for entry in CATALOG.values()}
        for suffix in ("pdf", "tex"):
            self.assertEqual({p.name for p in (self.guide/suffix).iterdir()},
                             {name+"."+suffix for name in names})
        self.assertEqual({p.name for p in (self.guide/"figures").iterdir()},
                         {name+".png" for name in FIGURES.values()})
        for number, (stem, _, source) in CATALOG.items():
            path = self.guide/"tex"/(stem+".tex")
            text = path.read_text()
            self.assertIn("assets/data/"+source.replace("_", r"\_")+".csv", text)
            self.assertTrue((self.assets/"data"/(source+".csv")).is_file())
            if number in FIGURES:
                rel = "../figures/"+FIGURES[number]+".png"
                self.assertIn(rel, text)
                self.assertTrue((path.parent/rel).is_file())

    def test_local_guide_links(self):
        for path in [ROOT/"README.md", *self.guide.glob("*.md")]:
            for target in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf-8")):
                if target.startswith(("http://", "https://", "mailto:", "#")):
                    continue
                relative = target.split("#", 1)[0]
                self.assertTrue((path.parent/relative).exists(), f"{path.name}: {target}")

    def test_csv_residuals_and_exact_sign(self):
        with (self.assets/"data/metric.csv").open(newline="") as fobj:
            component = {(r["quantity"],r["indices"]):r["expression"]
                         for r in csv.DictReader(fobj)}
        for what in ["g_down", "g_up"]:
            self.assertEqual(component[what,"01"], "beta(t, x, y, z)")
        with (self.assets/"data/residuals.csv").open(newline="") as fobj:
            entries = list(csv.DictReader(fobj))
        self.assertEqual(len(entries), len(self.audit.details))
        for r in entries:
            self.assertLessEqual(abs(float(r["signed_residual"])),float(r["tolerance"]))

    def test_rebuild_and_tamper_detection(self):
        verify_assets(ROOT)
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)
            (out/"guide").mkdir()
            section = out/"guide"/"01_local_measurements.md"
            section.write_text("Editable chapter")
            generate(out, self.run_data, plots=False)
            self.assertEqual(section.read_text(), "Editable chapter")
            self.assertEqual({p.name for p in (out/"assets").iterdir()}, {"data"})
            compare_calculations(out, ROOT)
            path = out/"guide"/"tex"/"01_metric.tex"
            path.write_text(path.read_text().replace(r"g_{tx}=\beta", r"g_{tx}=-\beta"))
            with self.assertRaisesRegex(ValueError, "01_metric"):
                compare_calculations(out, ROOT)


if __name__ == "__main__":
    unittest.main()

