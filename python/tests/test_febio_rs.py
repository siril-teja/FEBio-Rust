"""Tests for the febio_rs driver. Run tests need febio4 (FEBIO4=... or a repo build)."""
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import febio_rs as fr  # noqa: E402

GEN = os.path.join(HERE, "..", "..", "rust", "bench", "gen_model.py")


def make_model(d, steps=2):
    feb = os.path.join(d, "block.feb")
    subprocess.run([sys.executable, GEN, "--n", "3", "--steps", str(steps), "--solver", "rust", "-o", feb],
                   check=True, capture_output=True)
    return feb


try:
    FEBIO = fr.find_febio()
except FileNotFoundError:
    FEBIO = None


class TestFeb(unittest.TestCase):
    def test_set_and_get(self):
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            out = os.path.join(d, "edited.feb")
            fr.set_values(feb, out, {"Control/time_steps": 7, "Control/solver@type": "solid"})
            self.assertEqual(fr.get_value(out, "Control/time_steps"), "7")
            self.assertEqual(fr.get_value(out, "Control/solver@type"), "solid")
            with self.assertRaises(KeyError):
                fr.set_values(feb, out, {"Control/no_such_thing": 1})


@unittest.skipIf(FEBIO is None, "febio4 not found")
class TestRun(unittest.TestCase):
    def test_run_summary_plot_determinism(self):
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            a = fr.run(feb, solver="rust", threads=2, workdir=os.path.join(d, "a"), check=True, engine="febio")
            b = fr.run(feb, solver="rust", threads=1, workdir=os.path.join(d, "b"), check=True, engine="febio")
            s = a.summary()
            self.assertTrue(s["ok"])
            self.assertGreater(s["iterations"], 0)
            self.assertEqual(s["iterations"], b.summary()["iterations"])
            pa, pb = a.plot(last_only=False), b.plot(last_only=False)
            self.assertEqual(len(pa.states), 3)          # initial state + 2 steps
            self.assertEqual(pa.states, pb.states)       # bitwise equal for 1 and 2 threads
            self.assertIn("displacement", [v[0] for v in pa.vars])

    def test_sweep_matches_sequential_runs(self):
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d, steps=2)
            cases = fr.grid({"Control/time_steps": [1, 2]})
            self.assertEqual(cases, [{"Control/time_steps": 1}, {"Control/time_steps": 2}])
            par = fr.sweep(feb, cases, os.path.join(d, "par"), threads=1, jobs=2, engine="febio")
            seq = fr.sweep(feb, cases, os.path.join(d, "seq"), threads=1, jobs=1, engine="febio")
            self.assertTrue(all(r.ok for r in par + seq))
            self.assertEqual([len(r.plot(last_only=False).states) for r in par], [2, 3])
            for a, b in zip(par, seq):
                self.assertEqual(a.plot(last_only=False).states, b.plot(last_only=False).states)
            # febio4's own peak memory; jobs=None plans from case 0 and memory
            self.assertGreater(par[0].summary()["peak_rss_mb"], 1.0)
            auto = fr.sweep(feb, cases, os.path.join(d, "auto"), threads=1, engine="febio")
            self.assertGreaterEqual(fr.sweep.jobs_used, 1)
            self.assertEqual([r.plot(last_only=False).states for r in auto],
                             [r.plot(last_only=False).states for r in seq])

    def test_failure_is_reported(self):
        with tempfile.TemporaryDirectory() as d:
            bad = os.path.join(d, "bad.feb")
            with open(bad, "w") as f:
                f.write("<febio_spec version='4.0'><Nonsense/></febio_spec>")
            for engine in ("febio", "auto"):   # auto: the core rejects it, febio4 reports it
                r = fr.run(bad, workdir=d, engine=engine)
                self.assertFalse(r.ok)
                with self.assertRaises(RuntimeError):
                    fr.run(bad, workdir=d, check=True, engine=engine)


try:
    from febio_rs import core
    CORE = core.available()
except ImportError:  # NumPy missing
    CORE = False


@unittest.skipUnless(CORE, "febio_rs._core not built (python -m febio_rs build-core)")
class TestCore(unittest.TestCase):
    def test_solve_arrays_files_and_thread_independence(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            a = core.solve(feb, threads=1, workdir=os.path.join(d, "a"), check=True)
            b = core.solve(feb, threads=3, workdir=os.path.join(d, "b"))
            info = core.read(feb)
            n = len(info["node_ids"])
            self.assertEqual(a.u.shape, (n, 3))
            self.assertEqual(a.x0.shape, (n, 3))
            self.assertTrue(np.array_equal(a.node_ids, info["node_ids"]))
            self.assertEqual(len(a.steps), 2)
            self.assertGreater(a.summary()["iterations"], 0)
            self.assertGreater(np.abs(a.u).max(), 0.0)
            # bitwise equal for 1 and 3 threads
            self.assertTrue(np.array_equal(a.u, b.u))
            self.assertEqual(a.steps, b.steps)
            # FEBio plot file: initial state + 2 steps, last displacement = u (float32)
            p = a.plot(last_only=False)
            self.assertEqual(len(p.states), 3)
            self.assertEqual(p.states, b.plot(last_only=False).states)
            self.assertIn("displacement", [v[0] for v in p.vars])

    def test_text_input_errors_and_failure(self):
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            with open(feb) as f:
                text = f.read()
            r = core._module().solve(text=text, threads=2)
            self.assertTrue(r["ok"])
            with self.assertRaises(ValueError):
                core.solve(os.path.join(d, "missing.feb"))
            with self.assertRaises(ValueError):
                core._module().solve(text="<febio_spec version='4.0'><Nonsense/></febio_spec>")

    def test_core_sweep_in_threads(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d, steps=2)
            cases = fr.grid({"Control/time_steps": [1, 2]})
            par = fr.sweep(feb, cases, os.path.join(d, "par"), threads=1, jobs=2, engine="core")
            seq = fr.sweep(feb, cases, os.path.join(d, "seq"), threads=2, jobs=1, engine="core")
            self.assertTrue(all(r.ok for r in par + seq))
            self.assertEqual([len(r.steps) for r in par], [1, 2])
            for x, y in zip(par, seq):
                self.assertTrue(np.array_equal(x.u, y.u))

    def test_vtk_plot_and_no_plot(self):
        import glob
        import numpy as np
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            v = core.solve(feb, threads=2, workdir=os.path.join(d, "v"), plot_format="vtk", check=True)
            stem = os.path.join(d, "v", os.path.splitext(os.path.basename(feb))[0])
            self.assertEqual(len(glob.glob(stem + ".*.vtk")), 3)
            self.assertTrue(os.path.exists(stem + ".vtk.series"))
            with open(stem + ".2.vtk") as f:
                self.assertEqual(f.readline().strip(), "# vtk DataFile Version 3.0")
            with self.assertRaises(ValueError):
                v.plot()
            z = core.solve(feb, threads=2, workdir=os.path.join(d, "z"), plot_format="vtk.gz", check=True)
            self.assertEqual(z.plot_format, "vtk.gz")
            import gzip
            with gzip.open(os.path.join(d, "z", os.path.basename(stem) + ".2.vtk.gz"), "rt") as f, \
                    open(stem + ".2.vtk") as g:
                self.assertEqual(f.read(), g.read())
            n = core.solve(feb, threads=2, workdir=os.path.join(d, "n"), plot=False, check=True)
            self.assertEqual(glob.glob(os.path.join(d, "n", "*.xplt")) + glob.glob(os.path.join(d, "n", "*.vtk")), [])
            self.assertTrue(np.array_equal(v.u, n.u))
            self.assertEqual(v.qoi(), n.qoi())
            # sweeps write no plot file by default
            rs = fr.sweep(feb, [{}], os.path.join(d, "s"), engine="core")
            self.assertEqual(glob.glob(os.path.join(d, "s", "case_0", "*.xplt")), [])
            self.assertTrue(os.path.exists(rs[0].log_path))

    def test_memory_report(self):
        from febio_rs import mem
        from febio_rs.sweep import per_run_mb
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            r = core.solve(feb, workdir=d, plot=False, check=True)
            s = r.summary()
            self.assertGreater(s["solver_mb"], 0.0)
            self.assertEqual(set(r.memory) >= {"pattern", "lin: factor"}, True)
            self.assertGreater(s["peak_rss_mb"], 1.0)
            self.assertGreater(per_run_mb(r), 0.0)
            self.assertGreater(mem.available_mb(), 0.0)
            rs = fr.sweep(feb, [{}, {}, {}], os.path.join(d, "s"), engine="core")
            self.assertTrue(all(x.ok for x in rs))
            self.assertGreaterEqual(fr.sweep.jobs_used, 1)
            self.assertTrue((rs[0].u == rs[2].u).all())

    def test_qoi_record(self):
        import hashlib
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            rows = {}
            for t in (1, 3):
                r = core.solve(feb, threads=t, workdir=os.path.join(d, f"t{t}"), plot=False, check=True)
                with open(r.record_path) as f:
                    text = f.read()
                with open(r.feb, "rb") as f:
                    self.assertIn(f"# input_sha256: {hashlib.sha256(f.read()).hexdigest()}\n", text)
                self.assertIn("# status: normal", text)
                rows[t] = [l for l in text.splitlines() if not l.startswith("#")]
            # header, step 0, one row per converged step; independent of the thread count
            self.assertEqual(rows[1], rows[3])
            self.assertTrue(rows[1][0].startswith("step,time,iterations,reformations,retries"))
            self.assertEqual(len(rows[1]), 2 + len(r.steps))
            n = core.solve(feb, workdir=os.path.join(d, "n"), plot=False, record=False, check=True)
            self.assertIsNone(n.record_path)
            self.assertFalse(os.path.exists(os.path.splitext(n.feb)[0] + ".qoi.csv"))

    def test_auto_engine_uses_the_core(self):
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            r = fr.run(feb, threads=2, workdir=os.path.join(d, "auto"), check=True)
            self.assertIsInstance(r, core.CoreResult)
            s = r.summary()
            self.assertEqual(s["engine"], "core")
            self.assertTrue(s["ok"])
            self.assertEqual(s["equations"], r.equations)
            self.assertIsNotNone(s["time_total"])
            # the log holds FEBio's step, iteration and termination lines
            self.assertIn("N O R M A L   T E R M I N A T I O N", r.log)
            self.assertEqual(r.log.count("------- converged at time"), 2)
            self.assertEqual(r.log.count("Nonlinear solution status"), s["iterations"])

    @unittest.skipIf(FEBIO is None, "febio4 not found")
    def test_auto_engine_falls_back_to_febio4(self):
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            dyn = os.path.join(d, "dyn.feb")
            fr.set_values(feb, dyn, {"Control/analysis": "DYNAMIC"})
            with self.assertRaises(ValueError):
                fr.run(dyn, workdir=os.path.join(d, "core"), engine="core")
            r = fr.run(dyn, workdir=os.path.join(d, "auto"))
            self.assertIsInstance(r, fr.Result)

    @unittest.skipIf(FEBIO is None, "febio4 not found")
    def test_matches_febio4(self):
        import numpy as np
        with tempfile.TemporaryDirectory() as d:
            feb = make_model(d)
            c = core.solve(feb, threads=2, workdir=os.path.join(d, "core"), check=True)
            f = fr.run(feb, solver="rust", threads=2, workdir=os.path.join(d, "febio"), check=True, engine="febio")
            self.assertEqual(c.summary()["iterations"], f.summary()["iterations"])
            uc = np.array(next(iter(c.plot().last["displacement"].values())))
            uf = np.array(next(iter(f.plot().last["displacement"].values())))
            self.assertLess(np.abs(uc - uf).max(), 1e-6 * np.abs(uf).max())


if __name__ == "__main__":
    unittest.main()
