"""Windows & stdlib unit tests for VegasJetFit's cluster/slurmkit."""
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest import mock

CLUSTER_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = CLUSTER_ROOT.parent
if str(CLUSTER_ROOT) not in sys.path:
    sys.path.insert(0, str(CLUSTER_ROOT))

from slurmkit import Error, cli, env, jobs, queue, remote, site, slurm, submit  # noqa: E402

WAVE_V2B = REPO_ROOT / "campaigns/sycamore_wave_v2b_nospread_vegas208"
WAVE_V2NS = REPO_ROOT / "campaigns/sycamore_wave_v2_nospread_vegas208"
RUNNER = REPO_ROOT / "campaigns/sycamore_3model_vegas208/run_task_from_tsv.py"


def _make_npz_bytes(entries):
    """Build a minimal .npz buffer containing scalar .npy arrays without numpy."""
    import struct

    def npy_bytes(descr, payload, version=1):
        header = f"{{'descr': {descr!r}, 'fortran_order': False, 'shape': (), }}".encode("latin1")
        preamble = 10 if version == 1 else 12
        pad = (64 - ((preamble + len(header) + 1) % 64)) % 64
        header += b" " * pad + b"\n"
        if version == 1:
            return b"\x93NUMPY\x01\x00" + struct.pack("<H", len(header)) + header + payload
        return b"\x93NUMPY" + bytes([version, 0]) + struct.pack("<I", len(header)) + header + payload

    buf = io.BytesIO()
    with zipfile_mod().ZipFile(buf, "w") as zf:
        for name, (descr, payload, ver) in entries.items():
            zf.writestr(f"{name}.npy", npy_bytes(descr, payload, ver))
    return buf.getvalue()


def zipfile_mod():
    import zipfile
    return zipfile


class TestSite(unittest.TestCase):
    def test_overrides_and_legacy_fallback(self):
        s = site.load({
            "SYCAMORE_HOST": "me@sycamore.unc.edu",
            "SYCAMORE_PARTITION": "batch",
            "SYCAMORE_ACCOUNT": "rc_test",
            "SYCAMORE_PYTHON_MODULE": "python/3.12",
            "SYCAMORE_CLONE": "/custom/{onyen}/VegasJetFit",
        })
        self.assertEqual(s.host, "me@sycamore.unc.edu")
        self.assertEqual(s.partition, "batch")
        self.assertEqual(s.account, "rc_test")
        self.assertEqual(s.python_module, "python/3.12")
        self.assertEqual(s.clone_of("muthiyan"), "/custom/muthiyan/VegasJetFit")

        # SYCAMORE_* takes precedence over SORT_*
        s2 = site.load({"SORT_PARTITION": "lowpri", "SYCAMORE_PARTITION": "batch"})
        self.assertEqual(s2.partition, "batch")
        # Legacy SORT_* works when SYCAMORE_* is unset
        s3 = site.load({"SORT_PARTITION": "lowpri"})
        self.assertEqual(s3.partition, "lowpri")

    def test_default_clone_and_limits(self):
        s = site.load({})
        self.assertEqual(s.clone_of("muthiyan"), "/nas/sycamore/home/muthiyan/VegasJetFit/VegasJetFit")
        s.check("small", 25, "5-00:00:00")
        s.check("batch", 50, "5-00:00:00")
        with self.assertRaises(Error):
            s.check("batch", 25, "1-00:00:00")
        with self.assertRaises(Error):
            s.check("small", 200, "1-00:00:00")
        with self.assertRaises(Error):
            s.check("small", 25, "6-00:00:00")

    def test_seconds(self):
        self.assertEqual(site.seconds("1-02:03:04"), 93784)
        self.assertEqual(site.seconds("30"), 1800)
        self.assertEqual(site.seconds("1-04"), 100800)
        with self.assertRaises(Error):
            site.seconds("UNLIMITED")


class TestJobsAndSubmit(unittest.TestCase):
    def test_load_real_campaign_jobs_toml(self):
        p_v2b = jobs.load(WAVE_V2B)
        self.assertEqual(p_v2b.name, "wv2b")
        self.assertEqual(
            set(p_v2b.jobs),
            {
                "wall_140506A", "wall_om1_small_25c", "wall_om1_batch_50c", "wall_080319B_50c",
                "rs_batch_50c", "rs_small_25c", "freeq_batch_50c", "freeq_small_25c",
            },
        )
        self.assertTrue(p_v2b.venv_dir.as_posix().endswith("/VegasJetFit/.venv_sycamore_vegas208"))
        w_rows = p_v2b.task_rows(p_v2b.job("wall_140506A"))
        ws_rows = p_v2b.task_rows(p_v2b.job("wall_om1_small_25c"))
        wb_rows = p_v2b.task_rows(p_v2b.job("wall_om1_batch_50c"))
        w08_rows = p_v2b.task_rows(p_v2b.job("wall_080319B_50c"))
        rb_rows = p_v2b.task_rows(p_v2b.job("rs_batch_50c"))
        rs_rows = p_v2b.task_rows(p_v2b.job("rs_small_25c"))
        fb_rows = p_v2b.task_rows(p_v2b.job("freeq_batch_50c"))
        fs_rows = p_v2b.task_rows(p_v2b.job("freeq_small_25c"))
        self.assertEqual((len(w_rows), len(ws_rows), len(wb_rows), len(w08_rows), len(rb_rows), len(rs_rows), len(fb_rows), len(fs_rows)), (1, 4, 5, 1, 3, 1, 1, 4))
        self.assertEqual(p_v2b.resolve_task(p_v2b.job("wall_140506A"), "0")["out_dir"], "results/sycamore_wave_v2b_nospread_vegas208/140506A/wall")
        self.assertEqual(p_v2b.resolve_task(p_v2b.job("wall_om1_batch_50c"), "130612A/wall")["array_id"], "0")
        self.assertEqual(p_v2b.resolve_task(p_v2b.job("wall_080319B_50c"), "0")["label"], "080319B/wall")
        self.assertEqual(p_v2b.resolve_task(p_v2b.job("rs_batch_50c"), "0")["label"], "080319B/wall_rs")
        self.assertEqual(p_v2b.resolve_task(p_v2b.job("freeq_small_25c"), "050525A/wall_free_q_log")["array_id"], "0")

        p_ns = jobs.load(WAVE_V2NS)
        self.assertEqual(p_ns.name, "wv2ns")
        ns_rows = p_ns.task_rows(p_ns.job("small_25c"))
        self.assertEqual(len(ns_rows), 13)
        self.assertEqual(p_ns.resolve_task(p_ns.job("small_25c"), "160131A/wall")["array_id"], "3")
        self.assertEqual(p_ns.resolve_task(p_ns.job("small_25c"), "3")["out_dir"], "results/sycamore_wave_v2_nospread_vegas208/160131A/wall")

        with self.assertRaises(Error):
            p_ns.resolve_task(p_ns.job("small_25c"), "nonexistent/var")

    def test_sbatch_and_resolve_overrides(self):
        facts = site.load({"SYCAMORE_ACCOUNT": "rc_test"})
        p = jobs.load(WAVE_V2B)
        j = submit.resolve(
            p.job("freeq_small_25c"),
            facts,
            {"SYCAMORE_PARTITION": "batch"},
            cpus=48,
            mem="120G",
            array="0-2%1",
        )
        self.assertEqual((j.partition, j.cpus, j.mem, j.array), ("batch", 48, "120G", "0-2%1"))
        ask = submit.request(p, j, dependency="afterany:999", extra_after=("afterany:100", "afterany:200", "afterany:100"))
        argv = slurm.sbatch_argv(ask, facts)
        self.assertIn("--array=0-2%1", argv)
        self.assertIn("--mem=120G", argv)
        self.assertIn("--account=rc_test", argv)
        self.assertIn("--dependency=afterany:999,afterany:100,afterany:200", argv)
        srun = slurm.srun_argv(ask, facts)
        self.assertEqual(srun[0], "srun")
        self.assertFalse(any(a.startswith("--array") for a in srun))

    def test_submit_picks_up_queued_after_job_plus_extra_after(self):
        facts = site.load({})
        p = jobs.load(WAVE_V2B)
        fake_q = [queue.QJob("7777", "7777_0", "small", "PENDING", "wv2b-wall_140506A", "0:00", "(Priority)")]
        fake_entries = [{"id": "7777", "job": "wall_140506A", "name": "wv2b-wall_140506A"}]
        out_lines = []
        with (
            mock.patch.object(queue, "queue", return_value=fake_q),
            mock.patch.object(submit.registry, "entries", return_value=fake_entries),
            mock.patch.object(submit, "checkout", return_value={"commit": "abc1234", "dirty": False}),
            mock.patch.object(slurm, "submit", side_effect=["8888", "8889"]) as mock_sub,
        ):
            res = submit.submit(
                p,
                [p.job("freeq_batch_50c"), p.job("freeq_small_25c")],
                facts,
                extra_after=("afterany:5671310,afterany:5677475", "afterany:5677476"),
                say=out_lines.append,
            )
        self.assertEqual(res, {"freeq_batch_50c": "8888", "freeq_small_25c": "8889"})
        for call in mock_sub.call_args_list:
            req = call.args[0]
            self.assertEqual(
                req.after,
                ("afterany:7777", "afterany:5671310", "afterany:5677475", "afterany:5677476"),
            )

    def test_env_activated_uses_project_venv(self):
        p = jobs.load(WAVE_V2B)
        activated = env.activated(p, {"PATH": "C:\\Windows"})
        self.assertEqual(activated["VIRTUAL_ENV"], str(p.venv_dir))
        self.assertIn(str(p.venv_dir), activated["PATH"].split(os.pathsep)[0])


class TestCheckpointProgress(unittest.TestCase):
    def test_stdlib_checkpoint_reader_burn_prod_done_preflight(self):
        import struct

        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            self.assertEqual(queue.checkpoint_progress(d)[0], "NOT STARTED")

            (d / "preflight.json").write_text("{}", encoding="utf-8")
            self.assertEqual(queue.checkpoint_progress(d)[0], "PREFLIGHT")

            # Burn phase with UTF-32-LE string (v1 header)
            burn_npz = _make_npz_bytes({
                "phase": ("<U4", "burn".encode("utf-32-le"), 1),
                "burn_completed_iterations": ("<i8", struct.pack("<q", 700), 1),
                "burn_target_iterations": ("<i8", struct.pack("<q", 1000), 1),
            })
            (d / "pt_resume_state.npz").write_bytes(burn_npz)
            lbl, mt = queue.checkpoint_progress(d)
            self.assertEqual(lbl, "BURN  700/1000")
            self.assertTrue(mt)

            # Prod phase with byte string (v2 header)
            prod_npz = _make_npz_bytes({
                "phase": ("|S4", b"prod", 2),
                "completed_iterations": ("<i4", struct.pack("<i", 2900), 2),
                "target_iterations": ("<i4", struct.pack("<i", 5000), 2),
            })
            (d / "pt_resume_state.npz").write_bytes(prod_npz)
            lbl, _ = queue.checkpoint_progress(d)
            self.assertEqual(lbl, "PROD 2900/5000")

            # Completed without plots is flagged NO_PLOTS; DONE requires required plots.
            (d / "completed.json").write_text(json.dumps({"nmap": -1234.56}), encoding="utf-8")
            lbl, _ = queue.checkpoint_progress(d)
            self.assertEqual(lbl, "NO_PLOTS (nmap=-1234.6)")
            for rel in remote.REQUIRED_PLOT_FILES:
                p = d / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("ok", encoding="utf-8")
            lbl, _ = queue.checkpoint_progress(d)
            self.assertEqual(lbl, "DONE (nmap=-1234.6)")

    def test_real_local_completed_if_present(self):
        cand = REPO_ROOT / "results/sycamore_wave_v2_nospread_vegas208/160131A/wall"
        if (cand / "completed.json").exists():
            lbl, mt = queue.checkpoint_progress(cand)
            self.assertTrue(lbl.startswith("DONE"))
            self.assertTrue(mt)


class TestRemoteAndRunner(unittest.TestCase):
    def test_onyen_from_user_at_host(self):
        self.assertEqual(remote.onyen("muthiyan@sycamore.unc.edu"), "muthiyan")

    def test_tar_excludes_flag(self):
        self.assertEqual(remote._tar_excludes(False), "")
        ex = remote._tar_excludes(True)
        self.assertIn("chain.npz", ex)
        self.assertIn("pt_resume_state.npz", ex)

    def test_replace_dir_and_mock_stream_tar(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tar_buf = io.BytesIO()
            with tarfile.open(fileobj=tar_buf, mode="w:gz") as tf:
                for rel, data in (
                    ("results/demo/completed.json", b'{"nmap": -10.0}\n'),
                    ("results/demo/plots/lc.pdf", b"%PDF-1.4\n"),
                ):
                    info = tarfile.TarInfo(name=rel)
                    info.size = len(data)
                    tf.addfile(info, io.BytesIO(data))
            tar_buf.seek(0)

            class FakeProc:
                def __init__(self):
                    self.stdout = tar_buf
                    self.returncode = 0

                def __enter__(self):
                    return self

                def __exit__(self, *args):
                    return False

            into = root / "incoming"
            into.mkdir()
            with mock.patch.object(remote.subprocess, "Popen", return_value=FakeProc()):
                remote._stream_tar("muthiyan@sycamore.unc.edu", "echo mock", into)

            dest = root / "results/demo"
            dest.mkdir(parents=True)
            (dest / "old.txt").write_text("stale", encoding="utf-8")
            kept = root / "replaced"
            remote._replace_dir(into / "results/demo", dest, kept, "results/demo")
            self.assertTrue((dest / "completed.json").exists())
            self.assertTrue((dest / "plots/lc.pdf").exists())
            self.assertFalse((dest / "old.txt").exists())
            self.assertTrue((kept / "results/demo/old.txt").exists())

    def test_cli_fetch_allow_missing_plots_flag(self):
        a_default = cli.parser().parse_args(["fetch", "small_25c"])
        self.assertFalse(a_default.allow_missing_plots)
        a_allow = cli.parser().parse_args(["fetch", "small_25c", "--allow-missing-plots"])
        self.assertTrue(a_allow.allow_missing_plots)

    def test_download_tasks_plot_checks_and_exit4(self):
        p = jobs.load(WAVE_V2NS)
        j = p.job("small_25c")
        rows = [p.resolve_task(j, "160131A/wall")]
        facts = site.load({"SYCAMORE_HOST": "muthiyan@sycamore.unc.edu"})

        with tempfile.TemporaryDirectory() as tmp:
            scripts = []
            with mock.patch.object(remote, "_stream_tar", side_effect=lambda h, s, into: scripts.append(s)):
                remote._download_tasks(p, j, rows, facts, Path(tmp), require_all=True, require_plots=True)
                remote._download_tasks(p, j, rows, facts, Path(tmp), require_all=True, require_plots=False)

        self.assertEqual(len(scripts), 2)
        with_plots, without_plots = scripts
        for rel in remote.REQUIRED_PLOT_FILES:
            self.assertIn(rel, with_plots)
            self.assertNotIn(rel, without_plots)
        self.assertIn("exit 4", with_plots)
        self.assertIn("missing_plots=1", with_plots)

        class FakeProcExit4:
            stdout = io.BytesIO(b"")
            returncode = 4

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

        with tempfile.TemporaryDirectory() as tmp:
            with mock.patch.object(remote.subprocess, "Popen", return_value=FakeProcExit4()):
                with self.assertRaises(Error) as ctx:
                    remote._stream_tar("muthiyan@sycamore.unc.edu", "echo mock", Path(tmp))
        self.assertIn("missing plots/", str(ctx.exception))
        self.assertIn("--allow-missing-plots", str(ctx.exception))

    def test_fetch_requires_plots_before_replacing_local(self):
        def make_tar(entries):
            buf = io.BytesIO()
            with tarfile.open(fileobj=buf, mode="w:gz") as tf:
                for rel, data in entries:
                    info = tarfile.TarInfo(name=rel)
                    info.size = len(data)
                    tf.addfile(info, io.BytesIO(data))
            buf.seek(0)
            return buf

        def make_fake_proc(tar_buf):
            class FakeProc:
                stdout = tar_buf
                returncode = 0

                def __enter__(self):
                    return self

                def __exit__(self, *args):
                    return False

            return FakeProc()

        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp) / "repo"
            camp = repo / "campaigns/demo"
            camp.mkdir(parents=True)
            (camp / "tasks.tsv").write_text(
                "array_id\tevent\tvariant\tcase_dir\tout_dir\tpriority\n"
                "0\t080319B\twall\tcampaigns/demo/case\tresults/demo/080319B/wall\t1\n",
                encoding="utf-8",
            )
            (camp / "jobs.toml").write_text(
                '[project]\nname = "demo"\ncwd = "../.."\n\n'
                '[job.s25]\ncpus = 25\nmem = "80G"\ntime = "1-00:00:00"\npartition = "small"\n'
                'tasks_tsv = "tasks.tsv"\nrun = "echo ok"\nabout = "demo"\n',
                encoding="utf-8",
            )
            out_dir = repo / "results/demo/080319B/wall"
            out_dir.mkdir(parents=True)
            (out_dir / "keep.txt").write_text("original", encoding="utf-8")

            with mock.patch.object(jobs, "git", return_value=str(repo)):
                p = jobs.load(camp)
            j = p.job("s25")
            facts = site.load({"SYCAMORE_HOST": "muthiyan@sycamore.unc.edu"})

            # 1) Tarball missing plots/ fails and leaves local folder untouched when require_plots=True.
            no_plot_entries = [("results/demo/080319B/wall/completed.json", b'{"nmap": -1.0}\n')]
            msgs = []
            with (
                mock.patch.object(remote, "_check_dirty_outputs"),
                mock.patch.object(remote.subprocess, "Popen", return_value=make_fake_proc(make_tar(no_plot_entries))),
            ):
                with self.assertRaises(Error) as ctx:
                    remote.fetch(p, j, facts, task="080319B/wall", require_plots=True, say=msgs.append)
            self.assertIn("without required plot files", str(ctx.exception))
            self.assertTrue((out_dir / "keep.txt").exists())

            # 2) Same tarball succeeds with warning when require_plots=False.
            msgs = []
            with (
                mock.patch.object(remote, "_check_dirty_outputs"),
                mock.patch.object(remote.subprocess, "Popen", return_value=make_fake_proc(make_tar(no_plot_entries))),
            ):
                remote.fetch(p, j, facts, task="080319B/wall", require_plots=False, say=msgs.append)
            self.assertTrue(any("WARNING: 0 plot files" in m for m in msgs))
            self.assertFalse((out_dir / "keep.txt").exists())

            # 3) Complete tarball with all 3 required plots succeeds and reports "(3 plot files)".
            full_entries = [
                ("results/demo/080319B/wall/completed.json", b'{"nmap": -1.0}\n'),
                *((f"results/demo/080319B/wall/{rel}", b"ok\n") for rel in remote.REQUIRED_PLOT_FILES),
            ]
            msgs = []
            with (
                mock.patch.object(remote, "_check_dirty_outputs"),
                mock.patch.object(remote.subprocess, "Popen", return_value=make_fake_proc(make_tar(full_entries))),
            ):
                remote.fetch(p, j, facts, task="080319B/wall", require_plots=True, say=msgs.append)
            self.assertTrue(any("(3 plot files)" in m for m in msgs))
            for rel in remote.REQUIRED_PLOT_FILES:
                self.assertTrue((out_dir / rel).is_file())

    def test_runner_dry_run_all_tasks(self):
        for tsv, count in (
            (WAVE_V2B / "tasks_wall_small_25c.tsv", 1),
            (WAVE_V2B / "tasks_wall_om1_small_25c.tsv", 4),
            (WAVE_V2B / "tasks_wall_om1_batch_50c.tsv", 5),
            (WAVE_V2B / "tasks_wall_080319B_50c.tsv", 1),
            (WAVE_V2B / "tasks_rs_batch_50c.tsv", 3),
            (WAVE_V2B / "tasks_rs_small_25c.tsv", 1),
            (WAVE_V2B / "tasks_freeq_batch_50c.tsv", 1),
            (WAVE_V2B / "tasks_freeq_small_25c.tsv", 4),
            (WAVE_V2B / "tasks_batch_50c.tsv", 4),
            (WAVE_V2B / "tasks_small_25c.tsv", 5),
        ):
            for tid in range(count):
                res = subprocess.run(
                    [sys.executable, str(RUNNER), str(tsv), "--workers", "25", "--task", str(tid), "--dry-run"],
                    capture_output=True,
                    text=True,
                    check=True,
                )
                self.assertIn("[DRY-RUN]", res.stdout)
                self.assertIn("--resume", res.stdout)
                self.assertIn("--start-method spawn", res.stdout)

    def test_seed_ckpt_staging_and_resume_reuse(self):
        import importlib.util
        import numpy as np

        spec = importlib.util.spec_from_file_location("run_task_from_tsv", RUNNER)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case_dir = root / "case"
            out_dir = root / "out"
            case_dir.mkdir()
            out_dir.mkdir()
            orig = np.zeros((2, 3, 2), dtype=float)
            np.save(case_dir / "initial_positions.npy", orig)
            for fname in ("model.toml", "mcmc_settings.toml", "obs.csv"):
                (case_dir / fname).write_text("x\n", encoding="utf-8")
            (case_dir / "case.json").write_text(json.dumps({"sha256": {"initial_positions.npy": "old"}}), encoding="utf-8")

            ckpt_pos = np.full((2, 3, 2), 1.5, dtype=float)
            ckpt_path = root / "seed.npz"
            np.savez(ckpt_path, last_pos=ckpt_pos, phase="production", completed_iterations=3000)

            staged = mod._prepare_seeded_case_dir(case_dir, out_dir, ckpt_path)
            self.assertEqual(staged, out_dir / "_runtime_case")
            loaded = np.load(staged / "initial_positions.npy")
            self.assertTrue(np.allclose(loaded, 1.5))
            cj = json.loads((staged / "case.json").read_text(encoding="utf-8"))
            self.assertEqual(cj["sha256"]["initial_positions.npy"], mod._sha256(staged / "initial_positions.npy"))
            self.assertEqual(cj["runtime_seed_completed_iterations"], 3000)

            # Once out_dir has its own resume checkpoint, reuse _runtime_case untouched.
            np.savez(out_dir / "pt_resume_state.npz", last_pos=np.full((2, 3, 2), 9.0))
            staged_again = mod._prepare_seeded_case_dir(case_dir, out_dir, root / "missing.npz")
            self.assertEqual(staged_again, staged)
            self.assertTrue(np.allclose(np.load(staged_again / "initial_positions.npy"), 1.5))


class TestLineEndings(unittest.TestCase):
    def test_shell_scripts_are_pure_lf(self):
        files = [
            CLUSTER_ROOT / "bin/cluster",
            CLUSTER_ROOT / "lib/common.sh",
            *sorted((CLUSTER_ROOT / "tests/fake").iterdir()),
        ]
        for path in files:
            raw = path.read_bytes()
            self.assertNotIn(b"\r\n", raw, f"CRLF found in {path}")


if __name__ == "__main__":
    unittest.main()
