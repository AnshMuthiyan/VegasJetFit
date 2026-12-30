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

from slurmkit import Error, env, jobs, queue, remote, site, slurm, submit  # noqa: E402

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
        self.assertEqual(set(p_v2b.jobs), {"batch_50c", "small_25c"})
        self.assertTrue(p_v2b.venv_dir.as_posix().endswith("/VegasJetFit/.venv_sycamore_vegas208"))
        b_rows = p_v2b.task_rows(p_v2b.job("batch_50c"))
        s_rows = p_v2b.task_rows(p_v2b.job("small_25c"))
        self.assertEqual(len(b_rows), 4)
        self.assertEqual(len(s_rows), 5)
        self.assertEqual(p_v2b.resolve_task(p_v2b.job("batch_50c"), "0")["label"], "080319B/wall_rs")
        self.assertEqual(p_v2b.resolve_task(p_v2b.job("small_25c"), "050525A/wall_free_q_log")["array_id"], "1")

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
            p.job("small_25c"),
            facts,
            {"SYCAMORE_PARTITION": "batch"},
            cpus=48,
            mem="120G",
            array="0-2%1",
        )
        self.assertEqual((j.partition, j.cpus, j.mem, j.array), ("batch", 48, "120G", "0-2%1"))
        ask = submit.request(p, j)
        argv = slurm.sbatch_argv(ask, facts)
        self.assertIn("--array=0-2%1", argv)
        self.assertIn("--mem=120G", argv)
        self.assertIn("--account=rc_test", argv)
        srun = slurm.srun_argv(ask, facts)
        self.assertEqual(srun[0], "srun")
        self.assertFalse(any(a.startswith("--array") for a in srun))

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

            # Completed overrides checkpoint
            (d / "completed.json").write_text(json.dumps({"nmap": -1234.56}), encoding="utf-8")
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

    def test_runner_dry_run_all_tasks(self):
        for tsv, count in (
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
