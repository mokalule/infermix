from __future__ import annotations

import importlib.util
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from desktop_launcher import build_server_command, find_free_port, health_url
from dnamixture.r_plot_renderer import resolve_rscript_binary

BUILD_DESKTOP_PATH = Path(__file__).resolve().parents[1] / "packaging" / "build_desktop.py"
BUILD_DESKTOP_SPEC = importlib.util.spec_from_file_location("infermix_build_desktop", BUILD_DESKTOP_PATH)
build_desktop = importlib.util.module_from_spec(BUILD_DESKTOP_SPEC)
assert BUILD_DESKTOP_SPEC is not None and BUILD_DESKTOP_SPEC.loader is not None
BUILD_DESKTOP_SPEC.loader.exec_module(build_desktop)


class DesktopPackagingTests(unittest.TestCase):
    def test_build_server_command_uses_server_flag(self):
        command = build_server_command("127.0.0.1", 5123)
        self.assertIn("--server", command)
        self.assertIn("--port", command)
        self.assertIn("5123", command)
        self.assertEqual(command[0], sys.executable)

    def test_find_free_port_returns_available_port(self):
        mock_socket = mock.MagicMock()
        mock_socket.bind.side_effect = [OSError("in use"), None]
        socket_factory = mock.MagicMock(return_value=mock_socket)

        with mock.patch("desktop_launcher.socket.socket", socket_factory):
            port = find_free_port(start=49152, attempts=4)

        self.assertEqual(port, 49153)

    def test_health_url_formats_expected_endpoint(self):
        self.assertEqual(health_url("127.0.0.1", 5002), "http://127.0.0.1:5002/api/health")

    def test_resolve_rscript_binary_honors_environment_override(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            script_name = "Rscript.exe" if os.name == "nt" else "Rscript"
            script_path = Path(temp_dir) / script_name
            script_path.write_text("", encoding="utf-8")

            with mock.patch.dict(os.environ, {"INFERMIX_RSCRIPT": str(script_path)}, clear=False):
                self.assertEqual(resolve_rscript_binary(), str(script_path))

    def test_native_installer_extensions_are_platform_specific(self):
        self.assertEqual(build_desktop.native_installer_extension("darwin"), "dmg")
        self.assertEqual(build_desktop.native_installer_extension("windows"), "msi")
        self.assertEqual(build_desktop.native_installer_extension("linux"), "deb")

    def test_infer_r_bundle_inputs_auto_detects_r_installation(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            r_home = Path(temp_dir) / "R"
            (r_home / "bin").mkdir(parents=True)

            with mock.patch.object(build_desktop.shutil, "which", side_effect=lambda name: {"Rscript": "/usr/bin/Rscript", "R": "/usr/bin/R"}.get(name)):
                with mock.patch.object(build_desktop.subprocess, "check_output", return_value=f"{r_home}\n"):
                    rscript, r_dir = build_desktop.infer_r_bundle_inputs(None, None)

        self.assertEqual(rscript, "/usr/bin/Rscript")
        self.assertEqual(r_dir, str(r_home))

    def test_render_linux_desktop_entry_uses_exec_path(self):
        entry = build_desktop.render_linux_desktop_entry("/custom/bin/infermix")
        self.assertIn("Exec=/custom/bin/infermix", entry)
        self.assertIn("Name=InferMix", entry)

    def test_build_wix_source_emits_components_and_shortcuts(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            bundle_dir = root / "InferMix"
            bundle_dir.mkdir()
            (bundle_dir / "InferMix.exe").write_text("binary", encoding="utf-8")
            sub_dir = bundle_dir / "_internal"
            sub_dir.mkdir()
            (sub_dir / "data.txt").write_text("payload", encoding="utf-8")

            wix_path = root / "infermix.wxs"
            build_desktop.build_wix_source(bundle_dir, wix_path)
            wix_text = wix_path.read_text(encoding="utf-8")

        self.assertIn("StartMenuShortcut", wix_text)
        self.assertIn("DesktopShortcut", wix_text)
        self.assertIn("InferMix.exe", wix_text)
        self.assertIn("ProductFeature", wix_text)
        self.assertIn('Id="CommonProgramsFolder"', wix_text)
        self.assertIn('Id="CommonDesktopFolder"', wix_text)


if __name__ == "__main__":
    unittest.main()
