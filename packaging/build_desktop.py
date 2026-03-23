"""
Build InferMix desktop bundles and native installers.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import os
import platform
import re
import shutil
import stat
import subprocess
import sys
import textwrap
import uuid
import xml.etree.ElementTree as ET
from pathlib import Path


APP_NAME = "InferMix"
APP_DESCRIPTION = "Forensic DNA mixture interpretation desktop application."
APP_EXECUTABLE_BASENAME = "InferMix"
PACKAGE_NAME = "infermix"
PUBLISHER = "Moses Kalule"
PRODUCT_UPGRADE_NAMESPACE = uuid.UUID("1b0d4807-5654-4bf8-9bea-b4331996f8f4")
PRODUCT_UPGRADE_CODE = str(uuid.uuid5(PRODUCT_UPGRADE_NAMESPACE, "infermix.desktop.upgrade")).upper()
PROJECT_ROOT = Path(__file__).resolve().parents[1]
SPEC_PATH = PROJECT_ROOT / "packaging" / "pyinstaller" / "infermix.spec"
DEFAULT_DIST_DIR = PROJECT_ROOT / "dist"
DEFAULT_WORK_DIR = PROJECT_ROOT / "build" / "pyinstaller"
DEFAULT_INSTALLER_WORK_DIR = PROJECT_ROOT / "build" / "installers"
DEFAULT_ARTIFACT_DIR = DEFAULT_DIST_DIR / "artifacts"
DEFAULT_PYINSTALLER_CONFIG_DIR = PROJECT_ROOT / "build" / ".pyinstaller"
DEFAULT_MPLCONFIGDIR = PROJECT_ROOT / "build" / ".mplconfig"
VERSION_FILE = PROJECT_ROOT / "dnamixture" / "__init__.py"
LOGO_PNG = PROJECT_ROOT / "app" / "static" / "logo" / "20260320-082914.png"


def load_package_version() -> str:
    content = VERSION_FILE.read_text(encoding="utf-8")
    match = re.search(r'__version__\s*=\s*"([^"]+)"', content)
    if not match:
        raise RuntimeError(f"Could not determine package version from {VERSION_FILE}")
    return match.group(1)


APP_VERSION = load_package_version()


def normalize_machine(machine: str | None = None) -> str:
    raw = (machine or platform.machine() or "unknown").lower()
    return {
        "amd64": "x86_64",
        "x86-64": "x86_64",
        "x64": "x86_64",
        "arm64": "arm64",
        "aarch64": "arm64",
    }.get(raw, raw)


def platform_tag(system_name: str | None = None, machine: str | None = None) -> str:
    return f"{(system_name or platform.system()).lower()}-{normalize_machine(machine)}"


def bundle_name_for_platform(system_name: str | None = None) -> str:
    system_name = (system_name or platform.system()).lower()
    return f"{APP_NAME}.app" if system_name == "darwin" else APP_NAME


def app_binary_name(system_name: str | None = None) -> str:
    system_name = (system_name or platform.system()).lower()
    return f"{APP_EXECUTABLE_BASENAME}.exe" if system_name == "windows" else APP_EXECUTABLE_BASENAME


def native_installer_extension(system_name: str | None = None) -> str:
    system_name = (system_name or platform.system()).lower()
    if system_name == "darwin":
        return "dmg"
    if system_name == "windows":
        return "msi"
    if system_name == "linux":
        return "deb"
    raise RuntimeError(f"Unsupported platform for native installers: {system_name}")


def native_installer_name(system_name: str | None = None, machine: str | None = None) -> str:
    return f"{APP_NAME}-{platform_tag(system_name, machine)}.{native_installer_extension(system_name)}"


def ensure_pyinstaller() -> None:
    if importlib.util.find_spec("PyInstaller") is None:
        raise RuntimeError(
            "PyInstaller is not installed. Install desktop build dependencies with:\n"
            "  python -m pip install -r requirements-desktop.txt"
        )


def which_required(command_name: str, install_hint: str) -> str:
    resolved = shutil.which(command_name)
    if resolved:
        return resolved
    raise RuntimeError(f"Required command '{command_name}' was not found. {install_hint}")


def infer_r_bundle_inputs(bundle_rscript: str | None, bundle_r_dir: str | None) -> tuple[str | None, str | None]:
    resolved_rscript = bundle_rscript
    resolved_r_dir = bundle_r_dir

    if not resolved_rscript:
        candidate = shutil.which("Rscript")
        if candidate:
            resolved_rscript = candidate

    if not resolved_r_dir:
        r_binary = shutil.which("R")
        if r_binary:
            try:
                r_home = subprocess.check_output([r_binary, "RHOME"], text=True).strip()
            except Exception:
                r_home = ""
            if r_home and Path(r_home).exists():
                resolved_r_dir = r_home

    if resolved_r_dir and not resolved_rscript:
        candidate_names = ["Rscript.exe", "Rscript"] if os.name == "nt" else ["Rscript"]
        for candidate_name in candidate_names:
            candidate_path = Path(resolved_r_dir) / "bin" / candidate_name
            if candidate_path.exists():
                resolved_rscript = str(candidate_path)
                break

    return resolved_rscript, resolved_r_dir


def run_pyinstaller(
    dist_dir: Path,
    work_dir: Path,
    clean: bool,
    bundle_rscript: str | None,
    bundle_r_dir: str | None,
) -> None:
    env = os.environ.copy()
    env.setdefault("PYINSTALLER_CONFIG_DIR", str(DEFAULT_PYINSTALLER_CONFIG_DIR))
    env.setdefault("MPLCONFIGDIR", str(DEFAULT_MPLCONFIGDIR))

    resolved_rscript, resolved_r_dir = infer_r_bundle_inputs(bundle_rscript, bundle_r_dir)
    if resolved_rscript:
        env["INFERMIX_BUNDLE_RSCRIPT"] = resolved_rscript
    if resolved_r_dir:
        env["INFERMIX_BUNDLE_R_DIR"] = resolved_r_dir

    command = [
        sys.executable,
        "-m",
        "PyInstaller",
        "--noconfirm",
        "--distpath",
        str(dist_dir),
        "--workpath",
        str(work_dir),
        str(SPEC_PATH),
    ]
    if clean:
        command.insert(3, "--clean")

    subprocess.run(command, cwd=str(PROJECT_ROOT), env=env, check=True)


def _read_command_output(command: list[str]) -> str:
    return subprocess.check_output(command, text=True)


def _has_problematic_rpath(binary_path: Path) -> bool:
    if not binary_path.exists():
        return False
    output = _read_command_output(["otool", "-l", str(binary_path)])
    return "@loader_path/../.." in output


def _rewrite_rpath(binary_path: Path) -> None:
    if not _has_problematic_rpath(binary_path):
        return
    subprocess.run(
        ["install_name_tool", "-rpath", "@loader_path/../..", "@loader_path", str(binary_path)],
        check=True,
    )


def _codesign_path(path: Path) -> None:
    subprocess.run(
        ["codesign", "--force", "--sign", "-", "--timestamp=none", str(path)],
        check=True,
    )


def repair_macos_rpaths(dist_dir: Path) -> None:
    if platform.system() != "Darwin":
        return

    lib_names = ("libscipy_openblas64_.dylib", "libgfortran.5.dylib")
    changed_files: list[Path] = []

    search_roots = [
        dist_dir / APP_NAME / "_internal",
        dist_dir / f"{APP_NAME}.app" / "Contents" / "Frameworks",
    ]
    for root in search_roots:
        if not root.exists():
            continue
        for lib_name in lib_names:
            target = root / lib_name
            if target.exists() and _has_problematic_rpath(target):
                _rewrite_rpath(target)
                changed_files.append(target)

    if not changed_files:
        return

    for changed_file in changed_files:
        _codesign_path(changed_file)

    app_bundle = dist_dir / f"{APP_NAME}.app"
    if app_bundle.exists():
        subprocess.run(
            ["codesign", "--force", "--deep", "--sign", "-", "--timestamp=none", str(app_bundle)],
            check=True,
        )


def create_archive(dist_dir: Path, artifact_dir: Path) -> Path:
    artifact_dir.mkdir(parents=True, exist_ok=True)
    bundle_name = bundle_name_for_platform()
    bundle_path = dist_dir / bundle_name
    if not bundle_path.exists():
        raise FileNotFoundError(f"Expected PyInstaller output at {bundle_path}")

    archive_base = artifact_dir / f"{APP_NAME}-{platform_tag()}"
    if bundle_path.is_dir():
        return Path(shutil.make_archive(str(archive_base), "zip", root_dir=str(dist_dir), base_dir=bundle_name))
    return Path(shutil.make_archive(str(archive_base), "zip", root_dir=str(bundle_path.parent), base_dir=bundle_path.name))


def write_text_file(path: Path, content: str, executable: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    if executable:
        path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def create_macos_dmg(dist_dir: Path, artifact_dir: Path, installer_work_dir: Path) -> Path:
    which_required("hdiutil", "Install Xcode Command Line Tools to build macOS DMG installers.")

    app_bundle = dist_dir / f"{APP_NAME}.app"
    if not app_bundle.exists():
        raise FileNotFoundError(f"Expected macOS app bundle at {app_bundle}")

    artifact_dir.mkdir(parents=True, exist_ok=True)
    staging_dir = installer_work_dir / "macos" / "dmg-root"
    if staging_dir.exists():
        shutil.rmtree(staging_dir)
    staging_dir.mkdir(parents=True, exist_ok=True)

    shutil.copytree(app_bundle, staging_dir / app_bundle.name, symlinks=True)
    applications_symlink = staging_dir / "Applications"
    if applications_symlink.exists() or applications_symlink.is_symlink():
        applications_symlink.unlink()
    applications_symlink.symlink_to("/Applications")

    output_path = artifact_dir / native_installer_name("darwin")
    if output_path.exists():
        output_path.unlink()

    subprocess.run(
        [
            "hdiutil",
            "create",
            "-volname",
            APP_NAME,
            "-srcfolder",
            str(staging_dir),
            "-ov",
            "-format",
            "UDZO",
            str(output_path),
        ],
        check=True,
    )
    return output_path


def deb_architecture(machine: str | None = None) -> str:
    normalized = normalize_machine(machine)
    return {
        "x86_64": "amd64",
        "arm64": "arm64",
    }.get(normalized, normalized)


def render_linux_desktop_entry(exec_path: str = "/usr/bin/infermix") -> str:
    return textwrap.dedent(
        f"""\
        [Desktop Entry]
        Type=Application
        Name={APP_NAME}
        Comment={APP_DESCRIPTION}
        Exec={exec_path}
        Icon={PACKAGE_NAME}
        Terminal=false
        Categories=Science;Education;MedicalSoftware;
        StartupWMClass={APP_NAME}
        """
    )


def create_linux_deb(dist_dir: Path, artifact_dir: Path, installer_work_dir: Path) -> Path:
    which_required("dpkg-deb", "Install dpkg-deb to build Debian packages on Linux.")

    source_bundle = dist_dir / APP_NAME
    if not source_bundle.exists():
        raise FileNotFoundError(f"Expected Linux bundle at {source_bundle}")

    artifact_dir.mkdir(parents=True, exist_ok=True)
    package_root = installer_work_dir / "linux" / "deb-root"
    if package_root.exists():
        shutil.rmtree(package_root)

    opt_root = package_root / "opt" / PACKAGE_NAME / APP_NAME
    shutil.copytree(source_bundle, opt_root, symlinks=True)

    wrapper_path = package_root / "usr" / "bin" / PACKAGE_NAME
    wrapper = textwrap.dedent(
        f"""\
        #!/bin/sh
        exec /opt/{PACKAGE_NAME}/{APP_NAME}/{app_binary_name('linux')} "$@"
        """
    )
    write_text_file(wrapper_path, wrapper, executable=True)

    desktop_entry_path = package_root / "usr" / "share" / "applications" / f"{PACKAGE_NAME}.desktop"
    write_text_file(desktop_entry_path, render_linux_desktop_entry())

    if LOGO_PNG.exists():
        icon_path = package_root / "usr" / "share" / "icons" / "hicolor" / "512x512" / "apps" / f"{PACKAGE_NAME}.png"
        icon_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(LOGO_PNG, icon_path)

    control_content = textwrap.dedent(
        f"""\
        Package: {PACKAGE_NAME}
        Version: {APP_VERSION}
        Section: science
        Priority: optional
        Architecture: {deb_architecture()}
        Maintainer: {PUBLISHER}
        Description: {APP_DESCRIPTION}
         Upload-only desktop workflow for forensic DNA mixture interpretation.
        """
    )
    write_text_file(package_root / "DEBIAN" / "control", control_content)

    output_path = artifact_dir / native_installer_name("linux")
    if output_path.exists():
        output_path.unlink()

    subprocess.run(["dpkg-deb", "--build", str(package_root), str(output_path)], check=True)
    return output_path


def wix_architecture(machine: str | None = None) -> str:
    normalized = normalize_machine(machine)
    return {
        "x86_64": "x64",
        "arm64": "arm64",
    }.get(normalized, "x64")


def wix_product_version(version: str) -> str:
    parts = [part for part in re.split(r"[^0-9]+", version) if part]
    normalized = (parts + ["0", "0", "0"])[:3]
    return ".".join(normalized)


def wix_id(prefix: str, relative_path: str) -> str:
    stem = re.sub(r"[^A-Za-z0-9_]", "", Path(relative_path).stem or "item")[:24]
    digest = hashlib.sha1(relative_path.encode("utf-8")).hexdigest()[:16]
    return f"{prefix}_{stem}_{digest}"


def build_wix_source(source_dir: Path, output_path: Path) -> Path:
    if not source_dir.exists():
        raise FileNotFoundError(f"Expected Windows bundle at {source_dir}")

    ns = "http://schemas.microsoft.com/wix/2006/wi"
    ET.register_namespace("", ns)
    root = ET.Element(f"{{{ns}}}Wix")

    product = ET.SubElement(
        root,
        f"{{{ns}}}Product",
        {
            "Id": "*",
            "Name": APP_NAME,
            "Language": "1033",
            "Version": wix_product_version(APP_VERSION),
            "Manufacturer": PUBLISHER,
            "UpgradeCode": f"{{{PRODUCT_UPGRADE_CODE}}}",
        },
    )
    ET.SubElement(
        product,
        f"{{{ns}}}Package",
        {
            "InstallerVersion": "500",
            "Compressed": "yes",
            "InstallScope": "perMachine",
            "Platform": wix_architecture(),
        },
    )
    ET.SubElement(
        product,
        f"{{{ns}}}MajorUpgrade",
        {"DowngradeErrorMessage": f"A newer version of {APP_NAME} is already installed."},
    )
    ET.SubElement(product, f"{{{ns}}}MediaTemplate", {"EmbedCab": "yes"})
    ET.SubElement(product, f"{{{ns}}}Property", {"Id": "ARPNOMODIFY", "Value": "1"})
    ET.SubElement(product, f"{{{ns}}}Property", {"Id": "ARPCONTACT", "Value": PUBLISHER})

    target_dir = ET.SubElement(product, f"{{{ns}}}Directory", {"Id": "TARGETDIR", "Name": "SourceDir"})
    program_files_id = "ProgramFiles64Folder" if wix_architecture() in {"x64", "arm64"} else "ProgramFilesFolder"
    program_files_dir = ET.SubElement(target_dir, f"{{{ns}}}Directory", {"Id": program_files_id})
    install_dir = ET.SubElement(program_files_dir, f"{{{ns}}}Directory", {"Id": "INSTALLFOLDER", "Name": APP_NAME})
    program_menu_dir = ET.SubElement(target_dir, f"{{{ns}}}Directory", {"Id": "CommonProgramsFolder"})
    ET.SubElement(program_menu_dir, f"{{{ns}}}Directory", {"Id": "ApplicationProgramsFolder", "Name": APP_NAME})
    ET.SubElement(target_dir, f"{{{ns}}}Directory", {"Id": "CommonDesktopFolder"})

    component_ids: list[str] = []

    def add_directory_contents(xml_dir: ET.Element, fs_dir: Path, relative_prefix: Path) -> None:
        for child in sorted(fs_dir.iterdir(), key=lambda item: item.name.lower()):
            child_relative = relative_prefix / child.name
            if child.is_dir():
                dir_id = wix_id("Dir", child_relative.as_posix())
                dir_element = ET.SubElement(xml_dir, f"{{{ns}}}Directory", {"Id": dir_id, "Name": child.name})
                add_directory_contents(dir_element, child, child_relative)
                continue

            component_id = wix_id("Cmp", child_relative.as_posix())
            file_id = wix_id("File", child_relative.as_posix())
            component = ET.SubElement(xml_dir, f"{{{ns}}}Component", {"Id": component_id, "Guid": "*"})
            ET.SubElement(
                component,
                f"{{{ns}}}File",
                {"Id": file_id, "Source": str(child), "KeyPath": "yes"},
            )
            component_ids.append(component_id)

    add_directory_contents(install_dir, source_dir, Path())

    shortcut_target = f"[INSTALLFOLDER]{app_binary_name('windows')}"

    start_menu_ref = ET.SubElement(product, f"{{{ns}}}DirectoryRef", {"Id": "ApplicationProgramsFolder"})
    start_menu_component = ET.SubElement(start_menu_ref, f"{{{ns}}}Component", {"Id": "StartMenuShortcut", "Guid": "*"})
    ET.SubElement(
        start_menu_component,
        f"{{{ns}}}Shortcut",
        {
            "Id": "StartMenuShortcutEntry",
            "Name": APP_NAME,
            "Description": APP_DESCRIPTION,
            "Target": shortcut_target,
            "WorkingDirectory": "INSTALLFOLDER",
        },
    )
    ET.SubElement(start_menu_component, f"{{{ns}}}RemoveFolder", {"Id": "RemoveProgramMenuDir", "On": "uninstall"})
    ET.SubElement(
        start_menu_component,
        f"{{{ns}}}RegistryValue",
        {
            "Root": "HKLM",
            "Key": fr"Software\{PUBLISHER}\{APP_NAME}",
            "Name": "StartMenuShortcut",
            "Type": "integer",
            "Value": "1",
            "KeyPath": "yes",
        },
    )
    component_ids.append("StartMenuShortcut")

    desktop_ref = ET.SubElement(product, f"{{{ns}}}DirectoryRef", {"Id": "CommonDesktopFolder"})
    desktop_component = ET.SubElement(desktop_ref, f"{{{ns}}}Component", {"Id": "DesktopShortcut", "Guid": "*"})
    ET.SubElement(
        desktop_component,
        f"{{{ns}}}Shortcut",
        {
            "Id": "DesktopShortcutEntry",
            "Name": APP_NAME,
            "Description": APP_DESCRIPTION,
            "Target": shortcut_target,
            "WorkingDirectory": "INSTALLFOLDER",
        },
    )
    ET.SubElement(
        desktop_component,
        f"{{{ns}}}RegistryValue",
        {
            "Root": "HKLM",
            "Key": fr"Software\{PUBLISHER}\{APP_NAME}",
            "Name": "DesktopShortcut",
            "Type": "integer",
            "Value": "1",
            "KeyPath": "yes",
        },
    )
    component_ids.append("DesktopShortcut")

    feature = ET.SubElement(product, f"{{{ns}}}Feature", {"Id": "ProductFeature", "Title": APP_NAME, "Level": "1"})
    for component_id in component_ids:
        ET.SubElement(feature, f"{{{ns}}}ComponentRef", {"Id": component_id})

    output_path.parent.mkdir(parents=True, exist_ok=True)
    tree = ET.ElementTree(root)
    ET.indent(tree, space="  ")
    tree.write(output_path, encoding="utf-8", xml_declaration=True)
    return output_path


def find_wix_tool(tool_name: str) -> str:
    candidates: list[Path] = []
    env_wix = os.environ.get("WIX")
    if env_wix:
        candidates.append(Path(env_wix) / tool_name)

    from_path = shutil.which(tool_name)
    if from_path:
        candidates.append(Path(from_path))

    if os.name == "nt":
        candidates.extend(
            [
                Path("C:/Program Files (x86)/WiX Toolset v3.11/bin") / tool_name,
                Path("C:/Program Files (x86)/WiX Toolset v3.14/bin") / tool_name,
                Path("C:/Program Files/WiX Toolset v3.11/bin") / tool_name,
                Path("C:/Program Files/WiX Toolset v3.14/bin") / tool_name,
            ]
        )

    for candidate in candidates:
        if candidate and str(candidate) and candidate.exists():
            return str(candidate)

    raise RuntimeError(
        f"Could not locate '{tool_name}'. Install WiX Toolset v3 and make candle/light available on PATH."
    )


def create_windows_msi(dist_dir: Path, artifact_dir: Path, installer_work_dir: Path) -> Path:
    source_bundle = dist_dir / APP_NAME
    if not source_bundle.exists():
        raise FileNotFoundError(f"Expected Windows bundle at {source_bundle}")

    candle = find_wix_tool("candle.exe")
    light = find_wix_tool("light.exe")

    wix_dir = installer_work_dir / "windows" / "wix"
    wix_dir.mkdir(parents=True, exist_ok=True)
    wix_source = build_wix_source(source_bundle, wix_dir / "infermix.wxs")
    wix_object = wix_dir / "infermix.wixobj"

    subprocess.run(
        [candle, "-nologo", "-arch", wix_architecture(), "-out", str(wix_object), str(wix_source)],
        check=True,
    )

    artifact_dir.mkdir(parents=True, exist_ok=True)
    output_path = artifact_dir / native_installer_name("windows")
    if output_path.exists():
        output_path.unlink()

    subprocess.run(
        [light, "-nologo", "-out", str(output_path), str(wix_object)],
        check=True,
    )
    return output_path


def create_native_installer(dist_dir: Path, artifact_dir: Path, installer_work_dir: Path) -> Path:
    artifact_dir.mkdir(parents=True, exist_ok=True)
    system_name = platform.system().lower()
    if system_name == "darwin":
        return create_macos_dmg(dist_dir, artifact_dir, installer_work_dir)
    if system_name == "windows":
        return create_windows_msi(dist_dir, artifact_dir, installer_work_dir)
    if system_name == "linux":
        return create_linux_deb(dist_dir, artifact_dir, installer_work_dir)
    raise RuntimeError(f"Unsupported platform for native installers: {system_name}")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build InferMix desktop bundles and native installers.")
    parser.add_argument("--dist-dir", type=Path, default=DEFAULT_DIST_DIR, help="PyInstaller dist output directory.")
    parser.add_argument("--work-dir", type=Path, default=DEFAULT_WORK_DIR, help="PyInstaller work directory.")
    parser.add_argument(
        "--installer-work-dir",
        type=Path,
        default=DEFAULT_INSTALLER_WORK_DIR,
        help="Working directory for platform installer staging files.",
    )
    parser.add_argument("--artifact-dir", type=Path, default=DEFAULT_ARTIFACT_DIR, help="Artifact output directory.")
    parser.add_argument("--clean", action="store_true", help="Run a clean PyInstaller build.")
    parser.add_argument("--no-archive", action="store_true", help="Skip the final zip archive step.")
    parser.add_argument("--no-installer", action="store_true", help="Skip the platform-native installer step.")
    parser.add_argument("--skip-bundle", action="store_true", help="Reuse the existing dist bundle and only create artifacts.")
    parser.add_argument("--bundle-rscript", help="Optional path to an Rscript executable to bundle alongside the app.")
    parser.add_argument("--bundle-r-dir", help="Optional path to an R runtime directory to bundle under runtime/R.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)

    if not args.skip_bundle:
        ensure_pyinstaller()
        run_pyinstaller(
            dist_dir=args.dist_dir,
            work_dir=args.work_dir,
            clean=args.clean,
            bundle_rscript=args.bundle_rscript,
            bundle_r_dir=args.bundle_r_dir,
        )
        repair_macos_rpaths(args.dist_dir)

    bundle_path = args.dist_dir / bundle_name_for_platform()
    if not bundle_path.exists():
        raise FileNotFoundError(f"Expected bundle output at {bundle_path}")
    print(f"Built bundle: {bundle_path}")

    if not args.no_installer:
        installer_path = create_native_installer(args.dist_dir, args.artifact_dir, args.installer_work_dir)
        print(f"Created native installer: {installer_path}")

    if not args.no_archive:
        archive_path = create_archive(args.dist_dir, args.artifact_dir)
        print(f"Created archive: {archive_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
