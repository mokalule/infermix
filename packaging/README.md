# InferMix Desktop Packaging

This project can be packaged as a desktop application for macOS, Windows, and Linux with PyInstaller plus platform-native installer tooling.

## What gets built

- macOS: `InferMix.app`, a signed `.dmg`, and a zipped artifact
- Windows: `InferMix/` one-folder bundle, an `.msi`, and a zipped artifact
- Linux: `InferMix/` one-folder bundle, a `.deb`, and a zipped artifact

The desktop launcher opens a small native window, starts the local InferMix server, and opens the app in the default browser.

## Local build prerequisites

- Python 3.9
- Rust toolchain
- R installed with `Rscript` on `PATH`

Install build dependencies:

```bash
python -m pip install -r requirements-desktop.txt
```

Build and install the Rust extension into the active environment:

```bash
cd rust_ext
maturin develop --release
cd ..
```

Build the desktop bundle and native installer:

```bash
python packaging/build_desktop.py --clean
```

Artifacts are written to:

- `dist/InferMix.app` on macOS
- `dist/InferMix/` on Windows and Linux
- `dist/artifacts/InferMix-<platform>.zip`
- `dist/artifacts/InferMix-<platform>.dmg` on macOS
- `dist/artifacts/InferMix-<platform>.msi` on Windows
- `dist/artifacts/InferMix-<platform>.deb` on Linux

If you already have a built bundle and only want to regenerate installers:

```bash
python packaging/build_desktop.py --skip-bundle
```

## Optional R bundling

If you want to bundle a specific `Rscript` binary:

```bash
python packaging/build_desktop.py --bundle-rscript /path/to/Rscript
```

If you want to bundle an R runtime directory under `runtime/R`:

```bash
python packaging/build_desktop.py --bundle-r-dir /path/to/R
```

At runtime, the app will look for:

1. `INFERMIX_RSCRIPT`
2. bundled `runtime/Rscript` or `runtime/R/bin/Rscript`
3. system `Rscript` on `PATH`

If you do not pass `--bundle-rscript` or `--bundle-r-dir`, the build script will automatically try to bundle the `Rscript` and `RHOME` installation already available on the build machine.

## CI builds

GitHub Actions workflow:

- `.github/workflows/build-desktop.yml`
- `.github/workflows/release-desktop.yml`

It builds artifacts on:

- `ubuntu-latest`
- `windows-latest`
- `macos-13`

Platform tooling:

- macOS uses `hdiutil` to create a drag-and-drop DMG
- Windows uses WiX Toolset v3 to create an MSI
- Linux uses `dpkg-deb` to create a Debian package

## GitHub Releases

To publish installable artifacts as GitHub Release assets, use:

- tag push, for example `v0.1.0`
- or manually run `.github/workflows/release-desktop.yml`

That workflow builds all three platform variants and uploads:

- `.dmg` for macOS
- `.msi` for Windows
- `.deb` for Linux
- matching `.zip` bundle archives
