# InferMix

InferMix is an upload-only forensic DNA mixture interpretation application with:

- a Flask and Socket.IO web interface
- a Rust-backed analytical engine for population statistics and probabilistic genotyping
- R-based plotting for report and browser visualizations
- desktop packaging for macOS, Windows, and Linux

## Project Structure

- `app/`: web server, static frontend, report/export endpoints
- `dnamixture/`: analysis orchestration, QC, plotting, reporting, Rust backend bridge
- `rust_ext/`: compiled Rust extension module
- `tests/`: regression and packaging tests
- `packaging/`: desktop bundle and installer build pipeline

## Local Development

Install Python dependencies:

```bash
python -m pip install -r requirements.txt
```

Build the Rust extension:

```bash
cd rust_ext
maturin develop --release
cd ..
```

Run the app:

```bash
venv/bin/python app/server.py
```

## Desktop Packaging

See [packaging/README.md](packaging/README.md) for desktop bundle and installer builds for macOS, Windows, and Linux.

## Author

Moses Kalule
