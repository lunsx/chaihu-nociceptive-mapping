# Runtime drivers

Text-only drivers for rebuilding the CPU-only runtime. Third-party binaries and
gigabyte-scale data are not committed; see `docs/runtime_environment.md` for the
full version, source, and license manifest.

- `environment_diffdock.yml` — locked conda environment for DiffDock-L
  (Python 3.9, PyTorch 1.13.1 CPU). Recreate with
  `conda env create -f environment_diffdock.yml`.
- `download_esm_loop.ps1` — resumable, reconnecting downloader for the ESM-2
  650M checkpoint. Run in PowerShell; use `-Proxy`, `-Out`, and `-Total` to
  override the defaults.
