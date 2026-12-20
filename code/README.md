# Conversion code

Conversion scripts: `code/convert_mlstim_bids.py` and helper module `code/bids_io_common.py`.

Third-party Python packages imported (not shipped): `h5py`, `mne`, `numpy`, `scipy`. Every other import resolves to the Python standard library or to `code/bids_io_common.py`.

Paths are configured via environment variables (`DATA_ROOT`, `WORK_DIR`; see `code/PATHS.md`).
