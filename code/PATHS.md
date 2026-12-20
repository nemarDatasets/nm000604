# Configurable paths in `code/`

Both conversion scripts read paths from environment variables with placeholders as defaults:

| file | variable | default placeholder | meaning |
|---|---|---|---|
| `code/bids_io_common.py` | `DATA_ROOT` | `<PATH_TO_DATA>` | local directory holding downloaded source files |
| `code/convert_mlstim_bids.py` | `DATA_ROOT` | `<PATH_TO_DATA>` | local directory holding downloaded source files |
| `code/convert_mlstim_bids.py` | `WORK_DIR` | `<PATH_TO_WORK>` | temporary scratch directory for conversion |
