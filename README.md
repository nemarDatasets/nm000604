# ML-STIM: Machine Learning for SubThalamic nucleus Intraoperative Mapping

The original source files (sourcedata/) are not part of this NEMAR copy: they were removed on 2026-12-25. Statements below about sourcedata/ describe earlier versions.

## What this dataset is

BIDS (raw) iEEG dataset: ML-STIM: intraoperative subthalamic nucleus microelectrode recordings in Parkinson's disease. This deposit contains 36 participant(s); 59 iEEG recording(s); task(s): stnmapping. Source record: https://zenodo.org/records/23259894.
NEMAR BIDS release of Zenodo record 10.5281/zenodo.23259894 (ML-STIM v2.0.0; concept 10.5281/zenodo.14894225). The record is openly released under CC-BY-4.0 ("Creative Commons Attribution 4.0 International").


## Citation and contact

Fabrizio Sciscenti, Valentina Agostini, Laura Rizzi, Michele Lanotte, Marco Ghislieri. "ML-STIM: intraoperative subthalamic nucleus microelectrode recordings in Parkinson's disease". https://zenodo.org/records/23259894. This deposit is a signal-identical BIDS conversion of that release.

## Source and licence
- Zenodo: Sciscenti F, Agostini V, Rizzi L, Lanotte M, Ghislieri M, "ML-STIM: Machine Learning for SubThalamic nucleus
  Intraoperative Mapping", version 2.0.0, doi:10.5281/zenodo.23259894 (all versions: 10.5281/zenodo.14894225; v1.0.0 =
  10.5281/zenodo.14894226 = the NeuroSet cohort, unchanged in v2). Licence stated by the record: CC-BY-4.0.
- Release README: "intraoperative MicroElectrode Recordings (MERs) and associated de-identified patient/recording metadata for
  SubThalamic Nucleus (STN) mapping in patients with Parkinson's disease undergoing Deep Brain Stimulation (DBS) surgery";
  NeuroSet (NeuroStar) 20 kHz, high-pass 200 Hz, 36 patients; AlphaMap (Alpha Omega) 12 kHz, high-pass 100 Hz, 86 patients;
  "Raw MERs data are already expressed in 'uV'"; Stereotactic and Functional Neurosurgery Unit, University of Turin.

## Contents
- 36 participants (`sub-P01`..`sub-P36` = NeuroSet cohort; release codes), 59 runs (`acq-left` / `acq-right` = hemisphere), 688 MER recordings, 7.6087 h of signal in total.
- Each run = the release recordings of one hemisphere written back to back in release order, each trimmed to its stated `length` (the release pads rows to the longest recording); the run is therefore DISCONTINUOUS at every recording boundary. `events.tsv` gives per recording the onset/duration in the run, the release row, electrode label, depth relative to the estimated target (um) and the authors' class (1 = inside STN, 0 = outside STN). Release rows whose stated `length` is 0 (no samples) are not written; they are listed in `code/summary.json` (`rows_with_zero_length`).
- Values in uV (release README). The retained NeuroSet rows are stored as float32 in the release and written exactly (`code/conversion_report.json` lists SHA-256 checksums for all release `.npz` files; conversion code in `code/` reflects the full v2.0.0 release while this deposit retains only the 36 NeuroSet patients).
- `sourcedata/zenodo-23259894/`: the per-hemisphere `NeuroSet/` metadata CSV files and `subject_details_v2.csv` filtered to the 36 NeuroSet subjects (the release README_v2.txt / CHANGELOG.md are summarised above, not copied: they hold the authors' e-mail addresses). `participants.tsv` repeats sex, age and disease duration from `subject_details_v2.csv`. The 86-patient AlphaMap cohort from Zenodo v2.0.0 was removed in v1.0.3 (see `CHANGES`).

## Ethics

Ethics Committee of A.O.U. Città della Salute e della Scienza di Torino; written informed consent (doi:10.1088/1741-2552/adf579).

Scope of that citation: the cited ML-STIM paper identifies the 36-patient NeuroSet cohort (`sub-P01`..`sub-P36` in this copy; Zenodo v1.0.0 = `10.5281/zenodo.14894226`, unchanged in Zenodo v2.0.0 = `10.5281/zenodo.23259894`, CC-BY-4.0). Only the 36 NeuroSet participants are included in this deposit; the 86 AlphaMap participants added in v2.0.0 were removed in v1.0.3.

## Conversion

Converted to BIDS iEEG (`DatasetType`: `raw`) using convert_mlstim_bids.py without altering the underlying signal values. Sidecar sampling frequency: 20000.0 Hz.

## Licence and ethics status (2026-12-04)

- Licence recorded for this deposit: CC-BY-4.0 (matching the open licence stated by the source record).
- Ethics approvals recorded in dataset_description.json: Ethics Committee of A.O.U. Città della Salute e della Scienza di Torino; written informed consent (doi:10.1088/1741-2552/adf579; covers the 36-patient NeuroSet cohort retained in this copy).

## At a glance

- 36 participant(s); 59 iEEG recording(s); task(s): stnmapping; device (sidecar): NeuroStar (NeuroSet); sampling 20000.0 Hz (conversion is signal-identical; details in Conversion above).

## Source Data (`sourcedata/`)

The `sourcedata/` directory contains 61 files from the Zenodo v2.0.0 release (NeuroSet cohort retained here):
- `sourcedata/README`: description of provenance and NeuroSet retention scope
- `sourcedata/zenodo-23259894/subject_details_v2.csv`: cohort demographic table filtered to the 36 NeuroSet patients (`P01`–`P36`)
- `sourcedata/zenodo-23259894/NeuroSet/P01/`..`P36/` (59 `.csv` files, one per patient-hemisphere `*_LEFT.csv` / `*_RIGHT.csv`): per-recording depth, electrode label, length, and target classification metadata tables corresponding to the 59 BIDS iEEG recordings
