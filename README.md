[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000604-blue)](https://doi.org/10.82901/nemar.nm000604)

# ML-STIM: Machine Learning for SubThalamic nucleus Intraoperative Mapping

## What this dataset is

BIDS (raw) iEEG dataset: ML-STIM: intraoperative subthalamic nucleus microelectrode recordings in Parkinson's disease. This deposit contains 36 participant(s); 59 iEEG recording(s); task(s): stnmapping. Source record: https://zenodo.org/records/23259894.
NEMAR BIDS release of Zenodo record 10.5281/zenodo.23259894 (ML-STIM v2.0.0; concept 10.5281/zenodo.14894225). The record is openly released under CC-BY-4.0 ("Creative Commons Attribution 4.0 International").


## Citation and contact

Fabrizio Sciscenti, Valentina Agostini, Laura Rizzi, Michele Lanotte, Marco Ghislieri. "ML-STIM: intraoperative subthalamic nucleus microelectrode recordings in Parkinson's disease". https://zenodo.org/records/23259894. This deposit is a signal-identical BIDS conversion of that release.

## Source

https://zenodo.org/records/23259894 (DOI 10.5281/zenodo.23259894, version 2.0.0)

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
- Values in uV (release README). The retained NeuroSet rows are stored as float32 in the release and written exactly (`code/conversion_report.json` lists SHA-256 checksums for the 59 NeuroSet `.npz` files of the release; like this deposit, the conversion code in `code/` covers only the 36 NeuroSet patients).
- `participants.tsv` carries sex, age and disease duration for the 36 NeuroSet subjects. The 86-patient AlphaMap cohort from Zenodo v2.0.0 was removed in v1.0.3 (see `CHANGES`).

## Ethics

Quoted from the ML-STIM paper (Sciscenti et al. 2025, *Journal of Neural Engineering*, doi:10.1088/1741-2552/adf579), which describes the 36 patients of the NeuroSet cohort:

> This study received approval from the Ethics Committee of A.O.U. Città della Salute e della Scienza di Torino—A.O. Ordine Mauriziano—A.S.L. ‘Città di Torino’ (Approval No. 0092029, granted on 11 September 2018). In accordance with the Declaration of Helsinki, all participants provided written informed consent for the experimental procedure.

## Conversion

Converted to BIDS iEEG (`DatasetType`: `raw`) using convert_mlstim_bids.py without altering the underlying signal values. Sidecar sampling frequency: 20000.0 Hz.

## Source Data

Original upstream source tables are not part of this NEMAR copy (no `sourcedata/` directory).
