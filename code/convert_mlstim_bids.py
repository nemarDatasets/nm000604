"""BIDS-iEEG conversion script for ML-STIM (Zenodo 23259894, NeuroSet cohort).

Usage: python convert_mlstim_bids.py mls <out_tree>
"""
import glob, hashlib, json, os, re, shutil, sys, zipfile

import numpy as np
import scipy.io as sio

R = os.environ.get("DATA_ROOT", "<PATH_TO_DATA>")
W = os.environ.get("WORK_DIR", "<PATH_TO_WORK>")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bids_io_common import wjson, wtsv, write_vhdr, scrub_mat_header, add_electrodes_na, sha256_file  # noqa: E402
import mne  # noqa: E402

mne.set_log_level("ERROR")
MODE, OUT = sys.argv[1], sys.argv[2]
COLS = ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "reference", "group", "status", "status_description", "description"]
QD = []


def copy_scrubbed_mat(src, dst):
    b = open(src, "rb").read()
    nb, _ = scrub_mat_header(b)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    open(dst, "wb").write(nb)
    return len(nb) == len(b) and nb[116:] == b[116:]


def write_run(D, stem, X, fs, names, comment, units=None):
    """X: samples x channels. int16 -> INT_16 (exact); float -> IEEE_FLOAT_32. Returns (roundtrip_exact, n_not_exact, mne_ok)."""
    if X.dtype == np.int16:
        Xw, fmt = np.ascontiguousarray(X.astype("<i2")), "INT_16"
        n_inexact = 0
    else:
        X = X.astype(np.float64)
        Xw, fmt = np.ascontiguousarray(X.astype("<f4")), "IEEE_FLOAT_32"
        n_inexact = int(np.sum(Xw.astype(np.float64) != X)) - int(np.sum(np.isnan(X)))
    Xw.tofile(os.path.join(D, stem + ".eeg"))
    write_vhdr(os.path.join(D, stem), X.shape[1], fs, names, units or ["n/a"] * X.shape[1], fmt=fmt, comment=comment)
    back = np.fromfile(os.path.join(D, stem + ".eeg"), dtype=Xw.dtype).reshape(X.shape)
    rt = bool(np.array_equal(back, Xw, equal_nan=True)) and (fmt == "IEEE_FLOAT_32" or bool(np.array_equal(back, X)))
    raw = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=True)
    g = raw.get_data().T
    ref = Xw.astype(np.float64)
    mne_ok = raw.n_times == X.shape[0] and len(raw.ch_names) == X.shape[1] and any(
        np.allclose(g, ref * k, rtol=1e-6, atol=0, equal_nan=True) for k in (1.0, 1e-6))
    if fmt == "IEEE_FLOAT_32":
        fin = np.isfinite(X)
        QD.append(dict(stem=stem, max_rel_err_f32=float(np.max(np.abs(ref[fin] - X[fin]) / np.maximum(np.abs(X[fin]), 1e-300))) if fin.any() else 0.0))
    else:
        QD.append(dict(stem=stem, max_rel_err_f32=0.0, int16_exact=True))
    return rt, n_inexact, bool(mne_ok)


def write_run_lean(D, stem, ds, fs, names, comment, chunk=500000):
    """Big (samples x channels) array-like (h5py dataset): stream to float32 BrainVision in sample chunks; read back every chunk
    (raw bytes vs float32 cast) and check MNE on the first, a middle and the last chunk. Returns (rt, n_not_f32_exact, mne_ok, absmax, std)."""
    ns, nch = ds.shape
    path = os.path.join(D, stem + ".eeg")
    n_inexact = 0; mre = 0.0; amax = 0.0; s1 = 0.0; s2 = 0.0; cnt = 0
    with open(path, "wb") as fo:
        for a in range(0, ns, chunk):
            x = np.asarray(ds[a:a + chunk], dtype=np.float64)
            x32 = x.astype("<f4")
            fo.write(np.ascontiguousarray(x32).tobytes())
            fin = np.isfinite(x)
            n_inexact += int(np.sum(x32.astype(np.float64)[fin] != x[fin]))
            if fin.any():
                mre = max(mre, float(np.max(np.abs(x32.astype(np.float64)[fin] - x[fin]) / np.maximum(np.abs(x[fin]), 1e-300))))
                amax = max(amax, float(np.max(np.abs(x[fin])))); s1 += float(x[fin].sum()); s2 += float((x[fin] ** 2).sum()); cnt += int(fin.sum())
    write_vhdr(os.path.join(D, stem), nch, fs, names, ["n/a"] * nch, comment=comment)
    rt = os.path.getsize(path) == ns * nch * 4
    mm = np.memmap(path, dtype="<f4", mode="r", shape=(ns, nch))
    for a in range(0, ns, chunk):
        if not np.array_equal(np.asarray(mm[a:a + chunk]), np.asarray(ds[a:a + chunk], dtype=np.float64).astype("<f4"), equal_nan=True):
            rt = False; break
    raw = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=False)
    mok = raw.n_times == ns and len(raw.ch_names) == nch
    for a in sorted({0, max(0, ns // 2 - chunk // 2), max(0, ns - chunk)}):
        b = min(ns, a + chunk)
        g = raw.get_data(start=a, stop=b).T
        ref = np.asarray(mm[a:b], dtype=np.float64)
        mok = mok and any(np.allclose(g, ref * k, rtol=1e-6, atol=0, equal_nan=True) for k in (1.0, 1e-6))
    del mm
    QD.append(dict(stem=stem, max_rel_err_f32=mre))
    std = (s2 / cnt - (s1 / cnt) ** 2) ** 0.5 if cnt else 0.0
    return bool(rt), n_inexact, bool(mok), amax, std


def priv_text(rec, lic_sentence):
    return (f"Private NEMAR copy of {rec}; do not publish. {lic_sentence} This copy was deposited as a PRIVATE, never-published "
            "NEMAR dataset by decision of Bruno Aristimunha (October 2026: \"push everything to nemar private\"; then: preprocessed "
            "and epoched time series count). Publication, release or any change of visibility is not authorised for this copy.")


def s_(x):
    """MATLAB cell/char -> python str."""
    while isinstance(x, np.ndarray) and x.dtype == object and x.size == 1:
        x = x.flat[0]
    if isinstance(x, np.ndarray):
        if x.dtype.kind in "US":
            return "".join(x.ravel().tolist()) if x.size else ""
        if x.size == 1:
            v = x.flat[0]
            return str(int(v)) if float(v).is_integer() else repr(float(v))
        if x.size == 0:
            return "n/a"
        return " ".join(str(v) for v in x.ravel().tolist())
    return str(x)




def topy(x):
    """MATLAB (squeeze_me) value -> JSON-able python."""
    if hasattr(x, "_fieldnames"):
        return {f: topy(getattr(x, f)) for f in x._fieldnames}
    if isinstance(x, np.ndarray):
        if x.dtype == object:
            return [topy(v) for v in x.ravel()]
        if x.dtype.kind in "US":
            return [str(v) for v in x.ravel()] if x.ndim else str(x)
        return x.ravel().tolist() if x.size != 1 else x.ravel()[0].item()
    if isinstance(x, (np.generic,)):
        return x.item()
    return x


# BCI2000 parameters that can identify a person, a place or a date: never copied (only "present, withheld" is recorded)
BND_WITHHELD = {"SubjectName", "DataDirectory", "StorageTime", "UserComment", "SignalSourceIP", "ApplicationIP", "SignalProcessingIP",
                "ConnectorInputAddress", "ConnectorOutputAddress", "SignalSourcePort", "ApplicationPort", "SignalProcessingPort",
                "ID_System", "ID_Amp", "ID_Montage", "DeviceIDMaster", "DeviceIDs", "SubjectSession", "SubjectRun"}


DATE_RX = [re.compile(r"\b\d{1,2}:\d{2}:\d{2} [A-Z][a-z]{2} +\d{1,2} \d{4}\b"), re.compile(r"\b[A-Z][a-z]{2} +\d{1,2},? \d{4}\b"),
           re.compile(r"\b\d{1,2} [A-Z][a-z]{2,8} \d{4}\b"), re.compile(r"\b\d{4}-\d{2}-\d{2}\b"), re.compile(r"\b\d{1,2}[/.]\d{1,2}[/.]\d{2,4}\b")]
UNDATED = [0]


def undate(v):
    """Replace date strings inside release metadata (e.g. BCI2000 software build stamps) by '[date omitted]'."""
    if isinstance(v, dict):
        return {k: undate(x) for k, x in v.items()}
    if isinstance(v, list):
        return [undate(x) for x in v]
    if isinstance(v, str):
        for rx in DATE_RX:
            v, n = rx.subn("[date omitted]", v); UNDATED[0] += n
    return v


# ================================================================================================ bnd
def mls():
    """Zenodo 14894225 -> latest version 23259894 (ML-STIM v2.0.0, Sciscenti, Agostini, Rizzi, Lanotte, Ghislieri): intraoperative
    STN microelectrode recordings (MER) of 122 Parkinson's disease patients (Turin): NeuroSet cohort 36 patients (20 kHz, HP 200 Hz),
    AlphaMap cohort 86 patients (12 kHz, HP 100 Hz); per patient and hemisphere one .npz (N recordings x max length, values in uV,
    rows zero-padded to the longest recording) and one .csv (patient, side, electrode, depth um, length samples, class 0/1).
    One run per patient x hemisphere: the N recordings (one per depth) written back to back (row[:length], release order) as a
    discontinuous single-channel run; events.tsv = one row per recording (depth, class, electrode). float32 BrainVision; values
    checked against the release row (NeuroSet float32 exact; AlphaMap float64 -> float32 exactness counted)."""
    import csv as _csv
    X0 = f"{W}/zen-14894225/extracted"
    det = {}
    with open(f"{W}/zen-14894225/src/subject_details_v2.csv", encoding="utf-8-sig") as f:
        for r in _csv.DictReader(f, delimiter=";"):
            det[r["patient"]] = r
    recs, subs = [], []
    nrows_total = 0; pad_nonzero = 0; tot_s = 0.0; zero_rows = []
    for system in ("NeuroSet", "AlphaMap"):
        fs = MLS_FS[system]
        for pd_ in sorted(glob.glob(f"{X0}/{system}/*")):
            pt = os.path.basename(pd_)
            assert re.match(r"^P\d+$", pt), pt
            sub = f"sub-{pt}"
            for npz in sorted(glob.glob(f"{pd_}/{pt}_*.npz")):
                side = re.match(rf"^{pt}_(LEFT|RIGHT)\.npz$", os.path.basename(npz)).group(1)
                cf = npz[:-4] + ".csv"
                sep = ";" if ";" in open(cf, encoding="utf-8-sig").readline() else ","
                rows = list(_csv.DictReader(open(cf, encoding="utf-8-sig"), delimiter=sep))
                z = np.load(npz, allow_pickle=False)
                assert len(z.files) == 1, z.files
                A = z[z.files[0]]
                assert A.ndim == 2 and A.shape[0] == len(rows), (npz, A.shape, len(rows))
                segs = []; keep = []
                for i, r in enumerate(rows):
                    L = int(r["length"]); assert 0 <= L <= A.shape[1], (npz, i, L, A.shape)
                    if L == 0:  # release row with no samples (length 0): nothing to write, listed in the report
                        zero_rows.append(dict(file=f"{system}/{pt}/{os.path.basename(npz)}", release_row=i + 1, all_zero=bool(np.all(A[i] == 0)), depth=r["depth"], cls=r["class"]))
                        continue
                    keep.append(i)
                    tail = A[i, L:]
                    if tail.size and np.any(tail != 0) and not np.all(np.isnan(tail)):
                        pad_nonzero += 1
                    segs.append(A[i, :L])
                X = np.concatenate(segs)[:, None]
                D = os.path.join(OUT, sub, "ieeg"); os.makedirs(D, exist_ok=True)
                stem = f"{sub}_task-stnmapping_acq-{side.lower()}_ieeg"
                rt, ninex, mok = write_run(D, stem, X if X.dtype == np.float32 else X.astype(np.float64), fs, ["MER"],
                                           comment=f"convert_mlstim_bids.py: Zenodo 23259894 {system}/{pt}/{os.path.basename(npz)}: {len(rows)} recordings back to back (row[:length], release order), uV", units=["uV"])
                ev = []; on = 0
                for i, r in enumerate(rows):
                    if i not in keep: continue
                    L = int(r["length"])
                    dep = int(float(r["depth"])) if str(r["depth"]).strip() else "n/a"
                    cl = int(float(r["class"])) if str(r["class"]).strip() else "n/a"
                    ev.append([round(on / fs, 6), round(L / fs, 6), "mer_recording", i + 1, r["electrode"] or "n/a", dep, cl,
                               {1: "inside STN", 0: "outside STN"}.get(cl, "n/a")])
                    on += L
                wtsv(os.path.join(D, stem.replace("_ieeg", "_events") + ".tsv"),
                     ["onset", "duration", "trial_type", "release_row", "electrode", "depth_um", "class", "class_label"], ev)
                wtsv(os.path.join(D, stem.replace("_ieeg", "_channels") + ".tsv"), COLS,
                     [["MER", "SEEG", "uV", MLS_HP[system], "n/a", fs, "n/a", f"{side.lower()} STN trajectory", "good", "n/a",
                       f"single-microelectrode recording (MER) along the {side.lower()} STN trajectory, {system} system; BIDS has no type for microelectrodes, SEEG is used; the release electrode label of each recording is in events.tsv"]])
                dur = X.shape[0] / fs; tot_s += dur
                wjson(os.path.join(D, stem + ".json"), {
                    "TaskName": "stnmapping", "TaskDescription": "Intraoperative microelectrode recording (MER) for subthalamic nucleus (STN) targeting during DBS surgery in Parkinson's disease; one recording per depth along the trajectory, labelled inside/outside STN by the authors.",
                    "SamplingFrequency": fs, "PowerLineFrequency": 50, "SoftwareFilters": "n/a",
                    "HardwareFilters": {"HighpassFilter": {"CutoffFrequency": MLS_HP[system], "Description": "high-pass during acquisition (release README)"}},
                    "Manufacturer": "NeuroStar (NeuroSet)" if system == "NeuroSet" else "Alpha Omega Engineering (AlphaMap)",
                    "iEEGReference": "n/a", "iEEGGround": "n/a", "iEEGPlacementScheme": "intraoperative microelectrode trajectory to the subthalamic nucleus",
                    "SEEGChannelCount": 1, "ECOGChannelCount": 0, "RecordingType": "discontinuous", "RecordingDuration": round(dur, 6),
                    "InstitutionName": "University of Turin, Stereotactic and Functional Neurosurgery Unit"})
                recs.append(dict(file=f"{system}/{pt}/{os.path.basename(npz)}", system=system, subject=pt, side=side, stem=stem, n_recordings=len(keep), n_release_rows=len(rows), n_samples=int(X.shape[0]),
                                 sfreq=fs, dur_s=dur, dtype=str(A.dtype), n_values_not_float32_exact=int(ninex), roundtrip=bool(rt), mne_ok=bool(mok), sha256_npz=sha256_file(npz)))
                nrows_total += len(keep)
                print(stem, len(rows), X.shape[0], A.dtype, "rt", rt, "mne", mok, "inexact", ninex, flush=True)
            if os.path.isdir(os.path.join(OUT, sub)):
                subs.append(sub)
            SDp = os.path.join(OUT, "sourcedata", "zenodo-23259894", system, pt); os.makedirs(SDp, exist_ok=True)
            for cf in sorted(glob.glob(f"{pd_}/*.csv")):
                shutil.copyfile(cf, os.path.join(SDp, os.path.basename(cf)))
    add_electrodes_na(OUT, "No coordinates are released; one microelectrode per hemisphere trajectory (depth of each recording relative to the estimated target in events.tsv).", types=("SEEG",))
    part = []
    for sub in subs:
        pt = sub[4:]
        d = det.get(pt) or det.get("P" + str(int(pt[1:]))) or {}
        part.append([sub, d.get("acquisition_system", "n/a"), d.get("dataset_version", "n/a"), d.get("gender") or "n/a", d.get("age") or "n/a", d.get("disease_duration") or "n/a"])
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "acquisition_system", "dataset_version", "sex", "age", "disease_duration"], part)
    wjson(os.path.join(OUT, "participants.json"), {"acquisition_system": {"Description": "MER system (release subject_details_v2.csv)"},
        "dataset_version": {"Description": "release version that first contained the patient (1.0.0 or 2.0.0)"},
        "sex": {"Description": "release column 'gender'", "Levels": {"M": "male", "F": "female"}}, "age": {"Description": "age", "Units": "year"},
        "disease_duration": {"Description": "time since Parkinson's disease diagnosis", "Units": "year"}})
    wjson(os.path.join(OUT, "task-stnmapping_events.json"), {"release_row": {"Description": "row of the release .npz/.csv (1-based)"},
        "electrode": {"Description": "release electrode label"}, "depth_um": {"Description": "estimated distance from the surgical target", "Units": "um"},
        "class": {"Description": "authors' label", "Levels": {"0": "outside STN", "1": "inside STN"}}, "class_label": {"Description": "text of class"}})
    SD = os.path.join(OUT, "sourcedata", "zenodo-23259894")
    for f in ("subject_details_v2.csv",):  # README_v2.txt / CHANGELOG.md not copied (author e-mail addresses, release dates); summarised in README
        shutil.copyfile(f"{W}/zen-14894225/src/{f}", os.path.join(SD, f))
    hrs = tot_s / 3600
    lic = "The record is openly released under CC-BY-4.0 (\"Creative Commons Attribution 4.0 International\")."
    priv = priv_text("Zenodo record 10.5281/zenodo.23259894 (ML-STIM v2.0.0; concept 10.5281/zenodo.14894225)", lic)
    wjson(os.path.join(OUT, "dataset_description.json"), {
        "Name": "ML-STIM: Machine Learning for SubThalamic nucleus Intraoperative Mapping",
        "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": "CC-BY-4.0",
        "Authors": ["Fabrizio Sciscenti", "Valentina Agostini", "Laura Rizzi", "Michele Lanotte", "Marco Ghislieri"],
        "HowToAcknowledge": "Cite the Zenodo record doi:10.5281/zenodo.23259894 (ML-STIM v2.0.0) and Sciscenti F, Agostini V, Rizzi L, Lanotte M, Ghislieri M (2025) ML-STIM: Machine Learning for SubThalamic nucleus Intraoperative Mapping. Journal of Neural Engineering, doi:10.1088/1741-2552/adf579.",
        "ReferencesAndLinks": ["https://doi.org/10.5281/zenodo.23259894", "https://doi.org/10.5281/zenodo.14894225", "https://doi.org/10.1088/1741-2552/adf579"],
        "SourceDatasets": [{"DOI": "10.5281/zenodo.23259894", "URL": "https://zenodo.org/records/23259894", "Version": "2.0.0"}],
        "GeneratedBy": [{"Name": "convert_mlstim_bids.py", "Description": "Per patient x hemisphere, the release MER rows (trimmed to their stated length) written back to back as BrainVision float32 in uV; per-recording depth/class in events.tsv. Code in code/."}]})
    open(os.path.join(OUT, "README"), "w").write(f"""# ML-STIM: intraoperative STN microelectrode recordings (MER) in Parkinson's disease - PRIVATE NEMAR COPY

{priv}

## Source and licence
- Zenodo: Sciscenti F, Agostini V, Rizzi L, Lanotte M, Ghislieri M, "ML-STIM: Machine Learning for SubThalamic nucleus
  Intraoperative Mapping", version 2.0.0, doi:10.5281/zenodo.23259894 (all versions: 10.5281/zenodo.14894225; v1.0.0 =
  10.5281/zenodo.14894226 = the NeuroSet cohort, unchanged in v2). Licence stated by the record: CC-BY-4.0.
- Release README: "intraoperative MicroElectrode Recordings (MERs) and associated de-identified patient/recording metadata for
  SubThalamic Nucleus (STN) mapping in patients with Parkinson's disease undergoing Deep Brain Stimulation (DBS) surgery";
  NeuroSet (NeuroStar) 20 kHz, high-pass 200 Hz, 36 patients; AlphaMap (Alpha Omega) 12 kHz, high-pass 100 Hz, 86 patients;
  "Raw MERs data are already expressed in 'uV'"; Stereotactic and Functional Neurosurgery Unit, University of Turin.

## Contents
- {len(subs)} participants (`sub-P01`..`sub-P36` = NeuroSet, `sub-P001`.. = AlphaMap; release codes), {len(recs)} runs
  (`acq-left` / `acq-right` = hemisphere), {nrows_total} MER recordings, {hrs:.4f} h of signal in total.
- Each run = the release recordings of one hemisphere written back to back in release order, each trimmed to its stated
  `length` (the release pads rows to the longest recording); the run is therefore DISCONTINUOUS at every recording boundary.
  `events.tsv` gives per recording the onset/duration in the run, the release row, electrode label, depth relative to the
  estimated target (um) and the authors' class (1 = inside STN, 0 = outside STN). Release rows whose stated `length` is 0
  (no samples) are not written; they are listed in code/summary.json (`rows_with_zero_length`).
- Values in uV (release README). NeuroSet rows are stored as float32 in the release and written exactly; AlphaMap rows are
  float64 in the release and written as float32 (values not exactly representable: see code/conversion_report.json,
  `n_values_not_float32_exact`; the release .npz SHA-256 are listed there).
- `sourcedata/zenodo-23259894/`: the per-hemisphere metadata CSV files and subject_details_v2.csv as released (the release
  README_v2.txt / CHANGELOG.md are summarised above, not copied: they hold the authors' e-mail addresses). participants.tsv
  repeats sex, age and disease duration from subject_details_v2.csv.
""")
    open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
    return recs, subs, hrs, True, dict(n_mer_recordings=nrows_total, rows_with_zero_length=zero_rows, rows_with_nonzero_padding=pad_nonzero,
                                       n_values_not_float32_exact=sum(r["n_values_not_float32_exact"] for r in recs))


# ================================================================================================ jaq
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    fn = {"mls": mls}[MODE]
    recs, subs, hrs, src_ok, extra = fn()
    os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
    for f in (os.path.abspath(__file__), os.path.join(os.path.dirname(os.path.abspath(__file__)), "bids_io_common.py")):
        shutil.copy(f, os.path.join(OUT, "code", os.path.basename(f)))
    json.dump(recs, open(os.path.join(OUT, "code", "conversion_report.json"), "w"), indent=0, default=str)
    json.dump(QD, open(os.path.join(OUT, "code", "precision_report.json"), "w"), indent=0, default=str)
    ok = all(r["roundtrip"] and r["mne_ok"] for r in recs) and src_ok
    summ = dict(mode=MODE, runs=len(recs), subjects=subs, n_subjects=len(subs), hours=hrs, rt_all=ok, sourcedata_identical_after_header=src_ok,
                max_rel_err_f32=max((q["max_rel_err_f32"] or 0.0 for q in QD), default=0.0), **extra)
    json.dump(summ, open(os.path.join(OUT, "code", "summary.json"), "w"), indent=1)
    print(json.dumps(summ))
    print("CONVERT_DONE" if ok else "CONVERT_RT_FAIL")
