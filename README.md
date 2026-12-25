# A two-detector search below the LIGO catalog threshold

**None of 34 blind coincidences met the false-alarm threshold of one per day.** The search covered 2,096 seconds of simultaneous Hanford and Livingston data. All five catalog controls passed. The short windows and small template bank limit the scope of this result.

Read the [research note](NOTE.md) or [full report](REPORT.md). Open the [illustrated report](REPORT.html) and [interactive viewer](viewer.html) directly from disk. Both pages have embedded assets and work offline.

## Offline verification

Run these commands from the repository root. The release includes five catalog snapshots and ten exact strain extracts. File integrity checks need only `sha256sum`.

```bash
sha256sum -c PROTOCOL.sha256
sha256sum -c SHA256SUMS
```

For numerical checks, activate a Python environment with the packages in [requirements.txt](requirements.txt). The original run used CPython 3.12.14 on Linux. The report assumes the environment is named `.venv`. Leave Python assertions enabled.

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$PWD/.cache/mpl"
python3 verify.py
python3 verify.py --replay
```

The verifier checks file integrity, live masks, slide overlaps, the triggers behind each pair, ranks, tail counts, false-alarm rates, control timing, injection coverage and efficiency totals. It also checks a noiseless signal with SNR 12 at a known sample. Replay repeats these checks and reruns the numerical pipeline in a temporary directory. It compares the primary outputs byte for byte. Different math libraries or hardware can change low-order digits.

## Rebuild

To regenerate the results and figures, run `python3 audit.py`, then `python3 render.py` in a working copy. Both use the included extracts. Compare the output with the delivered manifest before changing any hashes. The renderer includes interpretations specific to the frozen run.

The optional `python3 fetch.py --compare` checks the extracts against their upstream sources. It requires curl and network access unless a separate byte-range cache is available. The cache is excluded from this release and from verification. Neither verification nor replay invokes the downloader.

## Data provenance

The five archived JSON records under `data/` identify the versioned [GWOSC event releases](https://gwosc.org/data/). The JSON strain entries provide the exact file URLs. The two detectors per event use the 4,096 Hz, 4,096 s HDF5 product. The reader checks the detector, file start and sample spacing. The source credit and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) terms apply to the public data. The derived arrays are contiguous extracts of seconds 1792 through 2304, with the upper endpoint excluded. No resampling, filling or filtering occurs during extraction.

- When populated, `data/ranges/` stores the HTTP byte ranges needed by h5py. Each name ends with the inclusive byte offsets. Its first line is the remote file size in decimal followed by a newline. The remaining bytes are the original range payload. These are partial inputs, so opening a range as a complete HDF5 file will fail.
- `fetch.py` reads cached ranges first. Missing ranges require curl and network access to GWOSC. A different HDF5 reader version may request different ranges. It skips existing NPZ files by default. The comparison option re-reads the sources without replacing the extracts.
- `data/EVENT-DETECTOR.npz` holds GPS start, strain, one-second quality and injection masks and bit names in bit order. No strain values from rejected frames are used in filtering or PSD estimation.
- `PROTOCOL.md` and its SHA-256 were frozen before examining search output. The numerical code checks the embedded digest on entry. The local hash is a change detector, with no independent timestamp.

## Results dictionary

- `run.json` records the protocol digest, per-slice start times, valid frames, searched frames, quality flag failures in seconds and aggregate exposures.
- `bank.csv` uses zero-based template IDs, detector-frame component and chirp masses in solar masses, and dimensionless signed aligned spin. `psd.npz` contains the band frequency grid in Hz and per-slice, per-instrument one-sided PSD arrays in strain squared per Hz.
- `controls.csv` contains the best surviving control pairs. Network SNR uses raw detector SNRs. The reweighted column gives the ranking statistic after the consistency test.
- `singles.csv` contains blind single-template peaks before the veto. Ticks are relative to the slice origin at 1,024 ticks per second. Chi columns always denote reduced chi-square.
- `slides.csv` gives per-slice live seconds and clustered counts for each integer shift, including zero. Only nonzero rows contribute to background exposure.
- `pairs.csv` includes raw and post-veto pairs. Both GPS columns give original detector times. Lag is H1 minus shifted L1 in milliseconds. Rank uses the selected mode. Tail and FAR per day apply only to zero shift.
- `injections.csv` records each random draw, frame start in slice seconds, arrival ticks, phase in radians, target network SNR, winning bank ID (−1 for no time match), recovered rank, FAR and final pass indicator. `efficiency.csv` gives grouped counts and Wilson interval endpoints as proportions.

The search covered short event-centered excerpts with a small bank. The blind interval, controls and null construction are defined in the protocol. Injections measure performance conditional on this waveform family, signal geometry, preprocessing and noise sample.
