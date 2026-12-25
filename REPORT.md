# A two-detector search below catalog threshold

**0 of 34 blind coincidences passed the one-per-day threshold.** The strongest had a reweighted network rank of 6.5150 and an estimated false-alarm rate (FAR) of 27.83 per day. The search covered 2,096 seconds of simultaneous H1 and L1 strain. All five catalog controls met the timing and signal-to-noise ratio (SNR) requirements.

The result applies to five short windows and a bank of 15 templates. It cannot exclude additional mergers in these windows or estimate the population rate.

## Observations and exclusions

We selected five 512 s excerpts of public [GWOSC strain](https://gwosc.org/data/) from O1, O2 and O3a. Each excerpt comes from the middle of a 4,096 s release at 4,096 Hz. Slice names identify nearby catalog events. Blind pairs come from outside the reserved event windows.

| Slice | Start GPS | Live (s) | Singles | Vetoed | Blind pairs |
| --- | --- | --- | --- | --- | --- |
| GW150914 | 1126259207 | 448 | 3071 | 16 | 10 |
| GW151226 | 1135136095 | 304 | 2054 | 15 | 3 |
| GW170104 | 1167559681 | 448 | 3118 | 2 | 5 |
| GW170814 | 1186741606 | 448 | 3080 | 3 | 10 |
| GW190521_074359 | 1242459602 | 448 | 2805 | 0 | 6 |

Each slice lost 16 s to edge guards and 48 s to the control exclusion. H1 failed the DATA and CBC quality tests for 133 s near GW151226. Requiring complete, valid 32 s frames removed 144 additional seconds of searchable time there. The five original excerpts total 2,560 s of paired data. All five requested quality and injection flags were present. No other slice lost time to those checks.

We locked PROTOCOL.md locally before filtering. Its SHA-256 is `5f9736cefbb97a2eb58d8a2043d2ec8b1985fabaad78d25699326a408f28d7e5`. This records the procedure used here. It provides no external time attestation. Event selection and template choices used public catalog information. The off-source search applied fixed rules without manual selection of foreground peaks.

## Positive controls

| Control | Bank ID | H1 SNR | L1 SNR | Network SNR | H1 − L1 (ms) | Rank |
| --- | --- | --- | --- | --- | --- | --- |
| GW150914 | 9 | 19.28 | 13.32 | 23.43 | 6.84 | 21.65 |
| GW151226 | 3 | 10.07 | 7.09 | 12.31 | 0.98 | 12.02 |
| GW170104 | 12 | 9.10 | 9.68 | 13.29 | -2.93 | 13.29 |
| GW170814 | 13 | 9.35 | 13.44 | 16.37 | 8.79 | 15.94 |
| GW190521_074359 | 14 | 12.09 | 21.00 | 24.23 | 4.88 | 22.71 |

![Matched-filter SNR over time for each recovered control](figures/controls.png)

These are measured peaks for the winning same-template pair. Network SNR is the quadrature sum of the two raw values. Rank uses reweighted values. Positive delay means H1 peaked later. All absolute delays are below 10 ms and within the 12 ms cut. The lag grid is 0.977 ms. Both peaks must lie within 100 ms of the reference and network SNR must reach 8. This checks timing compatibility only. It does not establish sky position or reproduce catalog parameter inference.

## Blind coincidences and the empirical null

We shifted L1 relative to H1 by every nonzero integer second from −200 to +200 within each slice, without wrapping. We required both paired times to fall inside the overlapping shifted masks. The 2,000 slice shifts accumulated **561,944 s (6.504 days)** of overlap. Each retained slide pair competes with the full bank. At rank r the estimated daily FAR is 86,400 × (1 + count of slide ranks ≥ r) / 561,944. The smallest reportable rate is 0.1538 per day. At most five slide pairs can be as loud as a qualifying foreground pair.

![Empirical false alarm rates before and after the veto](figures/background.png)

The point marks the highest ranked blind pair after the veto. Its H1 and L1 SNRs were 4.91 and 4.29. Its lag of -10.74 ms falls within the search allowance but exceeds the approximate 10 ms geometric travel time. The null produced 180 pairs at least as loud. The table lists the five highest ranked blind pairs.

| Slice | H1 GPS (s) | H1 − L1 (ms) | Rank | Slide tail | FAR per day |
| --- | --- | --- | --- | --- | --- |
| GW170104 | 1167559995.931641 | -10.74 | 6.5150 | 180 | 27.83 |
| GW150914 | 1126259312.484375 | -0.98 | 6.2342 | 745 | 114.70 |
| GW150914 | 1126259322.961914 | 2.93 | 6.2296 | 765 | 117.77 |
| GW150914 | 1126259646.215820 | -5.86 | 6.1801 | 981 | 150.98 |
| GW170104 | 1167560114.296875 | 7.81 | 6.1465 | 1153 | 177.43 |

The floor uses an added count even beyond the loudest slide. Slides reuse the same data, including outliers. Their exposure is a calibration device, not independent observing time. Pooling across runs also mixes sensitivities and noise states. We do not infer an astrophysical probability from this FAR.

## What the glitch veto changed

The eight-band consistency test rejected 36 of 14,128 blind single-template peaks. Several peaks can come from the same transient. We found 7,835 clustered slide pairs before the test and 7,813 after veto and reweighting. The maximum rank fell from 17.80 to 7.48. At rank 8 or higher the number fell from 13 to zero. The raw and processed searches each gave 34 zero-shift clusters. The highest raw pair had a FAR of 53.66 per day on its own background.

![Reduced chi-square versus SNR in the blind intervals](figures/veto.png)

For example, the loudest raw slide used a +68 s offset in the GW150914 slice. Its L1 peak at GPS 1126259245.230469 had SNR 17.16 and reduced chi-square 28.03. It failed the cutoff of 3. A poor template fit can arise from noise or waveform mismatch. Without auxiliary channels this test cannot identify an instrumental cause.

## Recovery in real noise

We added 600 signals to separate copies of conditioned blind spectra and searched the full bank again. Each cell has eight trials per slice. The two instruments received equal optimal SNR, a shared random phase, opposite sign and a relative delay of up to nine lag ticks. Each trial required both recovered peaks within 50 ms of their injected arrivals. The stricter column also requires a FAR at or below one per day on the original null.

![Recovery fractions by detector-frame chirp mass and optimal network SNR](figures/injections.png)

| Chirp mass (M☉) | Target SNR | Time match (95% interval) | Also passes FAR (95% interval) |
| --- | --- | --- | --- |
| 9.75 | 6 | 27/40 (67.5%, 52.0–79.9%) | 12/40 (30.0%, 18.1–45.4%) |
| 9.75 | 8 | 37/40 (92.5%, 80.1–97.4%) | 34/40 (85.0%, 70.9–92.9%) |
| 9.75 | 10 | 40/40 (100.0%, 91.2–100.0%) | 40/40 (100.0%, 91.2–100.0%) |
| 9.75 | 12 | 40/40 (100.0%, 91.2–100.0%) | 40/40 (100.0%, 91.2–100.0%) |
| 9.75 | 16 | 40/40 (100.0%, 91.2–100.0%) | 40/40 (100.0%, 91.2–100.0%) |
| 25.48 | 6 | 29/40 (72.5%, 57.2–83.9%) | 12/40 (30.0%, 18.1–45.4%) |
| 25.48 | 8 | 38/40 (95.0%, 83.5–98.6%) | 34/40 (85.0%, 70.9–92.9%) |
| 25.48 | 10 | 40/40 (100.0%, 91.2–100.0%) | 40/40 (100.0%, 91.2–100.0%) |
| 25.48 | 12 | 40/40 (100.0%, 91.2–100.0%) | 40/40 (100.0%, 91.2–100.0%) |
| 25.48 | 16 | 40/40 (100.0%, 91.2–100.0%) | 40/40 (100.0%, 91.2–100.0%) |
| 40.00 | 6 | 20/40 (50.0%, 35.2–64.8%) | 5/40 (12.5%, 5.5–26.1%) |
| 40.00 | 8 | 38/40 (95.0%, 83.5–98.6%) | 30/40 (75.0%, 59.8–85.8%) |
| 40.00 | 10 | 40/40 (100.0%, 91.2–100.0%) | 39/40 (97.5%, 87.1–99.6%) |
| 40.00 | 12 | 40/40 (100.0%, 91.2–100.0%) | 40/40 (100.0%, 91.2–100.0%) |
| 40.00 | 16 | 40/40 (100.0%, 91.2–100.0%) | 40/40 (100.0%, 91.2–100.0%) |

At target SNR 6, 29 of 120 injections passed the FAR cut. At SNR 8, 98 of 120 passed. At SNR 10, 119 of 120 passed. All 240 at SNR 12 and 16 passed. Error bars and table ranges give descriptive 95% Wilson intervals. The points are offset horizontally for readability. Real noise was reused, and low-SNR trials can match accidental peaks. The signals were in the bank and added after conditioning. These results do not include losses from preprocessing, a general distribution of orientations or waveform mismatch.

## Analysis details

We high-pass filtered at 20 Hz, tapered 32 s frames and searched central 16 s intervals in the 30–450 Hz band. A median of overlapping 4 s Hann periodograms from blind data, corrected for median bias, supplied a one-sided power spectral density (PSD) for each detector and slice. The correlation weights the data and template by the inverse PSD. The off-source samples used for PSD estimation also enter the search.

The aligned-spin [IMRPhenomD model](https://arxiv.org/abs/1508.07253) supplied 15 detector-frame templates. We retained single-detector peaks at SNR ≥ 4 with a 0.10 s minimum spacing per template and frame. An [Allen frequency-band test](https://arxiv.org/abs/gr-qc/0405045) compares the complex SNR in each band with its expected fraction. We rejected reduced chi-square c above 3 and multiplied surviving SNRs for c > 1 by [(1 + c³)/2] raised to −1/6. We paired identical templates within 12 ms and clustered within 250 ms of H1 time. No phase cut, auxiliary-channel classifier or coherent signal model was used.

## Reproduction and credit

Run `.venv/bin/python verify.py --replay` from the audit directory to validate the manifest and repeat the numerical analysis. README.md describes setup, data extraction and the table fields. Open viewer.html offline to inspect the matched-filter tracks and trial counts.

We used public strain from the Gravitational Wave Open Science Center, supported by the LIGO Scientific Collaboration, Virgo Collaboration and KAGRA Collaboration. The [GWOSC data sets](https://gwosc.org/data/) are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This analysis extracted intervals, applied filtering and generated derived statistics. The archived release records are [GW150914](https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/), [GW151226](https://gwosc.org/eventapi/json/GWTC-1-confident/GW151226/v2/), [GW170104](https://gwosc.org/eventapi/json/GWTC-1-confident/GW170104/v2/), [GW170814](https://gwosc.org/eventapi/json/GWTC-1-confident/GW170814/v3/), [GW190521_074359](https://gwosc.org/eventapi/json/GWTC-2.1-confident/GW190521_074359/v2/).
