# HubSilencer — Technical Notes & Engineering Log

Background, empirical measurements, failed approaches, and design details from developing HubSilencer against GoPro mountain bike ride audio (`2704×1520 59.94 fps HEVC`, `48 kHz stereo AAC`) and isolated garage hub recordings.

---

## 1. Acoustic Anatomy of Freehub Noise (Garage vs. Trail)

### In a quiet garage (isolated freewheel spin-down)
- A ratcheting freehub is a periodic train of sharp broadband pawl clicks repeating at click rate $f_0 = \text{POE} \times \text{wheel rev/s}$.
- In a spectrogram, this produces:
  1. **A harmonic comb** at $k \cdot f_0$ (e.g., smoothly dropping from `137 Hz → 85 Hz` on test hub 1, `106 Hz → 50 Hz` on hub 2 as the wheel spins down).
  2. **Broad resonance bands** shaped by the hub shell/spokes/rim — on our test hubs, concentrated around **2.4–3.8 kHz**, **8–9 kHz**, and **11–13 kHz**.

### On the trail (GoPro action camera)
- The hub sounds dramatically different in a trail recording:
  - **The harmonic comb smears out** above ~1.5 kHz due to higher wheel speed, rapid micro-speed fluctuations over bumps/braking, pawl timing jitter, and GoPro AAC compression. Below ~1.2 kHz, wind rumble masks the lower teeth.
  - **What reaches the ear** is a continuous, stationary high-frequency buzz spanning **~1.5–16 kHz**, with resonance peaks matching the garage hubs:
    - Measured coasting vs. pedaling excess on an 85–91 s test clip (pedaling starts abruptly at `88.2 s`):
      - `2.4–3.8 kHz`: **+5 to +7.3 dB** (peaking around 2.8–3.0 kHz)
      - `6–14 kHz`: **+3 dB** climbing to **+15–20 dB** at 10.6–13.8 kHz
      - `<1.2 kHz`: dominated by wind rumble; cutting `<1.5 kHz` did not meaningfully reduce perceived hub buzz.
  - **GoPro AAC bandwidth switching artifact:** the GoPro AAC encoder drops its upper frequency cutoff from ~17 kHz down to ~14 kHz during pedaling when HF energy falls. That ceiling step is a codec artifact, not the hub itself.
  - **GoPro stereo correlation:** in wind-reduction mode, L and R channels are effectively mono (`corr = 1.000` below 3 kHz, `0.995` in 3–6 kHz, `0.88–0.98` above 6 kHz), so mid/side (`L - R`) tricks cannot isolate the hub.

---

## 2. Approaches Tried That Didn't Work Well (and Why)

1. **Comb / click-rate tracking (waveform & envelope autocorrelation, harmonic comb scoring 40 Hz–2.5 kHz):**
   - Worked cleanly on garage recordings, but produced no trackable curve on trail audio (across 50 ms–500 ms windows). Trail speed jitter and overlapping clicks/noise destroy narrow comb structure.
2. **High-shelf / low-pass above 9 kHz:**
   - Measurably dropped 10–14 kHz coasting energy by ~10 dB down to pedaling levels, but made almost no perceptual difference — the annoying buzz lives heavily in **1.5–6 kHz**, where human hearing is most sensitive.
3. **Fixed high-shelf cut at 2 kHz (`-6` to `-15 dB`):**
   - Reduced hub buzz, but heavily dulled tire/dirt crispness across the entire video (including pedaling sections where no hub buzz exists).
4. **Reference-profile spectral subtraction + coasting gate (`10–14 kHz / 1–4 kHz` ratio):**
   - Required a hand-labeled coasting/pedaling reference clip.
   - Ratio-based coasting gate missed early coasting stretches and false-triggered on loud pedaling events.
   - Subtracting a 30th-percentile bin profile only cut `1.6–2.3 dB` in 1–10 kHz — barely audible.
5. **Per-bin STFT stationary-floor Wiener gating (513 narrow 47 Hz bins, v1–v4):**
   - Successfully removed the hub buzz and preserved transients, **but introduced classic FFT "musical noise"**: a watery, underwater burbling/chirping sound present only while coasting.
   - **Root cause:** in broadband stationary noise (hub buzz), individual 47 Hz FFT bins follow a high-variance exponential/chi-squared distribution frame-to-frame. Random bins intermittently spike above threshold for 10–20 ms, snapping open isolated narrowband sine blips across 1.6–14 kHz.
   - **Smoking-gun test:** running v4 on the quiet garage hub clips (or high-passing the cleaned trail clip `>1.6 kHz` boosted `+10 dB`) made the watery burbling unmistakable.
6. **16-band v5 with `0.60 s` window and `0.60 s` IQR (`p85 − p15`) pedaling gate:**
   - Eliminated almost all trail burbling, **but testing on `samples/garage-test.mp4` (variable speeds, starts/stops, and backpedaling) exposed three failure modes**:
     1. **Backpedaling & start/stop bursts barely cut (`p90` cut only `-4` to `-7 dB`):** a `0.60 s` sliding window is longer than a short burst or half-crank swell, so `p85 − p15` blew up to `7.5–47 dB` across silence↔buzz step edges and crank swells — fooling `w_hub` into thinking the rider was pedaling and turning suppression off.
     2. **Subtle residual burbling during steady garage spins (`iqr160` jumped `1.41 → 3.33 dB`):** 16 ~1/3.5-octave bands were still narrow enough in 1.5–3 kHz that sweeping comb harmonics or variance fluttered individual bands above `alpha = 1.75` even when total broadband energy was flat.
     3. **Residual buzz level:** `-15 / -20 dB` above `1.55 kHz` still left audible remnant buzz in `1.1–14 kHz` on loud close-mic spins.

---

## 3. Current Architecture (`hubsilencer_core.c`)

### Key physical insight: separate by *time-domain stationarity*, not just frequency
Above ~1.5 kHz, hub buzz and tire/dirt sounds share the same frequency range, but behave oppositely in time:
- **Hub buzz is stationary** over hundreds of milliseconds, filling the quiet gaps between gravel hits. On our test clips, the 10 ms RMS dynamic spread (`p85 − p15` in `2.5–12 kHz`) collapses to **~2.0–4.5 dB** while coasting.
- **Tire/dirt/gravel sounds are short, broadband transients** (10–30 ms crunches spanning multiple octaves). While pedaling (hub silent), the `2.5–12 kHz` spread opens up to **~6.0–9.0 dB**.

### DSP pipeline (v6)
1. **Short-window STFT (`N = 1024`, `HOP = 256`):**
   - At 48 kHz: `21.3 ms` window, `5.3 ms` hop (75% overlap), Hann analysis & synthesis windows (`sum(win^2) = 1.5`, exact unity overlap-add reconstruction).
   - Short enough that 10–20 ms gravel crunches pop cleanly above the stationary floor instead of being diluted across a long window.
   - Internally zero-pads by `N` samples at chunk boundaries for **exact 0-sample latency** (verified via cross-correlation lag = `0` samples).
2. **Linked-stereo power:**
   - Computes combined power `P[f,k] = mean_c(|X_c[f,k]|^2)` across all channels and applies one shared real gain mask to every channel, preserving stereo imaging and inter-channel phase.
3. **10 overlapping log-spaced (~1/2-octave) raised-cosine bands (`0.75 * fmin` to `0.45 * sr`):**
   - Replaces narrow FFT-bin gating with wide ~1/2-octave perceptual bands.
   - Averaging power across wide bands collapses statistical variance, and reconstructing per-bin gain by smooth band interpolation prevents narrowband musical noise.
4. **Short centered stationary floor (`win_sec = 0.22 s`, `pct = 0.50`):**
   - Light 3-frame temporal smoothing `[0.20, 0.60, 0.20]` on band power, then a `0.22 s` centered sliding median.
   - Still much longer than `10–40 ms` gravel crunches (so dirt impacts pop cleanly above the floor), yet short enough to lock instantly onto abrupt start/stop coasting edges and track backpedaling swells without attack leakage.
5. **Broadband-gated transient opening (`2.2–11 kHz`):**
   - Measures total `2.2–11 kHz` frame energy relative to its `0.22 s` sliding median (`bb_thresh = 1.70`).
   - Individual band openings (`post > alpha`) are weighted down (`0.20 + 0.80 * bb_act`) when total broadband HF energy is flat, eliminating steady-spin comb-sweep flutter while letting real broadband dirt crunches (and strong narrowband impacts `> 2.2 * alpha`) open cleanly toward `0 dB`.
6. **Local 20 ms envelope roughness pedaling release (`w_hub`):**
   - Instead of `0.60 s` `p85 − p15` (which blew up on start/stop step edges and backpedal swells), computes `d20[f] = |Ebb_10ms[f] − Ebb_10ms[f − 4]|` (21 ms lag) and takes its median over a `0.28 s` window (smoothed `0.12 s`).
   - Empirical `d20` values cleanly separate every hub mode from pedaling:
     - Garage steady spin: `0.67 dB`
     - Garage backpedaling: `0.82 dB`
     - Garage start/stop bursts: `0.86 dB`
     - Trail coasting (`GX013294` & `GX013282`): `1.22–1.35 dB`
     - Trail pedaling (hub silent): **`2.04 dB`**
   - Maps `d20 <= 1.40 dB` → `w_hub = 1.0` (full hub cut), smoothly tapering to `w_hub = 0.08` at `d20 >= 2.15 dB` (pedaling release).
7. **3-tier frequency-shaped floor & crossover (`fmin = 1100 Hz` for `crisp`):**
   - Below `fmin - 250 Hz` (`850 Hz`): gain is strictly `1.0` (`0.0 dB` change), preserving wind rumble and voice fundamentals.
   - Smooth crossover ramp over `fmin ± 250 Hz`.
   - Floor ramps smoothly from `floor_lo` (`-10 dB` at `1.1–2.4 kHz`) → `floor_mid` (`-18 dB` at `2.4 kHz`) → `floor_hi` (`-25 dB` above `5.5 kHz`).
8. **Gain smoothing:**
   - `1-2-1` smoothing across adjacent bands + fast-attack (`0.85`) / smooth-release (`0.25`) recursive temporal smoothing.
9. **Bounded RAM streaming & zero-cost dual output:**
   - Processes audio in `20 s` core chunks with `1 s` left/right overlap-save context (bounded memory for arbitrarily long rides, verified click-free across chunk boundaries).
   - Because `IFFT(X * 1) == in` identically, dual-output mode (`-r` / `--removed-out`) writes `removed = in - out` during the same pass with zero extra FFTs. Verified to match `IFFT(X * (1 - g))` and satisfy `silenced + removed == original` to within `1 LSB` (16-bit PCM).

---

## 4. Measured Performance (`crisp` preset, v5 vs. v6 in `2.2–11 kHz`)

| Test clip | v5 median cut | v5 `p90` cut | v5 `iqr160` | **v6 median cut** | **v6 `p90` cut** | **v6 `iqr160`** (orig) |
|---|---:|---:|---:|---:|---:|---:|
| Garage steady spin (`14–22 s`) | `-18.4 dB` | `-15.9 dB` | `3.33` | **`-23.1 dB`** | **`-22.9 dB`** | **`1.70`** (`1.41`) |
| Garage start/stop (`66–76 s`) | `-16.0 dB` | `-4.1 dB` | `5.04` | **`-22.1 dB`** | **`-20.5 dB`** | **`2.30`** (`2.26`) |
| Garage backpedal (`88–98 s`) | `-14.2 dB` | `-7.3 dB` | `5.00` | **`-22.7 dB`** | **`-22.4 dB`** | **`2.40`** (`2.18`) |
| Trail 1 coast (`85–88 s`) | `-11.6 dB` | `-4.6 dB` | `9.00` | **`-15.7 dB`** | **`-4.9 dB`** | **`7.08`** (`3.01`) |
| Trail 1 pedal (`88.4–90.8 s`) | `-4.3 dB` | `-0.9 dB` | `8.87` | **`-4.8 dB`** | **`-2.0 dB`** | **`8.06`** (`5.08`) |

- **Speech & second ride (`GX013282`):** verified by ear on `GX013294` speech (`208–215 s`), `GX013282` descents (`30–45 s`, `100–115 s` + rider exclamation), and `+10 dB` high-passed `>1.6 kHz` burble checks — zero watery burbling and natural voices/gravel.
- **Speed:** `~7.5 s` wall time for a 3m38s `1.2 GB` 2.7K60 GoPro MP4 (`<5 s` for dual-output `108 s` `garage-test.mp4`).

---

## 5. Diagnostic Workflow for Future Tuning

Two quick listening checks expose almost any issue immediately:
1. **Listen to the removed track (`--removed-out hub.wav`):**
   - Should sound like isolated freehub buzz that drops to near-silence whenever the rider starts pedaling, with minimal crisp gravel hits leaking into it.
2. **High-pass the silenced output above `1.6 kHz` and boost `+10 dB`:**
   ```bash
   ffmpeg -i ride_silenced.mp4 -af "highpass=f=1600:poles=2,highpass=f=1600:poles=2,volume=10dB" hi_check.wav
   ```
   - Instantly reveals any residual hub whine, pumping, or musical noise/burbling that might otherwise be half-masked by low-end wind rumble.
3. **Test on isolated garage hub spins:**
   - The cleanest torture test for musical noise/burbling, because there is no wind or dirt to hide artifacts. (Note: in a quiet garage, low hub harmonics below `1.55 kHz` remain audible by design since `fmin` leaves `<1.3 kHz` untouched for trail audio.)

---

## 6. Known Limitations & Ideas for Later Sessions

- **Smooth pavement / steady high-frequency hiss:** continuous stationary hiss above `1.55 kHz` (e.g., smooth tarmac tire roll or steady high-pitched wind hiss) has low dynamic spread like a hub and will also be attenuated somewhat. Usually harmless or mildly beneficial on MTB trails; worth testing on road/gravel rides.
- **Very loud or unusually pitched hubs:** different freehubs (e.g., 36T ratchet vs. 690 POE Hydra vs. angry-bee Chris King) have different dominant resonance bands. Exposing `--fmin` or custom floor depth on the CLI (or adding hub-specific presets) would be straightforward if needed.
- **Preserving GoPro telemetry (`gpmd`) on remux:** the current `ffmpeg` remux (`-map 0:v:0 -map 1:a:0 -map_metadata 0`) preserves video, rotation matrix, creation time, and GPS location tags, but drops the GoPro `gpmd` binary telemetry stream (`Stream #0:3`, containing `GPS5`, `ACCL`, `GYRO`). If GoPro Quik / Telemetry Overlay compatibility is desired later, investigate preserving the `gpmd` data track (`-map 0:d? -c:d copy -copy_unknown`, verifying MP4 muxer compatibility).
- **Optional telemetry-assisted gating:** GoPro `gpmd` accelerometer/GPS data could in principle detect full stops (`speed ≈ 0`) or cadence, though the purely audio-based spread release already generalizes across any camera without needing GoPro metadata.
- **Multithreading / SIMD:** `hubsilencer_core` is already ~30× real-time single-threaded; chunk-level parallelism is trivial if processing hours of footage in batch.
