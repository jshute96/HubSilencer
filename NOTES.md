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

---

## 3. Current Architecture (`hubsilencer_core.c`)

### Key physical insight: separate by *time-domain stationarity*, not just frequency
Above ~1.5 kHz, hub buzz and tire/dirt sounds share the same frequency range, but behave oppositely in time:
- **Hub buzz is stationary** over hundreds of milliseconds, filling the quiet gaps between gravel hits. On our test clips, the 10 ms RMS dynamic spread (`p85 − p15` in `2.5–12 kHz`) collapses to **~2.0–4.5 dB** while coasting.
- **Tire/dirt/gravel sounds are short, broadband transients** (10–30 ms crunches spanning multiple octaves). While pedaling (hub silent), the `2.5–12 kHz` spread opens up to **~6.0–9.0 dB**.

### DSP pipeline
1. **Short-window STFT (`N = 1024`, `HOP = 256`):**
   - At 48 kHz: `21.3 ms` window, `5.3 ms` hop (75% overlap), Hann analysis & synthesis windows (`sum(win^2) = 1.5`, exact unity overlap-add reconstruction).
   - Short enough that 10–20 ms gravel crunches pop cleanly above the stationary floor instead of being diluted across a long window.
   - Internally zero-pads by `N` samples at chunk boundaries for **exact 0-sample latency** (verified via cross-correlation lag = `0` samples).
2. **Linked-stereo power:**
   - Computes combined power `P[f,k] = mean_c(|X_c[f,k]|^2)` across all channels and applies one shared real gain mask to every channel, preserving stereo imaging and inter-channel phase.
3. **16 overlapping log-spaced (~1/3-octave) raised-cosine bands (`0.75 * fmin` to `0.45 * sr`):**
   - Replaces narrow 47 Hz bin gating with wide perceptual band gating.
   - Averaging power across wide bands dramatically reduces statistical noise variance, and reconstructing per-bin gain by smooth band interpolation makes **narrowband musical noise mathematically impossible**.
   - Also ~4× faster than per-bin sliding percentiles (`~7.5 s` for a 3m38s 1.2 GB 2.7K60 MP4).
4. **Per-band stationary floor (`Ehat[f,b]`):**
   - Light 3-frame temporal smoothing `[0.15, 0.70, 0.15]` on band power, then a `0.60 s` sliding window percentile (`pct = 0.48` for `crisp`).
5. **Broadband transient opener (`2.2–11 kHz`):**
   - Measures total `2.2–11 kHz` frame energy relative to its `0.60 s` sliding median (`bb_thresh = 1.65`, `bb_boost = 0.75`).
   - Real dirt/gravel crunches spike across many octaves simultaneously and snap the high end open toward `0 dB`, while single-band fluctuations stay down.
6. **Dynamic-spread pedaling release (`w_hub`):**
   - Computes `spread = p85 − p15` of `2.2–11 kHz` frame energy (in dB) over the `0.60 s` window, smoothed over `0.18 s`.
   - `spread <= 5.0 dB` (coasting/buzzing) → `w_hub = 1.0` (full floor depth).
   - `spread >= 7.5 dB` (pedaling/dynamic trail) → `w_hub = 0.10` (suppression backs off smoothly so pedaling trail air stays open and bright).
7. **Frequency-shaped floor & crossover:**
   - Below `fmin - 250 Hz` (`1300 Hz` for `crisp`): gain is strictly `1.0` (`0.0 dB` change).
   - Smooth linear crossover ramp over `fmin ± 250 Hz`.
   - Floor depth ramps smoothly from `floor_mid` (`-15 dB`) below `2.4 kHz` to `floor_hi` (`-20 dB`) above `5.4 kHz`, matching where hub energy vs. dirt body lives.
8. **Gain smoothing:**
   - `1-2-1` smoothing across adjacent bands + fast-attack (`0.85`) / smooth-release (`0.25`) recursive temporal smoothing to keep gravel attacks crisp without pumping.
9. **Bounded RAM streaming & zero-cost dual output:**
   - Processes audio in `20 s` core chunks with `1 s` left/right overlap-save context (bounded memory for arbitrarily long rides, verified click-free across chunk boundaries).
   - Because `IFFT(X * 1) == in` identically, dual-output mode (`-r` / `--removed-out`) writes `removed = in - out` during the same pass with zero extra FFTs. Verified to match `IFFT(X * (1 - g))` and satisfy `silenced + removed == original` to within `1 LSB` (16-bit PCM).

---

## 4. Measured Performance (`crisp` preset on 85–91 s GoPro clip)

| Band (Hz) | Coast floor (`p15`) | Coast peaks (`p90`) | Pedal floor (`p15`) | Pedal peaks (`p90`) |
|---|---:|---:|---:|---:|
| `300–1100` | `0.0 dB` | `0.0 dB` | `0.0 dB` | `0.0 dB` |
| `1400–3000` | `-7.5 dB` | `-1.8 dB` | `-2.3 dB` | `-1.8 dB` |
| `3000–6000` | `-16.2 dB` | `-4.9 dB` | `-4.6 dB` | `-0.3 dB` |
| `6000–10000` | `-20.9 dB` | `-8.3 dB` | `-6.1 dB` | `-1.0 dB` |
| `10000–14000` | `-28.0 dB` | `-11.6 dB` | `-10.6 dB` | `-1.0 dB` |

- **Speech:** spot-checked on riders talking at the end of the ride (`208–215 s`); voice fundamentals sit below `1.55 kHz` and sibilants are short transients, so speech passes through naturally.
- **Speed:** `~7.5 s` wall time for a 3m38s `1.2 GB` 2.7K60 GoPro MP4 (including lossless `-c:v copy` remux).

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
