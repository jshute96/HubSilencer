# HubSilencer

Process bike videos (e.g. GoPro) to remove freehub buzz, leaving just the natural sounds like tires, dirt, wind and speech.

## Demo videos

- [Trail ride](https://www.youtube.com/watch?v=qTaibk1Csew), with original audio, cleaned audio, and the removed audio.
- [Hub noise only](https://www.youtube.com/watch?v=XDLNPfkvTWY), spinning the wheel in a workstand.

Both are on an Ibis Ripmo V2 with I9 Hydra hubs, which is what I've tested.

## How it works

On the trail, freehub buzz overlaps heavily with tire/dirt sounds in frequency (~1.5–16 kHz), so static EQ cuts dull the dirt along with the hub. Instead, HubSilencer separates them by **time-domain stationarity** in wide perceptual bands:

- **Below ~1.1 kHz:** untouched (`0.0 dB` below `850 Hz`), preserving wind/trail feel and voice fundamentals.
- **10 overlapping ~1/2-octave bands (above ~1.1 kHz):** tracks a short centered stationary floor (`0.22 s`) per band and suppresses stationary hub buzz (including backpedaling swells and start/stop bursts) while letting broadband tire/gravel transients pass cleanly with zero narrowband "musical noise" (watery burbling).
- **Local roughness pedaling release:** measures 20 ms envelope roughness in `2.2–11 kHz` so the suppressor backs off automatically while pedaling (hub silent) without being fooled by start/stop step edges or backpedal cadence swells.
- **Zero-latency, bounded RAM, lossless video copy:** processes linked-stereo audio in overlapping 20 s chunks and remuxes video outputs with `-c:v copy` (preserving rotation and metadata).

## Requirements

- `ffmpeg` and `ffprobe`
- `gcc` (to build `hubsilencer_core`)

## Build & Install

```bash
make
make install              # installs hubsilencer to ~/.local/bin and core to ~/.local/libexec/hubsilencer
# or customize prefix:
make install PREFIX=/usr/local
```

## Usage

By default, `hubsilencer` writes `<input>_silenced.<ext>` matching the input format. If `--out` and/or `--removed-out` are specified, it writes only the listed output(s). Whether an output is video or audio-only is chosen automatically from its file extension (`.wav`, `.flac`, `.mp3`, `.m4a`, `.aac` write audio-only; video extensions copy the input video stream losslessly).

```bash
# Default ('crisp' preset): writes ride_silenced.mp4
hubsilencer ride.mp4

# Write both silenced and removed tracks in one pass (ride_silenced.mp4 and ride_removed.mp4)
hubsilencer ride.mp4 -r

# Custom silenced output path
hubsilencer ride.mp4 --out clean.mp4

# Write both in one pass with custom paths/formats (silenced video + removed WAV)
hubsilencer ride.mp4 --out clean.mp4 --removed-out hub.wav

# Write only the removed track
hubsilencer ride.mp4 --removed-out hub.wav

# Choose a preset: gentle | crisp (default) | strong
hubsilencer ride.mp4 -p strong --out clean.mp4

# Default output as audio-only WAV (writes ride_silenced.wav)
hubsilencer ride.mp4 --audio-only
```

## License

MIT. See [LICENSE](LICENSE).
