// hubsilencer_core.c — Multiband zero-musical-noise freehub buzz suppressor for cycling audio
// Reads interleaved float32 PCM on stdin, writes cleaned float32 PCM on stdout.
// Zero latency, bounded RAM via overlapping 20s chunks, linked-stereo coherent gain.
// Uses 16 overlapping ~1/3-octave perceptual bands above fmin so the gain curve is
// smooth across frequency — eliminating narrow-bin "musical noise" (watery burbling).
//
// Usage: hubsilencer_core CHANNELS SAMPLERATE FMIN ALPHA FLOOR_MID FLOOR_HI PCT BB_THRESH BB_BOOST RESID [REMOVED_PCM_PATH]

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <unistd.h>

#define N 1024
#define HOP 256
#define NBANDS 16
#define CHUNK_CORE_SEC 20
#define CHUNK_PAD_SEC 1

static void fft(double complex *a, int n, int inv) {
    for (int i = 1, j = 0; i < n; i++) {
        int b = n >> 1;
        for (; j & b; b >>= 1) j ^= b;
        j |= b;
        if (i < j) { double complex t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (int len = 2; len <= n; len <<= 1) {
        double complex w = cexp((inv ? 2.0 : -2.0) * M_PI * I / len);
        for (int i = 0; i < n; i += len) {
            double complex wn = 1.0;
            for (int k = 0; k < len / 2; k++) {
                double complex u = a[i + k], v = a[i + k + len / 2] * wn;
                a[i + k] = u + v;
                a[i + k + len / 2] = u - v;
                wn *= w;
            }
        }
    }
    if (inv) for (int i = 0; i < n; i++) a[i] /= n;
}

static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static inline double clamp01(double v) {
    return v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v);
}

typedef struct {
    int ch;
    int sr;
    double fmin;
    double alpha;
    double floor_mid;
    double floor_hi;
    double pct;
    double bb_thresh;
    double bb_boost;
    int resid_mode;
} Params;

static void process_buffer(const float *in, float *out, size_t nframes, const Params *p) {
    if (nframes == 0) return;
    int ch = p->ch;
    int sr = p->sr;
    size_t pad = N;
    size_t tot = nframes + 2 * pad;

    int F = (int)((tot - N) / HOP + 1);
    int K = N / 2 + 1;
    double bw = (double)sr / N;

    double win[N];
    for (int i = 0; i < N; i++) win[i] = 0.5 - 0.5 * cos(2.0 * M_PI * i / N);
    double norm = 0.0;
    for (int shift = 0; shift < N; shift += HOP) norm += win[shift] * win[shift];

    // Deinterleave & zero-pad channels
    float **xch = malloc((size_t)ch * sizeof(float *));
    double complex **Xch = malloc((size_t)ch * sizeof(double complex *));
    for (int c = 0; c < ch; c++) {
        xch[c] = calloc(tot, sizeof(float));
        for (size_t i = 0; i < nframes; i++) {
            xch[c][pad + i] = in[i * (size_t)ch + (size_t)c];
        }
        Xch[c] = malloc((size_t)F * K * sizeof(double complex));
    }

    // Forward STFT + combined stereo power P[f, k]
    double *P = calloc((size_t)F * K, sizeof(double));
    double complex a[N];
    for (int c = 0; c < ch; c++) {
        for (int f = 0; f < F; f++) {
            size_t base = (size_t)f * HOP;
            for (int i = 0; i < N; i++) a[i] = xch[c][base + i] * win[i];
            fft(a, N, 0);
            for (int k = 0; k < K; k++) {
                Xch[c][(size_t)f * K + k] = a[k];
                double re = creal(a[k]), im = cimag(a[k]);
                P[(size_t)f * K + k] += (re * re + im * im) / ch;
            }
        }
    }

    // Build 16 overlapping log-spaced (~1/3-octave) raised-cosine bands from 0.75*fmin to 0.45*sr
    double f_lo_band = p->fmin * 0.75;
    double f_hi_band = sr * 0.45;
    if (f_lo_band < 200.0) f_lo_band = 200.0;
    if (f_hi_band <= f_lo_band * 1.5) f_hi_band = sr * 0.48;

    double fc[NBANDS];
    for (int b = 0; b < NBANDS; b++) {
        fc[b] = f_lo_band * pow(f_hi_band / f_lo_band, (double)b / (NBANDS - 1));
    }
    double log_step = log(f_hi_band / f_lo_band) / (NBANDS - 1);
    double W[NBANDS][N / 2 + 1];
    double Wsum_k[N / 2 + 1];
    memset(W, 0, sizeof(W));
    memset(Wsum_k, 0, sizeof(Wsum_k));
    for (int k = 1; k < K; k++) {
        double lf = log(k * bw);
        for (int b = 0; b < NBANDS; b++) {
            double d = fabs(lf - log(fc[b])) / (1.5 * log_step);
            if (d < 1.0) {
                double w = 0.5 * (1.0 + cos(M_PI * d));
                W[b][k] = w;
                Wsum_k[k] += w;
            }
        }
    }

    // Per-band power E[f, b] with light temporal smoothing [0.15, 0.70, 0.15]
    double *Eraw = calloc((size_t)F * NBANDS, sizeof(double));
    for (int f = 0; f < F; f++) {
        for (int b = 0; b < NBANDS; b++) {
            double s = 0.0;
            for (int k = 1; k < K; k++) {
                if (W[b][k] > 0.0) s += W[b][k] * P[(size_t)f * K + k];
            }
            Eraw[(size_t)f * NBANDS + b] = s;
        }
    }
    double *E = calloc((size_t)F * NBANDS, sizeof(double));
    for (int f = 0; f < F; f++) {
        for (int b = 0; b < NBANDS; b++) {
            double s = 0.0, ws = 0.0;
            for (int df = -1; df <= 1; df++) {
                int g = f + df; if (g < 0 || g >= F) continue;
                double wt = (df == 0) ? 0.70 : 0.15;
                s += wt * Eraw[(size_t)g * NBANDS + b];
                ws += wt;
            }
            E[(size_t)f * NBANDS + b] = s / ws;
        }
    }

    // Broadband 2.2-11 kHz energy for spread-based pedaling release + global transient opener
    int k_bb0 = (int)(2200.0 / bw);
    int k_bb1 = (int)(11000.0 / bw);
    if (k_bb0 < 1) k_bb0 = 1;
    if (k_bb1 >= K) k_bb1 = K - 1;
    double *Ebb = malloc((size_t)F * sizeof(double));
    double *Ebb_db = malloc((size_t)F * sizeof(double));
    for (int f = 0; f < F; f++) {
        double e = 0.0;
        for (int k = k_bb0; k <= k_bb1; k++) e += P[(size_t)f * K + k];
        Ebb[f] = e;
        Ebb_db[f] = 10.0 * log10(e + 1e-30);
    }

    int halfW = (int)(0.5 * 0.60 * sr / HOP);
    if (halfW < 5) halfW = 5;
    double *buf = malloc((size_t)(2 * halfW + 1) * sizeof(double));

    double *Ebb_floor = malloc((size_t)F * sizeof(double));
    double *w_hub_raw = malloc((size_t)F * sizeof(double));
    for (int f = 0; f < F; f++) {
        int f0 = f - halfW; if (f0 < 0) f0 = 0;
        int f1 = f + halfW; if (f1 >= F) f1 = F - 1;
        int m = 0;
        for (int g = f0; g <= f1; g++) buf[m++] = Ebb_db[g];
        qsort(buf, (size_t)m, sizeof(double), cmpd);
        double p15 = buf[(int)(0.15 * (m - 1))];
        double p50 = buf[(int)(0.50 * (m - 1))];
        double p85 = buf[(int)(0.85 * (m - 1))];
        Ebb_floor[f] = pow(10.0, p50 / 10.0);
        double spread = p85 - p15;
        double t = clamp01((spread - 5.0) / 2.5);
        w_hub_raw[f] = 1.0 - 0.90 * t;
    }

    double *w_hub = malloc((size_t)F * sizeof(double));
    int smW = (int)(0.09 * sr / HOP);
    for (int f = 0; f < F; f++) {
        double s = 0.0; int cnt = 0;
        for (int g = f - smW; g <= f + smW; g++) {
            if (g >= 0 && g < F) { s += w_hub_raw[g]; cnt++; }
        }
        w_hub[f] = s / cnt;
    }

    // Per-band sliding percentile stationary floor (16 bands -> ultra fast & rock-steady!)
    double *Ehat = calloc((size_t)F * NBANDS, sizeof(double));
    for (int b = 0; b < NBANDS; b++) {
        for (int f = 0; f < F; f++) {
            int f0 = f - halfW; if (f0 < 0) f0 = 0;
            int f1 = f + halfW; if (f1 >= F) f1 = F - 1;
            int m = 0;
            for (int g = f0; g <= f1; g++) buf[m++] = E[(size_t)g * NBANDS + b];
            qsort(buf, (size_t)m, sizeof(double), cmpd);
            Ehat[(size_t)f * NBANDS + b] = buf[(int)(p->pct * (m - 1))];
        }
    }
    free(buf);

    // Smooth per-band transient gain
    double *Gb = malloc((size_t)F * NBANDS * sizeof(double));
    for (int f = 0; f < F; f++) {
        double bb_post = Ebb[f] / (Ebb_floor[f] + 1e-30);
        double bb_exc = bb_post - p->bb_thresh;
        double g_bb = (bb_exc > 0.0) ? (bb_exc / (bb_exc + 0.50)) : 0.0;
        double wh = w_hub[f];

        for (int b = 0; b < NBANDS; b++) {
            double f_hi_blend = clamp01((fc[b] - 2400.0) / 3000.0);
            double fl_db = p->floor_mid * (1.0 - f_hi_blend) + p->floor_hi * f_hi_blend;
            double gmin = pow(10.0, (fl_db * wh) / 20.0);

            double post = E[(size_t)f * NBANDS + b] / (Ehat[(size_t)f * NBANDS + b] + 1e-30);
            double num = post - p->alpha;
            double g_band = (num > 0.0) ? (num / (num + 0.45)) : 0.0;

            double g_trans = g_band + p->bb_boost * g_bb * (1.0 - g_band);
            Gb[(size_t)f * NBANDS + b] = gmin + (1.0 - gmin) * g_trans;
        }
    }

    // Smooth across adjacent bands (1-2-1) + fast-attack / smooth-release across time
    double *Gbsm = malloc((size_t)F * NBANDS * sizeof(double));
    for (int f = 0; f < F; f++) {
        for (int b = 0; b < NBANDS; b++) {
            double s = 2.0 * Gb[(size_t)f * NBANDS + b], ws = 2.0;
            if (b > 0)          { s += Gb[(size_t)f * NBANDS + b - 1]; ws += 1.0; }
            if (b + 1 < NBANDS) { s += Gb[(size_t)f * NBANDS + b + 1]; ws += 1.0; }
            Gbsm[(size_t)f * NBANDS + b] = s / ws;
        }
    }
    for (int b = 0; b < NBANDS; b++) {
        double prev = Gbsm[b];
        for (int f = 1; f < F; f++) {
            double cur = Gbsm[(size_t)f * NBANDS + b];
            if (cur > prev) prev = 0.85 * cur + 0.15 * prev;
            else            prev = 0.25 * cur + 0.75 * prev;
            Gbsm[(size_t)f * NBANDS + b] = prev;
        }
    }

    // Precompute frequency crossover ramp wf[k]
    double wf_k[N / 2 + 1];
    for (int k = 0; k < K; k++) {
        wf_k[k] = clamp01((k * bw - (p->fmin - 250.0)) / 500.0);
    }

    // Reconstruct smooth per-bin gain from 16 wide bands & inverse STFT per channel
    double *ych = malloc(tot * sizeof(double));
    for (int c = 0; c < ch; c++) {
        memset(ych, 0, tot * sizeof(double));
        for (int f = 0; f < F; f++) {
            for (int k = 0; k < K; k++) {
                double g = 1.0;
                if (wf_k[k] > 0.0 && Wsum_k[k] > 0.0) {
                    double gb = 0.0;
                    for (int b = 0; b < NBANDS; b++) {
                        if (W[b][k] > 0.0) gb += W[b][k] * Gbsm[(size_t)f * NBANDS + b];
                    }
                    gb /= Wsum_k[k];
                    g = (1.0 - wf_k[k]) + wf_k[k] * gb;
                }
                double gg = p->resid_mode ? (1.0 - g) : g;
                a[k] = Xch[c][(size_t)f * K + k] * gg;
            }
            for (int k = 1; k < N / 2; k++) a[N - k] = conj(a[k]);
            fft(a, N, 1);
            size_t base = (size_t)f * HOP;
            for (int i = 0; i < N; i++) {
                ych[base + i] += creal(a[i]) * win[i] / norm;
            }
        }
        for (size_t i = 0; i < nframes; i++) {
            out[i * (size_t)ch + (size_t)c] = (float)ych[pad + i];
        }
    }

    free(ych);
    free(Gbsm); free(Gb); free(Ehat); free(w_hub); free(w_hub_raw);
    free(Ebb_floor); free(Ebb_db); free(Ebb); free(E); free(Eraw); free(P);
    for (int c = 0; c < ch; c++) { free(Xch[c]); free(xch[c]); }
    free(Xch); free(xch);
}

static void print_usage(FILE *out) {
    fprintf(out,
        "Usage: hubsilencer_core [CHANNELS [SAMPLERATE [FMIN [ALPHA [FLOOR_MID [FLOOR_HI [PCT [BB_THRESH [BB_BOOST [RESID [REMOVED_PCM_PATH]]]]]]]]]]]\n"
        "\n"
        "Low-level DSP engine for HubSilencer. Reads interleaved 32-bit float PCM\n"
        "(f32le) from stdin and writes processed f32le PCM to stdout.\n"
        "\n"
        "For normal use on video or audio files, run the 'hubsilencer' wrapper script instead:\n"
        "  hubsilencer --help\n"
        "\n"
        "Positional arguments (with 'crisp' defaults):\n"
        "  CHANNELS          Number of interleaved channels, 1..8 (default: 2)\n"
        "  SAMPLERATE        Sample rate in Hz (default: 48000)\n"
        "  FMIN              Crossover frequency in Hz (default: 1550)\n"
        "  ALPHA             Per-band transient ratio threshold (default: 1.75)\n"
        "  FLOOR_MID         Mid-high suppression floor in dB (default: -15)\n"
        "  FLOOR_HI          High-frequency suppression floor in dB (default: -20)\n"
        "  PCT               Sliding stationary-floor percentile 0..1 (default: 0.48)\n"
        "  BB_THRESH         Broadband transient ratio threshold (default: 1.65)\n"
        "  BB_BOOST          Broadband transient opener weight 0..1 (default: 0.75)\n"
        "  RESID             0 = cleaned audio on stdout (default), 1 = removed hub audio on stdout\n"
        "  REMOVED_PCM_PATH  Optional path to also write removed f32le PCM in the same pass (when RESID=0)\n");
}

int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_usage(stdout);
            return 0;
        }
    }
    if (argc == 1 && isatty(STDIN_FILENO)) {
        print_usage(stderr);
        return 2;
    }

    Params p;
    p.ch         = argc > 1  ? atoi(argv[1]) : 2;
    p.sr         = argc > 2  ? atoi(argv[2]) : 48000;
    p.fmin       = argc > 3  ? atof(argv[3]) : 1550.0;
    p.alpha      = argc > 4  ? atof(argv[4]) : 1.75;
    p.floor_mid  = argc > 5  ? atof(argv[5]) : -15.0;
    p.floor_hi   = argc > 6  ? atof(argv[6]) : -20.0;
    p.pct        = argc > 7  ? atof(argv[7]) : 0.48;
    p.bb_thresh  = argc > 8  ? atof(argv[8]) : 1.65;
    p.bb_boost   = argc > 9  ? atof(argv[9]) : 0.75;
    p.resid_mode = argc > 10 ? atoi(argv[10]) : 0;
    const char *removed_path = (argc > 11 && argv[11][0] != '\0') ? argv[11] : NULL;

    if (p.ch < 1 || p.ch > 8) {
        fprintf(stderr, "hubsilencer_core: unsupported channels %d\n", p.ch);
        return 1;
    }

    FILE *rem_fp = NULL;
    if (removed_path && !p.resid_mode) {
        rem_fp = fopen(removed_path, "wb");
        if (!rem_fp) {
            perror("hubsilencer_core: fopen removed_path");
            return 1;
        }
    }

    size_t core_len = (size_t)CHUNK_CORE_SEC * (size_t)p.sr;
    size_t pad_len  = (size_t)CHUNK_PAD_SEC * (size_t)p.sr;
    size_t buf_cap  = core_len + 2 * pad_len;

    float *in_buf  = malloc(buf_cap * (size_t)p.ch * sizeof(float));
    float *out_buf = malloc(buf_cap * (size_t)p.ch * sizeof(float));
    float *rem_buf = rem_fp ? malloc(buf_cap * (size_t)p.ch * sizeof(float)) : NULL;
    if (!in_buf || !out_buf || (rem_fp && !rem_buf)) {
        fprintf(stderr, "hubsilencer_core: out of memory\n");
        if (rem_fp) fclose(rem_fp);
        return 1;
    }

    size_t have = 0;
    size_t left_ctx = 0;
    int eof = 0;

    while (!eof) {
        while (have < buf_cap) {
            size_t want = buf_cap - have;
            size_t got = fread(in_buf + have * (size_t)p.ch, sizeof(float) * (size_t)p.ch, want, stdin);
            have += got;
            if (got < want) { eof = 1; break; }
        }
        if (have <= left_ctx) break;

        process_buffer(in_buf, out_buf, have, &p);

        size_t emit_start = left_ctx;
        size_t emit_end = eof ? have : ((have > pad_len) ? (have - pad_len) : have);
        if (emit_end > emit_start) {
            size_t emit_frames = emit_end - emit_start;
            size_t off = emit_start * (size_t)p.ch;
            fwrite(out_buf + off,
                   sizeof(float) * (size_t)p.ch,
                   emit_frames,
                   stdout);
            if (rem_fp) {
                size_t ns = emit_frames * (size_t)p.ch;
                for (size_t i = 0; i < ns; i++) {
                    rem_buf[i] = in_buf[off + i] - out_buf[off + i];
                }
                fwrite(rem_buf, sizeof(float) * (size_t)p.ch, emit_frames, rem_fp);
            }
        }

        if (eof) break;

        size_t keep_start = (emit_end > pad_len) ? (emit_end - pad_len) : 0;
        size_t keep = have - keep_start;
        memmove(in_buf, in_buf + keep_start * (size_t)p.ch, keep * (size_t)p.ch * sizeof(float));
        left_ctx = emit_end - keep_start;
        have = keep;
    }

    if (rem_fp) fclose(rem_fp);
    free(rem_buf);
    free(in_buf);
    free(out_buf);
    return 0;
}
