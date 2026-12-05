// hubsilencer_core.c — Multiband zero-musical-noise freehub buzz suppressor for cycling audio
// Reads interleaved float32 PCM on stdin, writes cleaned float32 PCM on stdout.
// Zero latency, bounded RAM via overlapping 20s chunks, linked-stereo coherent gain.
//
// Key DSP properties (v6):
//  - 10 overlapping wide (~1/2-octave) raised-cosine bands above fmin + broadband-gated
//    per-band opening -> eliminates narrowband "musical noise" and steady-spin comb flutter.
//  - Short centered stationary-floor window (~0.22s) -> tracks backpedaling volume swells
//    and abrupt start/stop coasting bursts while letting 10-40ms gravel transients pop through.
//  - Local 20ms envelope roughness (median |dB[f] - dB[f-4]| over 0.28s) for pedaling release ->
//    invariant to start/stop step transitions and slow backpedaling swells.
//  - Smooth 3-tier frequency floor (floor_lo -> floor_mid -> floor_hi) with exact 0.0 dB
//    passthrough below fmin - 250 Hz (preserving wind/trail feel and voice fundamentals).
//
// Usage: hubsilencer_core CH SR FMIN ALPHA FLOOR_LO FLOOR_MID FLOOR_HI PCT WIN_SEC BB_THRESH ROUGH_LO ROUGH_HI RESID [REMOVED_PCM_PATH]

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <unistd.h>

#define N 1024
#define HOP 256
#define NBANDS 10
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
    double floor_lo;
    double floor_mid;
    double floor_hi;
    double pct;
    double win_sec;
    double bb_thresh;
    double rough_lo;
    double rough_hi;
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

    // Forward STFT + linked-stereo combined power P[f, k]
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

    // Build 10 overlapping log-spaced (~1/2-octave) raised-cosine bands from 0.75*fmin to 0.45*sr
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

    // Per-band power E[f, b] with light temporal smoothing [0.20, 0.60, 0.20]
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
                double wt = (df == 0) ? 0.60 : 0.20;
                s += wt * Eraw[(size_t)g * NBANDS + b];
                ws += wt;
            }
            E[(size_t)f * NBANDS + b] = s / ws;
        }
    }

    // Broadband 2.2-11 kHz energy for transient opener & local 20ms roughness pedaling release
    int k_bb0 = (int)(2200.0 / bw);
    int k_bb1 = (int)(11000.0 / bw);
    if (k_bb0 < 1) k_bb0 = 1;
    if (k_bb1 >= K) k_bb1 = K - 1;
    double *Ebb = malloc((size_t)F * sizeof(double));
    double *Ebb_10ms = malloc((size_t)F * sizeof(double));
    for (int f = 0; f < F; f++) {
        double e = 0.0;
        for (int k = k_bb0; k <= k_bb1; k++) e += P[(size_t)f * K + k];
        Ebb[f] = e;
    }
    for (int f = 0; f < F; f++) {
        double e = Ebb[f];
        if (f + 1 < F) e = 0.5 * (e + Ebb[f + 1]);
        Ebb_10ms[f] = 10.0 * log10(e + 1e-30);
    }

    int lag20 = (int)lround(0.020 * sr / HOP);
    if (lag20 < 2) lag20 = 2;
    double *d20 = calloc((size_t)F, sizeof(double));
    for (int f = lag20; f < F; f++) {
        d20[f] = fabs(Ebb_10ms[f] - Ebb_10ms[f - lag20]);
    }

    // Local 20ms roughness over 0.28s window -> invariant to start/stop edges & backpedal swells
    int halfR = (int)(0.5 * 0.28 * sr / HOP);
    if (halfR < 5) halfR = 5;
    int halfW = (int)(0.5 * p->win_sec * sr / HOP);
    if (halfW < 4) halfW = 4;
    int maxBuf = 2 * (halfR > halfW ? halfR : halfW) + 1;
    double *buf = malloc((size_t)maxBuf * sizeof(double));

    double *w_hub_raw = malloc((size_t)F * sizeof(double));
    double rough_span = p->rough_hi - p->rough_lo;
    if (rough_span < 0.05) rough_span = 0.05;
    for (int f = 0; f < F; f++) {
        int f0 = f - halfR; if (f0 < lag20) f0 = lag20;
        int f1 = f + halfR; if (f1 >= F) f1 = F - 1;
        int m = 0;
        for (int g = f0; g <= f1; g++) buf[m++] = d20[g];
        if (m == 0) { w_hub_raw[f] = 1.0; continue; }
        qsort(buf, (size_t)m, sizeof(double), cmpd);
        double med_r = buf[m / 2];
        double t = clamp01((med_r - p->rough_lo) / rough_span);
        w_hub_raw[f] = 1.0 - 0.92 * t;
    }

    double *w_hub = malloc((size_t)F * sizeof(double));
    int smW = (int)(0.06 * sr / HOP);
    for (int f = 0; f < F; f++) {
        double s = 0.0; int cnt = 0;
        for (int g = f - smW; g <= f + smW; g++) {
            if (g >= 0 && g < F) { s += w_hub_raw[g]; cnt++; }
        }
        w_hub[f] = s / cnt;
    }

    // Short-window broadband stationary floor
    double *Ebb_floor = malloc((size_t)F * sizeof(double));
    for (int f = 0; f < F; f++) {
        int f0 = f - halfW; if (f0 < 0) f0 = 0;
        int f1 = f + halfW; if (f1 >= F) f1 = F - 1;
        int m = 0;
        for (int g = f0; g <= f1; g++) buf[m++] = Ebb[g];
        qsort(buf, (size_t)m, sizeof(double), cmpd);
        Ebb_floor[f] = buf[(int)(p->pct * (m - 1))];
    }

    // Short-window per-band stationary floor Ehat[f, b]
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

    // Compute smooth per-band transient gain with broadband anti-flutter gating
    double *Gb = malloc((size_t)F * NBANDS * sizeof(double));
    for (int f = 0; f < F; f++) {
        double bb_post = Ebb[f] / (Ebb_floor[f] + 1e-30);
        double bb_exc = bb_post - p->bb_thresh;
        double g_bb = (bb_exc > 0.0) ? (bb_exc / (bb_exc + 0.50)) : 0.0;
        double bb_act = clamp01((bb_post - 1.25) / 0.55);
        double wh = w_hub[f];

        for (int b = 0; b < NBANDS; b++) {
            double fl_db;
            if (fc[b] < 2400.0) {
                double span = 2400.0 - p->fmin;
                double u = (span > 50.0) ? clamp01((fc[b] - p->fmin) / span) : 1.0;
                fl_db = p->floor_lo * (1.0 - u) + p->floor_mid * u;
            } else {
                double u = clamp01((fc[b] - 2400.0) / 3100.0);
                fl_db = p->floor_mid * (1.0 - u) + p->floor_hi * u;
            }
            double gmin = pow(10.0, (fl_db * wh) / 20.0);

            double post = E[(size_t)f * NBANDS + b] / (Ehat[(size_t)f * NBANDS + b] + 1e-30);
            double num = post - p->alpha;
            double g_band = (num > 0.0) ? (num / (num + 0.50)) : 0.0;

            // Suppress single-band comb-sweep flutter when broadband HF energy is steady
            double g_band_gated = g_band * (0.20 + 0.80 * bb_act);
            if (post > p->alpha * 2.2) g_band_gated = g_band;

            double g_trans = g_band_gated + 0.85 * g_bb * (1.0 - g_band_gated);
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

    // Frequency crossover ramp wf[k] (strictly 1.0 below fmin - 250 Hz)
    double wf_k[N / 2 + 1];
    for (int k = 0; k < K; k++) {
        wf_k[k] = clamp01((k * bw - (p->fmin - 250.0)) / 500.0);
    }

    // Reconstruct smooth per-bin gain & inverse STFT per channel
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
    free(Ebb_floor); free(d20); free(Ebb_10ms); free(Ebb); free(E); free(Eraw); free(P);
    for (int c = 0; c < ch; c++) { free(Xch[c]); free(xch[c]); }
    free(Xch); free(xch);
}

static void print_usage(FILE *out) {
    fprintf(out,
        "Usage: hubsilencer_core [CH [SR [FMIN [ALPHA [FL_LO [FL_MID [FL_HI [PCT [WIN_SEC [BB_THR [R_LO [R_HI [RESID [REM_PATH]]]]]]]]]]]]]]\n"
        "\n"
        "Low-level DSP engine for HubSilencer. Reads interleaved 32-bit float PCM\n"
        "(f32le) from stdin and writes processed f32le PCM to stdout.\n"
        "\n"
        "For normal use on video or audio files, run the 'hubsilencer' wrapper script instead:\n"
        "  hubsilencer --help\n"
        "\n"
        "Positional arguments (with 'crisp' defaults):\n"
        "  CH        Number of interleaved channels, 1..8 (default: 2)\n"
        "  SR        Sample rate in Hz (default: 48000)\n"
        "  FMIN      Crossover frequency in Hz (default: 1100)\n"
        "  ALPHA     Per-band transient ratio threshold (default: 2.20)\n"
        "  FL_LO     Lower-band (1.1-2.4 kHz) suppression floor in dB (default: -10)\n"
        "  FL_MID    Mid-high (2.4-5.5 kHz) suppression floor in dB (default: -18)\n"
        "  FL_HI     High-frequency (>5.5 kHz) suppression floor in dB (default: -25)\n"
        "  PCT       Sliding stationary-floor percentile 0..1 (default: 0.50)\n"
        "  WIN_SEC   Centered stationary-floor window in seconds (default: 0.22)\n"
        "  BB_THR    Broadband transient ratio threshold (default: 1.70)\n"
        "  R_LO      20ms roughness (dB) below which full hub cut applies (default: 1.40)\n"
        "  R_HI      20ms roughness (dB) above which pedaling release applies (default: 2.15)\n"
        "  RESID     0 = cleaned audio on stdout (default), 1 = removed hub audio on stdout\n"
        "  REM_PATH  Optional path to also write removed f32le PCM in the same pass (when RESID=0)\n");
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
    p.fmin       = argc > 3  ? atof(argv[3]) : 1100.0;
    p.alpha      = argc > 4  ? atof(argv[4]) : 2.20;
    p.floor_lo   = argc > 5  ? atof(argv[5]) : -10.0;
    p.floor_mid  = argc > 6  ? atof(argv[6]) : -18.0;
    p.floor_hi   = argc > 7  ? atof(argv[7]) : -25.0;
    p.pct        = argc > 8  ? atof(argv[8]) : 0.50;
    p.win_sec    = argc > 9  ? atof(argv[9]) : 0.22;
    p.bb_thresh  = argc > 10 ? atof(argv[10]) : 1.70;
    p.rough_lo   = argc > 11 ? atof(argv[11]) : 1.40;
    p.rough_hi   = argc > 12 ? atof(argv[12]) : 2.15;
    p.resid_mode = argc > 13 ? atoi(argv[13]) : 0;
    const char *removed_path = (argc > 14 && argv[14][0] != '\0') ? argv[14] : NULL;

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
