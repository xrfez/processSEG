"""Generate the synthetic reference answers used by tyardstick."""

import json
from pathlib import Path

import numpy as np
from scipy import linalg, signal


def fft_bandpass(trace, fs, corners):
    # docs/api.md: remove the least-squares line, zero-pad, then apply the cos² ramps.
    # A long FFT independently approximates the zero-padded linear convolution.
    nfft = 16_384
    f1, f2, f3, f4 = corners
    hz = np.fft.rfftfreq(nfft, 1 / fs)
    rising = np.sin(np.pi / 2 * np.clip((hz - f1) / (f2 - f1), 0, 1)) ** 2
    falling = np.sin(np.pi / 2 * np.clip((f4 - hz) / (f4 - f3), 0, 1)) ** 2
    sample = np.arange(trace.size) - (trace.size - 1) / 2
    slope = np.sum(sample * trace) / np.sum(sample ** 2)
    centered = trace - np.mean(trace) - slope * sample
    return np.fft.irfft(np.fft.rfft(centered, nfft) * rising * falling, nfft)[:trace.size]


def butterworth(trace, fs, low_hz, high_hz):
    # 24 and 36 effective dB/octave give 2 and 3 poles in each pass.
    low_cut = signal.butter(2, low_hz, btype="highpass", fs=fs, output="sos")
    high_cut = signal.butter(3, high_hz, btype="lowpass", fs=fs, output="sos")
    sos = np.vstack((low_cut, high_cut))
    # Leave at least this many samples for the slowest pole's transient to decay.
    pole_radius = np.max(np.abs(signal.sos2zpk(sos)[1]))
    margin = int(np.ceil(np.log(1e-8) / np.log(pole_radius)))
    return signal.sosfiltfilt(sos, trace), margin


def predictive_deconvolution(trace, gap, taps, prewhiten_percent):
    # docs/guide/deconvolution.md: design from the whole trace, using only live pairs.
    ac = signal.correlate(trace, trace, method="direct")[trace.size - 1:]
    column = ac[:taps].copy()
    column[0] += ac[0] * prewhiten_percent / 100
    predictor = linalg.solve_toeplitz(column, ac[gap:gap + taps])
    prediction = np.convolve(trace, np.pad(predictor, (gap, 0)))[:trace.size]
    return trace - prediction


def rms_agc(trace, half_window, target, epsilon):
    # docs/api.md and docs/guide/gain.md: centered RMS, clipped to the live trace.
    floor = epsilon * np.sqrt(np.mean(trace ** 2))
    level = np.array([
        np.sqrt(np.mean(trace[max(0, i - half_window):i + half_window + 1] ** 2))
        for i in range(trace.size)
    ])
    return target * trace / (level + floor)


def make_case(dt_ms, rng):
    n = 512
    fs = 1000 / dt_ms
    t = np.arange(65) / fs
    pilot = np.hanning(t.size) * signal.chirp(t, 0.04 * fs, t[-1], 0.23 * fs)
    trace = rng.normal(0, 0.04, n)
    for start, amplitude in ((154, 1.0), (332, -0.65)):
        trace[start:start + pilot.size] += amplitude * pilot

    corners = [f * fs for f in (0.04, 0.10, 0.21, 0.32)]
    low_hz, high_hz = 0.06 * fs, 0.22 * fs
    butter, butter_margin = butterworth(trace, fs, low_hz, high_hz)
    gap, taps, prewhiten_percent = 12, 18, 0.1
    half_window, target, epsilon = 51, 1.2, 0.05
    # Default listen time drops the final fully overlapping lag as well as partial overlaps.
    correlation = signal.correlate(trace, pilot, mode="valid", method="direct")[:-1]
    correlation /= np.dot(pilot, pilot)
    return {
        "dtMs": dt_ms, "trace": trace.tolist(), "pilot": pilot.tolist(),
        "corners": corners, "lowHz": low_hz, "highHz": high_hz,
        "butterMargin": butter_margin,
        "gapMs": gap * dt_ms, "lengthMs": taps * dt_ms,
        "prewhitenPercent": prewhiten_percent,
        "windowMs": 2 * half_window * dt_ms, "target": target, "epsilon": epsilon,
        "fft": fft_bandpass(trace, fs, corners).tolist(), "butter": butter.tolist(),
        "decon": predictive_deconvolution(trace, gap, taps, prewhiten_percent).tolist(),
        "correlate": correlation.tolist(),
        "agc": rms_agc(trace, half_window, target, epsilon).tolist(),
    }


def main():
    rng = np.random.default_rng(91027)
    cases = [make_case(dt_ms, rng) for dt_ms in (2.0, 1.0)]
    output = Path(__file__).with_name("answers.json")
    output.write_text(json.dumps(cases, allow_nan=False, separators=(",", ":")) + "\n",
                      encoding="ascii", newline="\n")


if __name__ == "__main__":
    main()
