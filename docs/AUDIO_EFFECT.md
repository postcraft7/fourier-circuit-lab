# Audio effect demo: original synth loop and radio band-pass

English · [日本語](AUDIO_EFFECT.ja.md)

[Listen to the A/B clip (MP3)](media/fourier-radio-ab.mp3): 8 seconds of original
audio, 0.6 seconds of silence, then 8 seconds with the effect. The source is an
original synthetic melody with bass and percussion. The two halves use the same
gain without normalization or an added distortion effect.

The effect applies a smoothly tapered band-pass filter to 2,048-point Hann-windowed
frames (512-sample hop) at 48 kHz. It removes frequencies below 200 Hz and above
3,200 Hz, leaving the 380–2,350 Hz band unchanged. The harmonics in the retained
band give the processed loop a small-speaker sound. Both paths use the same gain
curve, the same ordinary inverse FFT, and weighted overlap-add. Only the forward
FFT differs: ordinary radix-2 versus a hybrid using the paper-derived 8-point
Newton kernel.

## Measured on Apple M4 Pro

One thread, Rust 1.100.0 standard release, 21 alternating trials per path.
One trial processes the entire 8-second clip (753 frames), including windowing, the
forward transform, the filter, inverse transform, and overlap-add. Audio synthesis,
plan setup and encoding/file I/O are excluded.

| | Ordinary radix-2 | 8-point Newton hybrid |
|---|---:|---:|
| Whole clip, median | 15.260 ms | 22.334 ms |
| Q1–Q3 | 15.147–15.363 ms | 22.137–22.406 ms |
| Processing buffers, including input and output | 6,230,016 B | +640 B |

Buffers are explicitly accounted allocations and kernel work arrays, not process
RSS. The 640 B comprises 384 B of Newton coefficients and 256 B of leaf scratch.
The benchmark also retains a 3,072,000-byte reference waveform for validation
during measurement. That copy is excluded from the processing-buffer figure
above. [Reference lifetime and buffer accounting](../examples/audio_stft/effect_demo.rs)
The maximum absolute floating-point output difference was 4.44e-16, and all
384,000 PCM16 samples matched. A bypass reproduced the input including the edges
to 3.33e-16 maximum absolute difference. The 750 Hz probe was unchanged to within
0.1 dB and both 94 Hz and 6,100 Hz probes were attenuated by more than 35 dB.
[Raw timings and numerical checks](../results/raw/audio-effect.json)

The audible difference is **dry vs. filtered**, not one FFT vs. the other.
The hybrid took 1.46 times as long for the same processing in this benchmark.
It is not an implementation of the paper's general fast DFT.

## Reproduce

From the repository root with Cargo and no third-party crates:

```sh
cargo run --locked --offline --release --example audio_stft -- --effect-demo target/audio-effect
cargo test --locked --offline --release --example audio_stft
```

This writes `original.wav`, `radio-effect.wav`, `original-then-radio.wav`
and `benchmark.json`. MP3 encoding for listening is separate from the benchmark:

```sh
ffmpeg -i target/audio-effect/original-then-radio.wav -c:a libmp3lame -b:a 160k target/audio-effect/fourier-radio-ab.mp3
```
