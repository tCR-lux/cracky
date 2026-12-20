#!/usr/bin/env python3
"""
Sonification of element rupture: monopole pink-noise bursts around fc.
usage: post_sound.py fields.npz outdir [--pcrit 0.8] [--dur 8] [--fc 1000] [--seed 0]

!!! This is a sonification, not physical acoustics.
Real acoustic emission from cracking is ultrasonic, roughly 100 kHz to 1 MHz.
The 1 kHz burst is an audible stand-in. !!!

How it works
- Input: reads fields.npz (like extract_med.py already writes),
- Rupture criterion: the thermo variant has no damage law, so an element ruptures when its cumulative plastic strain p
  first crosses --pcrit (default 0.8).
  The rupture time is interpolated between the two time steps either side of the crossing.
  With the Rousselier variant, point it at the porosity component instead, with a threshold of about 0.1 to 0.2.
- Monopoles:
    - Each ruptured element is a point source at its centroid.
    - Its level scales with the square root of its ring volume, with 1/r spreading.
    - Two virtual microphones (left and right) sit at ±120 mm along the specimen.
      Each has its own propagation delay at 343 m/s, so the rupture front moves across the stereo field.
- Burst: each burst is 1/f (pink) noise, band-passed over one octave around 1 kHz.
  It has an exponential decay of 4 to 12 ms.
- Temperature link: I read your request as "scale by temperature relative to the hottest rupture".
    - θ is the element's temperature at rupture, normalised against the hottest rupture.
    - A hotter rupture is louder, rings longer, and is pitched up to one octave above 1 kHz (--octaves).
    - All ruptures therefore sit at 1 kHz or above, with the hottest at 2 kHz.
- Time mapping: the whole rupture phase is stretched to --dur seconds (default 8). Real rupture takes milliseconds,
  so the audio is slowed by a large factor.
- Outputs: crack.wav and crack_timeline.png.
  The plot shows rupture position against audio time, coloured by temperature, next to a spectrogram.

Layers
- Burst: the pink-noise monopole burst around 1 kHz from before. Its pitch and level follow the temperature at rupture.
- Thud: each rupture gets a short low sine at 70 to 160 Hz with a falling pitch sweep.
  Bigger elements give lower, stronger thuds.
- Ringing: the ruptures excite three damped resonances at 780, 1930 and 3410 Hz,
  with decay times of 0.35, 0.22 and 0.14 s. These are artistic choices.
  Notes: The real modes of a 90 mm steel bar are ultrasonic, so the audible ones are a stand-in.
- Thermal ticks:
    - Short filtered-noise ticks between 2.5 and 7 kHz fire at random, at a rate proportional to the total heating power
      (positive ΔT times element volume).
    - Each tick comes from an element chosen in proportion to its own heating.
      They get louder as that element gets hotter.
    - The default maximum is 120 ticks per second (--tick-rate). The synthetic test produced 941 ticks.
"""
import argparse, numpy as np
from scipy.io import wavfile
from scipy.signal import butter, sosfilt

ap = argparse.ArgumentParser()
ap.add_argument("npz"); ap.add_argument("out")
ap.add_argument("--pcrit", type=float, default=0.8, help="rupture: cumulative plastic strain")
ap.add_argument("--dur", type=float, default=8.0, help="audio seconds for the whole rupture phase")
ap.add_argument("--fc", type=float, default=1000.0)
ap.add_argument("--octaves", type=float, default=1.0, help="pitch shift of hottest rupture")
ap.add_argument("--pre", type=float, default=4.0, help="audio seconds for the heating phase before first rupture")
ap.add_argument("--tick-rate", type=float, default=120.0, help="max thermal ticks per audio second")
ap.add_argument("--no-thud", action="store_true"); ap.add_argument("--no-ring", action="store_true")
ap.add_argument("--no-ticks", action="store_true")
ap.add_argument("--fs", type=int, default=44100)
ap.add_argument("--seed", type=int, default=0)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
fs, C_AIR = a.fs, 343.0

d = np.load(a.npz); xy, quads, t, T, P = d["xy"], d["quads"], d["t"], d["T"], d["P"]
Pe, Te = P[:, quads].mean(2), T[:, quads].mean(2)          # (nt, ne) element values
x, y = xy[quads, 0], xy[quads, 1]                           # r, z of the 4 corners
area = 0.5*np.abs(np.sum(x*np.roll(y, -1, 1) - np.roll(x, -1, 1)*y, axis=1))
rc, zc = x.mean(1), y.mean(1)
vol = area*2*np.pi*rc                                       # ring volume [mm3] (axisymmetric)

# --- rupture time per element: first crossing of pcrit, linear interpolation
hit = Pe >= a.pcrit
ok = hit.any(0)
k = hit.argmax(0)[ok]; ie = np.where(ok)[0]
k0 = np.maximum(k-1, 0)
p0, p1 = Pe[k0, ie], Pe[k, ie]
w = np.where(p1 > p0, (a.pcrit-p0)/(p1-p0+1e-30), 1.0)
t_r = t[k0] + w*(t[k]-t[k0])
T_r = Te[k0, ie] + w*(Te[k, ie]-Te[k0, ie])                  # temperature at rupture
print(f"{ok.sum()}/{Pe.shape[1]} elements rupture (pcrit={a.pcrit})")
if ok.sum() == 0: raise SystemExit("no rupture: lower --pcrit")

theta = (T_r - T[0].min())/max(T_r.max() - T[0].min(), 1e-9)  # 0..1, 1 = hottest at rupture
print(f"T at rupture: mean {T_r.mean():.1f}, max {T_r.max():.1f}")

# --- audio time axis: heating phase -> --pre s, rupture phase -> --dur s (slow motion)
t0, span = t_r.min(), max(t_r.max()-t_r.min(), 1e-9)
def to_audio(tt_):
    tt_ = np.asarray(tt_, float)
    return 0.3 + np.where(tt_ < t0, a.pre*tt_/max(t0, 1e-9), a.pre + (tt_-t0)/span*a.dur)
t_a = to_audio(t_r)
N = int((0.3 + a.pre + a.dur + 2.5)*fs)

# --- pink noise (1/f power) by FFT shaping, then 1-octave band-pass at fc*2^(theta*octaves)
L = int(0.08*fs)
def pink(n):
    X = np.fft.rfft(rng.standard_normal(n)); f = np.fft.rfftfreq(n, 1/fs); f[0] = f[1]
    s = np.fft.irfft(X/np.sqrt(f), n); return s/np.std(s)
NB = 8
fcs = a.fc*2**(np.linspace(0, 1, NB)*a.octaves)
pool = []
for f0 in fcs:
    sos = butter(4, [f0/2**0.5, min(f0*2**0.5, 0.45*fs)], "bandpass", fs=fs, output="sos")
    pool.append([sosfilt(sos, pink(L)) for _ in range(16)])
tt = np.arange(L)/fs

# --- monopoles: p ~ A/(4 pi r) * s(t - r/c); two microphones L/R
mics = np.array([[250., -120.], [250., 120.]])                # (r, z) in mm, off the specimen
out = np.zeros((N, 2))
amp0 = np.sqrt(vol[ie]); amp0 /= amp0.max()
for j, e in enumerate(ie):
    b = min(int(round(theta[j]*(NB-1))), NB-1)
    s = pool[b][rng.integers(16)]
    tau = rng.uniform(0.004, 0.012)*(1+1.5*theta[j])          # hot rupture rings longer
    s = s*np.exp(-tt/tau)*(0.4+0.6*theta[j])                  # and louder
    for m in range(2):
        r = np.hypot(rc[e]-mics[m, 0], zc[e]-mics[m, 1])      # mm
        i0 = int((t_a[j] + (r*1e-3)/C_AIR)*fs)
        g = amp0[j]*(100.0/r)                                 # 1/r spreading, ref 100 mm
        n = min(L, N-i0)
        if n > 0: out[i0:i0+n, m] += g*s[:n]
# --- layer 2: low "thud" (body of the break), pitch falls with element size
if not a.no_thud:
    Lt = int(0.08*fs); tl = np.arange(Lt)/fs
    for j, e in enumerate(ie):
        f = 70 + 90*(1-amp0[j]); body = np.sin(2*np.pi*f*tl*(1+0.3*np.exp(-tl/0.01)))*np.exp(-tl/0.02)
        i0 = int(t_a[j]*fs); n = min(Lt, N-i0)
        if n > 0: out[i0:i0+n, :] += 0.5*amp0[j]*body[:n, None]

# --- layer 3: specimen ringing (artistic audible modes; real modes of a 90 mm bar are ultrasonic)
if not a.no_ring:
    from scipy.signal import lfilter
    imp = np.zeros(N); np.add.at(imp, (t_a*fs).astype(int), amp0*(0.3+0.7*theta))
    ring = np.zeros(N)
    for f0, T60, g in [(780, 0.35, 1.0), (1930, 0.22, 0.6), (3410, 0.14, 0.35)]:
        r_ = 10**(-3/(T60*fs)); w_ = 2*np.pi*f0/fs
        ring += g*lfilter([np.sin(w_)], [1, -2*r_*np.cos(w_), r_*r_], imp)
    out += 0.35*ring[:, None]/max(np.abs(ring).max(), 1e-9)*np.abs(out).max()

# --- layer 4: thermal ticks, Poisson rate ~ total heating power (sum of positive dT x volume)
if not a.no_ticks:
    sos_t = butter(4, [2500, min(7000, 0.45*fs)], "bandpass", fs=fs, output="sos")
    Ltk = int(0.004*fs); ttk = np.arange(Ltk)/fs
    ticks = [sosfilt(sos_t, rng.standard_normal(Ltk))*np.exp(-ttk/0.0008) for _ in range(32)]
    dT = np.clip(np.diff(Te, axis=0), 0, None)*vol[None]          # (nt-1, ne)
    heat = dT.sum(1)/np.diff(t); heat /= max(heat.max(), 1e-12)
    Tn = (Te - T[0].min())/max(Te.max() - T[0].min(), 1e-9)
    nt_ = 0
    for k_ in range(len(t)-1):
        ta0, ta1 = to_audio(t[k_]), to_audio(t[k_+1])
        n_ev = rng.poisson(a.tick_rate*heat[k_]*(ta1-ta0))
        if n_ev == 0 or dT[k_].sum() == 0: continue
        els = rng.choice(len(vol), n_ev, p=dT[k_]/dT[k_].sum())
        for e in els:
            i0 = int(rng.uniform(ta0, ta1)*fs); n = min(Ltk, N-i0)
            m = rng.integers(2); g = (0.04+0.08*Tn[k_+1, e])*(0.5+rng.random())
            r = np.hypot(rc[e]-mics[:, 0], zc[e]-mics[:, 1])
            if n > 0: out[i0:i0+n, :] += (g*100/r)[None, :]*ticks[rng.integers(32)][:n, None]; nt_ += 1
    print(f"{nt_} thermal ticks")

out /= np.abs(out).max()*1.05
wavfile.write(f"{a.out}/crack.wav", fs, (out*32767).astype(np.int16))

# --- diagnostic plot: rupture timeline coloured by temperature
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
sc = ax[0].scatter(t_a, zc[ie], c=T_r, s=6, cmap="inferno"); fig.colorbar(sc, ax=ax[0], label="T at rupture [C]")
ax[0].set(xlabel="audio time [s]", ylabel="z [mm]")
ax[1].specgram(out[:, 0]+1e-9, NFFT=1024, Fs=fs, noverlap=512, cmap="magma"); ax[1].set_ylim(0, 6000)
ax[1].set(xlabel="audio time [s]", ylabel="Hz")
fig.tight_layout(); fig.savefig(f"{a.out}/crack_timeline.png", dpi=130)
