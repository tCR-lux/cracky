import sys, io, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt


fpath, npath, out = sys.argv[1:4]
d0, Uhalf_L = 10.0, 45.0   # mm; nominal diameter, half specimen length


def read(p):
    lines = [l.strip().lstrip("#").strip() for l in open(p)]
    lines = [l for l in lines if l]
    if not lines:
        sys.exit(f"{p} is empty: the solve did not write results")
    hdr = next((i for i, l in enumerate(lines) if l.split()[0] == "INST"), None)
    if hdr is None:
        sys.exit(f"no INST header found in {p}")
    return pd.read_csv(io.StringIO("\n".join(lines[hdr:])), sep=r"\s+")


def clean(df):
    """Sorted, one row per instant (restarts may repeat the boundary step)."""
    df = df.copy()
    df["INST"] = df["INST"].round(12)
    return df.sort_values("INST").drop_duplicates("INST", keep="last")


F = clean(read(fpath))
D = read(npath)

# outer-surface neck node: largest initial radius (and y = 0 if COOR_Y exists)
xmax = D["COOR_X"].max()
outer = D[np.isclose(D["COOR_X"], xmax, atol=1e-6)]
if "COOR_Y" in outer.columns and outer["COOR_Y"].nunique() > 1:
    outer = outer[np.isclose(outer["COOR_Y"].abs(), outer["COOR_Y"].abs().min())]
outer = clean(outer)

M = F[["INST", "DY"]].merge(outer[["INST", "COOR_X", "DX"]], on="INST", how="inner")
if len(M) != len(F) or len(M) != len(outer):
    print(f"warning: {len(F)} force rows, {len(outer)} neck rows, {len(M)} matched instants")
if M.empty:
    sys.exit("no common instants between force and neck tables")

inst = M["INST"].to_numpy()
F_N = M["DY"].to_numpy() * 2 * np.pi          # N per radian -> N
S0 = np.pi * d0**2 / 4
U = np.interp(inst, [0.0, 0.2, 0.3, 1.0], [0.0, 3.0, 3.75, 15.0])
r = (M["COOR_X"] + M["DX"]).to_numpy()        # current neck radius

eng = pd.DataFrame({
    "inst": inst,
    "U_mm": U,
    "eps_eng": U / Uhalf_L,
    "sig_eng_MPa": np.abs(F_N) / S0,
    "Z_pct": 100 * (1 - (r / (d0 / 2))**2),   # relative to the nominal diameter
    "sig_true_MPa": np.abs(F_N) / (np.pi * r**2),
}).reset_index(drop=True)

eng.to_csv(f"{out}/curves.csv", index=False)


fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].plot(100 * eng.eps_eng, eng.sig_eng_MPa, label="engineering")
ax[0].plot(100 * eng.eps_eng, eng.sig_true_MPa, "--", label="true (neck section)")
ax[0].set(xlabel="nominal strain [%]", ylabel="stress [MPa]"); ax[0].legend(); ax[0].grid()
ax[1].plot(eng.U_mm, eng.Z_pct); ax[1].set(xlabel="U [mm]", ylabel="Z [%]"); ax[1].grid()
fig.tight_layout(); fig.savefig(f"{out}/curves.png", dpi=150)
print(f"Rm = {eng.sig_eng_MPa.max():.0f} MPa, Z_final = {eng.Z_pct.iloc[-1]:.1f} %")


# material law and Considere check
import material
E = material.E
ep, idx = np.unique(np.asarray(material.eps_p), return_index=True)
sg = np.asarray(material.sig_p)[idx]
slope = np.gradient(sg, ep)
unstable = np.where(slope < sg)[0]
ep_cons = ep[unstable[0]] if len(unstable) else None

eps_true = np.log1p(eng.eps_eng.to_numpy())
ep_sim = np.clip(eps_true - eng.sig_true_MPa.to_numpy() / E, 0, None)

fig2, bx = plt.subplots(1, 2, figsize=(10, 4))
bx[0].plot(material.eps_p0, material.sig_p0, "o", label="input points")
bx[0].plot(ep, sg, "-", label="interpolated (PCHIP)")
bx[0].plot(ep_sim, eng.sig_true_MPa, "--", label="simulation (approx.)")
if ep_cons is not None:
    bx[0].axvline(ep_cons, color="r", ls=":", label=f"Considère ≈ {ep_cons:.2f}")
bx[0].set(xlabel="plastic strain [-]", ylabel="true stress [MPa]")
bx[0].legend(); bx[0].grid()

bx[1].semilogx(ep[1:], slope[1:], "-", label="dσ/dε_p")
bx[1].semilogx(ep[1:], sg[1:], "--", label="σ")
bx[1].set(xlabel="plastic strain [-]", ylabel="MPa")
bx[1].legend(); bx[1].grid()
fig2.tight_layout(); fig2.savefig(f"{out}/material_at_post.png", dpi=150)


# engineering stress (proportional to force) vs time and vs U
t = eng["inst"].to_numpy()
S = eng["sig_eng_MPa"].to_numpy()
U = eng["U_mm"].to_numpy()
assert len(S) == len(U) == len(t), (S.shape, U.shape, t.shape)
i_max = int(np.argmax(S))

fig3, cx = plt.subplots(1, 2, figsize=(10, 4))
cx[0].plot(t, S, "-")
cx[0].plot(t[i_max], S[i_max], "ro",
           label=f"max = {S[i_max]:.0f} MPa at t = {t[i_max]:.4f}")
cx[0].axvline(t[-1], color="k", ls=":", label=f"last step t = {t[-1]:.4f}")
cx[0].set(xlabel="time (pseudo)", ylabel="engineering stress [MPa]")
cx[0].legend(); cx[0].grid()

Ug = np.arange(max(U.min(), 0.5), U.max(), 0.02)
dS = np.gradient(np.interp(Ug, U, S), Ug)
cx[1].plot(Ug, dS, "-")
cx[1].axhline(0, color="k", lw=0.8)
cx[1].set(xlabel="U [mm]", ylabel="d(sig_eng)/dU [MPa/mm]")
fig3.tight_layout(); fig3.savefig(f"{out}/force_vs_time.png", dpi=150)
