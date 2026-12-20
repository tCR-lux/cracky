import sys, numpy as np
import medcoupling as mc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

fn, out = sys.argv[1], sys.argv[2]
mesh = mc.GetMeshNames(fn)[0]
fname = next(n for n in mc.GetAllFieldNames(fn) if "VARI_ELGA" in n)
its = mc.GetAllFieldIterations(fn, fname); print("stored:", its)
it, order = its[-1][:2]
f = mc.ReadFieldGauss(fn, mesh, 0, fname, it, order)

arr = f.getArray().toNumPyArray()
print("components:", list(f.getArray().getInfoOnComponents()))
xyz = f.getLocalizationOfDiscr().toNumPyArray()
nc = f.getMesh().getNumberOfCells()
ngp = arr.shape[0] // nc
assert ngp * nc == arr.shape[0], (arr.shape, nc)

P = arr[:, 0].reshape(nc, ngp)          # V1 = p
R = xyz[:, 0].reshape(nc, ngp)
Y = xyz[:, 1].reshape(nc, ngp)
cm, rc, yc = P.mean(1), R.mean(1), Y.mean(1)
print(f"{nc} cells, {ngp} Gauss points per cell, spread in cell: max {np.ptp(P,1).max():.3g}")

r0 = 0.5
col = np.abs(rc - r0) < 0.1
o = np.argsort(yc[col])
yc_c, cm_c = yc[col][o], cm[col][o]
sel = (yc_c < 6)
d2 = np.diff(cm_c[sel], 2)
print("cell-mean 2nd difference: std", d2.std(), " sign alternation",
      np.mean(np.sign(d2[1:]) != np.sign(d2[:-1])))

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].scatter(Y[col].ravel(), P[col].ravel(), s=6, label="Gauss points")
ax[0].plot(yc_c, cm_c, "r.-", label="cell mean")
ax[0].set(xlim=(0, 6), xlabel="y [mm]", ylabel="p", title=f"column r≈{r0} mm"); ax[0].legend()
m = (R < 2.0) & (Y < 3.0)
sc = ax[1].scatter(R[m], Y[m], c=P[m], s=8); fig.colorbar(sc, ax=ax[1])
ax[1].set(xlabel="r [mm]", ylabel="y [mm]", title="p at Gauss points")
fig.tight_layout(); fig.savefig(f"{out}/gauss_check.png", dpi=150)
