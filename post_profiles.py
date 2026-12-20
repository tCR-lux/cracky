import sys, numpy as np
import MEDLoader as ml
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

med, out = sys.argv[1:3]
r0, tol = 5.0, 1e-6
mesh = ml.GetMeshNames(med)[0]
xy = ml.ReadUMeshFromFile(med, mesh, 0).getCoords().toNumPyArray()[:, :2]
vname = next(n for n in ml.GetAllFieldNames(med) if "VARI_NOEU" in n)
avail = ml.GetFieldIterations(ml.ON_NODES, med, mesh, vname)      # [(it, order), ...]
by_order = {o: i for i, o in avail}

orders = [int(a) for a in sys.argv[3:]] or sorted(by_order)[-2:]
missing = [o for o in orders if o not in by_order]
if missing:
    sys.exit(f"orders {missing} not in file; available: {sorted(by_order)[-6:]}")

def get(order):
    f = ml.ReadFieldNode(med, mesh, 0, vname, by_order[order], order)
    a = f.getArray().toNumPyArray()
    return a[:, 0], a[:, 1], f.getTime()[2]

data = {o: get(o) for o in orders}
ref = orders[-1]
p, f, t = data[ref]

axis = np.abs(xy[:, 0]) < tol
surf = (np.abs(xy[:, 0] - r0) < tol) & (xy[:, 1] <= 30 + tol)
lines = (("axis", axis), ("surface r=5", surf))

fig, ax = plt.subplots(2, 2, figsize=(11, 8))
for o, (po, fo, to) in data.items():
    for k, (lab, m) in enumerate(lines):
        s = np.argsort(xy[m, 1])
        ax[0, k].plot(xy[m, 1][s], po[m][s], marker=".", ms=3, label=f"order {o}, t={to:.6f}")
        ax[1, k].plot(xy[m, 1][s], fo[m][s], marker=".", ms=3, label=f"order {o}")
for k, (lab, _) in enumerate(lines):
    ax[0, k].set(title=f"p along {lab}", xlabel="y [mm]", ylabel="p [-]")
    ax[1, k].set(title=f"f along {lab}", xlabel="y [mm]", ylabel="f [-]")
for a in ax.ravel():
    a.legend(fontsize=7); a.grid()
fig.tight_layout(); fig.savefig(f"{out}/profiles.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(10, 7))
for a, v, lab in ((ax[0], p, "p"), (ax[1], f, "f")):
    sc = a.scatter(xy[:, 0], xy[:, 1], c=v, s=6, cmap="viridis")
    a.set_aspect("equal"); a.set_title(f"{lab}, order {ref}, t={t:.6f}")
    a.set(xlabel="r [mm]", ylabel="y [mm]"); fig.colorbar(sc, ax=a, shrink=0.6)
fig.tight_layout(); fig.savefig(f"{out}/profiles_map.png", dpi=150); plt.close(fig)

def top(label, v, n=8):
    print(label)
    for j in np.argsort(np.abs(v))[::-1][:n]:
        print(f"  node {j}: r={xy[j,0]:.3f} y={xy[j,1]:.3f} value={v[j]:.3e}")

if len(orders) > 1:
    p0, f0, _ = data[orders[-2]]
    top(f"largest |dp| between orders {orders[-2]} and {ref}", p - p0)
    top(f"largest |df| between orders {orders[-2]} and {ref}", f - f0)
try:
    from scipy.spatial import cKDTree
    d, idx = cKDTree(xy).query(xy, k=6)
    for lab, v in (("p", p), ("f", f)):
        g = np.max(np.abs(v[idx[:, 1:]] - v[:, None]) / np.maximum(d[:, 1:], 1e-12), axis=1)
        top(f"largest local gradient of {lab} (per mm)", g)
except ImportError:
    print("scipy not available: skipping the local-gradient report")
