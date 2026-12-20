import sys, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.animation import FuncAnimation, FFMpegWriter, PillowWriter
import medcoupling as mc

med, out = sys.argv[1], sys.argv[2]
SCALE = 1.0          # displacement magnification
MAXFRAMES = 120

mname = mc.GetMeshNames(med)[0]
um = mc.ReadUMeshFromFile(med, mname, 0)            # highest-dimension cells only (QUAD8)
xy = um.getCoords().toNumPyArray()[:, :2]           # x = r, y = z (axisymmetric quarter)
conn = um.getNodalConnectivity().toNumPyArray()
idx = um.getNodalConnectivityIndex().toNumPyArray()
#quads = np.array([conn[idx[i]+1:idx[i]+5] for i in range(um.getNumberOfCells())])  # corner nodes
#tris = np.vstack([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
quads8 = np.array([conn[idx[i]+1:idx[i]+9] for i in range(um.getNumberOfCells())])
tris = np.vstack([
    quads8[:, [0, 4, 7]], quads8[:, [4, 1, 5]],
    quads8[:, [5, 2, 6]], quads8[:, [6, 3, 7]],
    quads8[:, [4, 5, 6]], quads8[:, [4, 6, 7]],
])
N = len(xy)

names = mc.GetNodeFieldNamesOnMesh(med, mname)
print("node fields:", names)
f_dep = next(n for n in names if n.endswith("DEPL"))
f_var = next(n for n in names if n.endswith("VARI_NOEU"))

def read(name):
    out_ = {}
    for it, order, t in mc.GetAllFieldIterations(med, name):
        a = mc.ReadField(mc.ON_NODES, med, mname, 0, name, it, order).getArray().toNumPyArray()
        out_[(it, order)] = (t, a)
    return out_

dep, var = read(f_dep), read(f_var)
keys = sorted(set(dep) & set(var), key=lambda k: dep[k][0])
if not keys:
    sys.exit("no common (iteration, order) between DEPL and VARI_NOEU")

t = np.array([dep[k][0] for k in keys])
U = np.array([dep[k][1][:, :2] for k in keys])                   # (n, N, 2)
V = np.array([var[k][1] for k in keys])                          # (n, N, ncomp)
p = V[:, :, 0]                                                   # V1: cumulative plastic strain
f = V[:, :, 1] if V.shape[2] > 1 else None                       # V2: porosity (Rousselier)
print(f"{len(keys)} steps, t = {t[0]:g} .. {t[-1]:g}, p_max = {p.max():.3g}"
      + (f", f_max = {f.max():.3g}" if f is not None else ""))

signs = [(1, 1), (-1, 1), (1, -1), (-1, -1)]                     # quarter -> full section
tri_all = np.vstack([tris + k*N for k in range(4)])

def coords(k):
    d = xy + SCALE*U[k]
    return np.vstack([d*[sx, sy] for sx, sy in signs])

fields = [("Cumulative plastic strain p [-]", p, "viridis")]
if f is not None:
    fields.append(("Porosity f [-]", f, "magma"))

xmax = max(np.abs(coords(len(keys)-1)[:, 0]).max(), np.abs(xy[:, 0]).max())
ymax = max(np.abs(coords(len(keys)-1)[:, 1]).max(), np.abs(xy[:, 1]).max())
frames = np.unique(np.linspace(0, len(keys)-1, min(MAXFRAMES, len(keys))).astype(int))

fig, axs = plt.subplots(1, len(fields), figsize=(4.5*len(fields), 9), squeeze=False)
axs = axs[0]
norms = [plt.Normalize(0, max(v.max(), 1e-12)) for _, v, _ in fields]
for a, (title, v, cm), nm in zip(axs, fields, norms):
    fig.colorbar(plt.cm.ScalarMappable(norm=nm, cmap=cm), ax=a, shrink=0.6, label=title)

def draw(i):
    k = frames[i]
    c = coords(k)
    tri = mtri.Triangulation(c[:, 0], c[:, 1], tri_all)
    for a, (title, v, cm), nm in zip(axs, fields, norms):
        a.clear()
        a.tripcolor(tri, np.tile(v[k], 4), cmap=cm, norm=nm, shading="gouraud")
        a.set_title(f"{title}\nt = {t[k]:.5g}", fontsize=9)
        a.set_aspect("equal"); a.set_xlim(-1.1*xmax, 1.1*xmax); a.set_ylim(-1.05*ymax, 1.05*ymax)

anim = FuncAnimation(fig, draw, frames=len(frames))
if FFMpegWriter.isAvailable():
    anim.save(f"{out}/anim.mp4", dpi=110, writer=FFMpegWriter(
        fps=15, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-crf", "20"]))
    print("wrote", f"{out}/anim.mp4")
else:
    print("ffmpeg not found, no MP4")
anim.save(f"{out}/anim.gif", dpi=80, writer=PillowWriter(fps=15))
draw(len(frames) - 1)
fig.savefig(f"{out}/last_frame.png", dpi=150)
