# The quarter model
# y (axial)
# yh=45  A4 ●━━━━━━━━━━━━━━━━━━━━━━━● O4          ← h[4]  group "haut" (displacement imposed)
#        ┃                           ┃
#        ┃        BLOCK 3            ┃            o34 : straight wall at x = rh = 8
#        ┃        head               ┃
#        ┃   ND axial × NR radial    ┃
# yt=36.2 A3 ●━━━━━━━━━━━━━━━━━━━━━━● O3          ← h[3]
#        ┃                       ╭──╯
#        ┃        BLOCK 2        │                 arc : circular arc O2→O3,
#        ┃        fillet         │                       centre c = (r0+R, Lh), radius R = 8
#        ┃   NC axial × NR radial│
# Lh=30  A2 ●━━━━━━━━━━━━━━━━━━●─╯ O2    ● c       ← h[2]
#        ┃                     ╱                    (c is at x = 13, off the sketch)
#        ┃        BLOCK 1     ╱                     o12 : tapered wall  O1→O2
#        ┃        gauge      ╱                      (radius r1 → r0)
#        ┃   NB axial × NR radial  (ratio PB)
# y1=6   A1 ●━━━━━━━━━━━━━━●  O1                    ← h[1]
#        ┃                 ╱                        o01 : tapered wall  O0→O1
#        ┃        BLOCK 0 ╱
#        ┃        base   ╱                          lb : bottom edge A0→O0
#        ┃   NA axial × NR radial                         group "bas" (y = 0, symmetry plane)
# y=0    A0 ●━━━━━━━━━━●  O0  at x = r0 − imp = 4.975
#        ┃
#       axis x = 0 (group "axe" = a[0] … a[3])
#        x = 0       x ≈ 5            x = 8
# 
# With PB = 1.0 all gauge elements have the same length (24 mm / 60 = 0.4 mm).
# With PB = 1.08 each element is 8% longer than the one before it, so the mesh is fine at one end and coarse at the other.
# The direction follows the curve direction, from A1 toward A2.
#
# | Name | Meaning                                                 | Value     |
# | ---- | ------------------------------------------------------- | --------- |
# | r0   | Nominal gauge radius                                    | 5 mm      |
# | imp  | Radius deficit at y = 0 (imperfection to create damage) | 0.025 mm  |
# | r1   | Radius at y = y1, on the taper: r0 − imp × (1 − y1/Lh)  | 4.98 mm   |
# | y1   | End of the base block                                   | 6 mm      |
# | Lh   | End of the straight gauge                               | 30 mm     |
# | R    | Fillet radius                                           | 8 mm      |
# | rh   | Head radius                                             | 8 mm      |
# | yt   | Where the fillet meets the head wall                    | 36.245 mm |
# | yh   | Grip face (half-length of the specimen)                 | 45 mm     |
#
import numpy as np
import gmsh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection


gmsh.initialize()
g = gmsh.model.geo
r0, imp, Lh, R, rh, yh, yt, y1 = 5.0, 5*0.025, 30.0, 8.0, 8.0, 45.0, 36.245, 6.0
# Linear taper
# r1 = r0 - imp * (1 - y1 / Lh)

#NR, NA, NB, NC, ND, PB = 25, 30, 60, 12, 8, 1.0                       # CHANGED: NB 25->60, PB 1.08->1.0

NR = 25
NA, NB, NC, ND = 30, 70, 12, 8
PB = 1.01

# aspect-ratio check of the gauge block (axial length / radial size)
w_r = r0 / NR
L = Lh - y1
l_first = L / NB if PB == 1 else L * (PB - 1) / (PB**NB - 1)
l_last = l_first * PB**(NB - 1)
for nm, l in (("first", l_first), ("last", l_last)):
    asp = max(l / w_r, w_r / l)
    print(f"gauge {nm} element: {l:.3f} mm, aspect {asp:.2f}, SICN ~ {2*asp/(1+asp**2):.2f}")  # CHANGED

def rprof(y):
    return r0 - imp * 0.5 * (1 + np.cos(np.pi * y / Lh))

r1 = rprof(y1)

A = [g.addPoint(0, y, 0) for y in (0, y1, Lh, yt, yh)]
O = [g.addPoint(x, y, 0) for x, y in
     ((r0 - imp, 0), (r1, y1), (r0, Lh), (rh, yt), (rh, yh))]
c = g.addPoint(r0 + R, Lh, 0)

lb  = g.addLine(A[0], O[0])
a   = [g.addLine(A[i], A[i+1]) for i in range(4)]
h   = [None] + [g.addLine(A[i], O[i]) for i in range(1, 5)]

pts01 = [O[0]] + [g.addPoint(rprof(y), y, 0) for y in np.linspace(0, y1, 7)[1:-1]] + [O[1]]
pts12 = [O[1]] + [g.addPoint(rprof(y), y, 0) for y in np.linspace(y1, Lh, 13)[1:-1]] + [O[2]]
o01 = g.addSpline(pts01)
o12 = g.addSpline(pts12)

arc = g.addCircleArc(O[2], c, O[3]); o34 = g.addLine(O[3], O[4])

loops = [[lb, o01, -h[1], -a[0]],
         [h[1], o12, -h[2], -a[1]],
         [h[2], arc, -h[3], -a[2]],
         [h[3], o34, -h[4], -a[3]]]
surf = [g.addPlaneSurface([g.addCurveLoop(lp)]) for lp in loops]

tc = g.mesh.setTransfiniteCurve
for cv in (lb, h[1], h[2], h[3], h[4]):
    tc(cv, NR + 1)
tc(a[0], NA + 1); tc(o01, NA + 1)
tc(a[1], NB + 1, "Progression", PB); tc(o12, NB + 1, "Progression", PB)
tc(a[2], NC + 1); tc(arc, NC + 1)
tc(a[3], ND + 1); tc(o34, ND + 1)
for sf in surf:
    g.mesh.setTransfiniteSurface(sf)
    g.mesh.setRecombine(2, sf)
g.synchronize()

groups = {"vol": (2, surf), "bas": (1, [lb]), "axe": (1, a), "haut": (1, [h[4]])}
for name, (dim, ents) in groups.items():
    gmsh.model.addPhysicalGroup(dim, ents, name=name)
gmsh.option.setNumber("Mesh.ElementOrder", 2)
gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
gmsh.option.setNumber("General.Terminal", 1)
gmsh.model.mesh.generate(2)
print("nodes:", len(gmsh.model.mesh.getNodes()[0]))
assert len(gmsh.model.mesh.getNodes()[0]), "meshing produced nothing, see gmsh messages above"
gmsh.write("sample.med")
gmsh.write("sample.msh")

tags, xyz, _ = gmsh.model.mesh.getNodes()
xy = xyz.reshape(-1, 3)[:, :2]
idx = np.zeros(int(tags.max()) + 1, dtype=int); idx[tags.astype(int)] = np.arange(len(tags))

et, etags, enodes = gmsh.model.mesh.getElements(2)
assert et[0] == 16, f"expected QUAD8 (type 16), got {et[0]}"
conn = idx[enodes[0].astype(int).reshape(-1, 8)]
polys = xy[conn[:, [0, 4, 1, 5, 2, 6, 3, 7]]]

q = np.array(gmsh.model.mesh.getElementQualities(etags[0], "minSICN"))

edge_sets = {}
for name in ("bas", "axe", "haut"):
    segs = []
    for ent in groups[name][1]:
        _, _, en = gmsh.model.mesh.getElements(1, ent)
        e = idx[en[0].astype(int).reshape(-1, 3)]
        segs += [xy[[a_, m, b_]] for a_, b_, m in e]
    edge_sets[name] = segs

print(f"{len(polys)} QUAD8 elements, {len(tags)} nodes, "
      f"min SICN = {q.min():.3f}, mean = {q.mean():.3f}")

mirrors = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
fig, axs = plt.subplots(1, 2, figsize=(13, 7), gridspec_kw={"width_ratios": [1, 2]})
cols = {"bas": "tab:red", "axe": "tab:blue", "haut": "tab:green"}
for ax in axs:
    for sx, sy in mirrors:
        pc = PolyCollection(polys * [sx, sy], array=q, cmap="viridis", clim=(0.0, 1.0),   # CHANGED
                            edgecolors="k", linewidths=0.15)
        ax.add_collection(pc)
    for name, segs in edge_sets.items():
        for sx, sy in mirrors:
            ax.add_collection(LineCollection([sg * [sx, sy] for sg in segs],
                                             colors=cols[name], linewidths=1.5))
    ax.set_aspect("equal"); ax.set_xlabel("r [mm]")
axs[0].set_xlim(-9, 9); axs[0].set_ylim(-46, 46); axs[0].set_ylabel("z [mm]")
axs[0].set_title("Full section (mirrored quarter)")
axs[1].set_xlim(-5.5, 5.5); axs[1].set_ylim(-5, 5)
axs[1].set_title("Neck zoom, colour = element quality (SICN)")
fig.colorbar(pc, ax=axs[1], shrink=0.6, label="SICN")
axs[1].plot([], [], color="tab:red", label="bas (y=0)")
axs[1].plot([], [], color="tab:blue", label="axe (x=0)")
axs[1].plot([], [], color="tab:green", label="haut")
axs[1].legend(loc="upper right")
fig.tight_layout(); fig.savefig("sample_mesh.png", dpi=170)

def plot_quality(png="sample_quality.png", qname="minSICN", thr=0.4):
    tags, _ = gmsh.model.mesh.getElementsByType(16)            # 16 = QUAD8
    tags = np.asarray(tags, dtype=np.uint64)
    if tags.size == 0:
        print("plot_quality: no QUAD8 elements"); return
    q = np.asarray(gmsh.model.mesh.getElementQualities(tags, qname))
    bc = np.asarray(gmsh.model.mesh.getBarycenters(16, -1, False, True)).reshape(-1, 3)
    r, z = bc[:, 0], bc[:, 1]                                   # x = r, y = z

    fig, ax = plt.subplots(1, 3, figsize=(15, 6))
    sc = ax[0].scatter(r, z, c=q, s=12, cmap="RdYlGn", vmin=0, vmax=1)
    w = q < thr
    ax[0].scatter(r[w], z[w], s=40, facecolors="none", edgecolors="k", lw=0.8)
    ax[0].set(xlabel="r [mm]", ylabel="z [mm]", title=f"{qname} per element (circled < {thr})")
    ax[0].set_aspect("equal"); fig.colorbar(sc, ax=ax[0], shrink=0.7)
    ax[1].scatter(z, q, s=6); ax[1].axhline(thr, color="r", ls="--", lw=0.8)
    ax[1].set(xlabel="z [mm]", ylabel=qname, title="Quality vs axial position"); ax[1].grid()
    ax[2].hist(q, bins=40); ax[2].set(xlabel=qname, ylabel="elements", title="Distribution")
    fig.tight_layout(); fig.savefig(png, dpi=150); plt.close(fig)

    print(f"{qname}: min={q.min():.3f} mean={q.mean():.3f} below {thr}: {int(w.sum())}")
    for i in np.argsort(q)[:10]:
        print(f"  elem {int(tags[i])}: q={q[i]:.3f} at r={r[i]:.2f} z={z[i]:.2f}")

plot_quality()

def outline(curves):
    pts = []
    for cv in curves:
        _, xyz, _ = gmsh.model.mesh.getNodes(1, cv, True, False)
        pts.append(xyz.reshape(-1, 3)[:, :2])
    p = np.unique(np.vstack(pts).round(9), axis=0)
    return p[np.argsort(p[:, 1])]

wall = outline([o01, o12])
y, rr = wall[:, 1], wall[:, 0]
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(y, (rr - r0) * 1000, "o-", ms=2)
ax[0].set(xlabel="y [mm]", ylabel="r - r0 [um]", title="Wall deviation from nominal")
ax[1].plot(y, 100 * (1 - (rr / r0)**2), "o-", ms=2)
ax[1].set(xlabel="y [mm]", ylabel="area reduction [%]", title="Section loss vs nominal")
for a in ax: a.grid()
fig.tight_layout(); fig.savefig("sample_imperfection.png", dpi=150); plt.close(fig)

for k, s in enumerate(surf):
    _, et, _ = gmsh.model.mesh.getElements(2, s)
    qs = np.array(gmsh.model.mesh.getElementQualities(et[0], "minSICN"))
    print(f"block {k}: n={len(qs)}, min SICN={qs.min():.3f}, mean={qs.mean():.3f}")

gmsh.finalize()
