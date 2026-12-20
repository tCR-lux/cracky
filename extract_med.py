import sys, numpy as np, medcoupling as mc
med, out = sys.argv[1:3]
m = mc.GetMeshNames(med)[0]
um = mc.ReadUMeshFromFile(med, m, 0)
xy = um.getCoords().toNumPyArray()[:, :2]
c = um.getNodalConnectivity().toNumPyArray()
ix = um.getNodalConnectivityIndex().toNumPyArray()
quads = np.array([c[i+1:i+5] for i in ix[:-1]])

def series(sub, comp=0):
    name = next(n for n in mc.GetAllFieldNamesOnMesh(med, m) if sub in n)
    its = mc.GetFieldIterations(mc.ON_NODES, med, m, name)
    tms = mc.GetFieldIterationsWithTime(mc.ON_NODES, med, m, name)
    arr = []
    for it, o in its:
        a = mc.ReadFieldNode(med, m, 0, name, it, o).getArray().toNumPyArray()
        arr.append(a if a.ndim == 1 else a[:, comp])
    return np.array([t[2] for t in tms]), np.array(arr)

tT, T = series("TEMP"); tP, P = series("VARI_NOEU", 0)
n = min(len(T), len(P))
np.savez_compressed(out, xy=xy, quads=quads, t=tT[:n], T=T[:n], P=P[:n])
