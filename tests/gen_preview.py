import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import models
import pyvista as pv
OUT = sys.argv[1] if len(sys.argv) > 1 else "out"
os.makedirs(OUT, exist_ok=True)
pv.OFF_SCREEN = True

def pvmesh(V, F):
    return pv.PolyData(V, np.hstack([np.full((len(F),1),3), F]).ravel())

def shot(meshes, fn, cpos, colors=None, zoom=1.0):
    p = pv.Plotter(off_screen=True, window_size=(900, 700))
    for i, m in enumerate(meshes):
        p.add_mesh(m, color=(colors[i] if colors else "lightgray"), smooth_shading=False, show_edges=False)
    p.camera_position = cpos
    p.camera.zoom(zoom)
    p.screenshot(fn)
    p.close()

for M in [models.Knuckle(), models.ClothFold()]:
    t = time.time()
    V, F = models.ground_truth(M, h=0.07)
    Vd, Fd = models.dynamesh(M)
    print(M.name, "gt", V.shape, F.shape, "dyna", Vd.shape, Fd.shape, round(time.time()-t, 1))
    np.savez_compressed(os.path.join(OUT, M.name + "_meshes.npz"), V=V, F=F, Vd=Vd, Fd=Fd)
    gs = M.groove_samples()
    mid = gs[len(gs)//2]
    eye = mid["p"] + mid["up"] * 14 + np.cross(mid["up"], mid["plane_n"]) * 6
    cpos = [tuple(eye), tuple(mid["p"]), tuple(mid["plane_n"])]
    shot([pvmesh(V, F)], os.path.join(OUT, M.name + "_gt.png"), cpos)
    shot([pvmesh(Vd, Fd)], os.path.join(OUT, M.name + "_dyna.png"), cpos)
