"""Quick look at TZ-cell meshes: triangles coloured by label (1 wall, 2 cytoplasm)."""
import sys, gmsh, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation


def read(path):
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(path)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    idx = {t: i for i, t in enumerate(tags)}
    xy = xyz.reshape(-1, 3)[:, :2]
    tris, labs = [], []
    for dim, ptag in gmsh.model.getPhysicalGroups(2):
        for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, ptag):
            et, _, en = gmsh.model.mesh.getElements(2, ent)
            for t, nodes in zip(et, en):
                n = np.array([idx[k] for k in nodes]).reshape(-1, 3)
                tris.append(n); labs.append(np.full(len(n), ptag))
    gmsh.finalize()
    return xy, np.vstack(tris), np.concatenate(labs)


if __name__ == "__main__":
    out, paths = sys.argv[1], sys.argv[2:]
    fig, axs = plt.subplots(1, len(paths), figsize=(3 * len(paths), 5.5))
    for ax, p in zip(np.atleast_1d(axs), paths):
        xy, tri, lab = read(p)
        ax.tripcolor(Triangulation(xy[:, 0], xy[:, 1], tri), facecolors=lab,
                     cmap="Pastel1", edgecolors="none")
        ax.set_aspect("equal"); ax.set_title(p.split("/")[-1], fontsize=8)
        ax.axis("off")
    fig.savefig(out, dpi=150, bbox_inches="tight")
