"""
Export the saved growth-FEM snapshots (growth_fields_*.npz) to VTK for ParaView.

Each npz holds the reference mesh and, at each saved time, the displacement u
(nodes), the axial component of the growth tensor F_g and det F (triangles).
F_g is exported as two fields, because it means different things in the two
regions:
  growth_yy  wall only: irreversible axial growth stretch (Lockhart law);
  flow_yy    cytoplasm only: accumulated flow of the Maxwell fluid, i.e. the
             relaxed deformation that makes the cytoplasm carry pressure only.
             It is not growth, and its distribution inside a fluid loaded by
             pressure alone is not determined by the physics.
Each is NaN in the other region. Both are stretch ratios (dimensionless). For each run
this writes one .vtu per saved time and a .pvd collection that orders them in
time (hours), to data/out/tz_cell/vtk/.

In ParaView: open the .pvd, then Filters > Warp By Vector (vector u, scale 1)
to see the deformed cell; colour by region, growth_yy, flow_yy or detF.

Run (any env with numpy):  python src/tz_cell/fem_to_vtk.py
"""

import base64
import glob
import os
import re
import struct

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(ROOT, "data", "out", "tz_cell")
VTK = os.path.join(OUT, "vtk")
REGION = {1: "wall", 2: "cytoplasm"}


_DT = {"Float64": "<f8", "Int64": "<i8", "Int32": "<i4", "UInt8": "u1"}


def _arr(name, a, ncomp=1, typ="Float64"):
    """Inline base64 DataArray (UInt32 byte-count header), so NaN is exact."""
    raw = np.ascontiguousarray(np.asarray(a), dtype=_DT[typ]).tobytes()
    enc = base64.b64encode(struct.pack("<I", len(raw)) + raw).decode("ascii")
    return (f'<DataArray type="{typ}" Name="{name}" NumberOfComponents="{ncomp}" '
            f'format="binary">\n{enc}\n</DataArray>\n')


def write_vtu(path, xy, cells, point_data, cell_data):
    n, m = len(xy), len(cells)
    pts = np.column_stack([xy, np.zeros(n)])
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" '
                'version="0.1" byte_order="LittleEndian" header_type="UInt32">\n<UnstructuredGrid>\n'
                f'<Piece NumberOfPoints="{n}" NumberOfCells="{m}">\n')
        f.write("<Points>\n" + _arr("Points", pts, 3) + "</Points>\n")
        f.write("<Cells>\n"
                + _arr("connectivity", cells.astype(np.int64), 1, "Int64")
                + _arr("offsets", 3 * np.arange(1, m + 1), 1, "Int64")
                + _arr("types", np.full(m, 5), 1, "UInt8")   # VTK_TRIANGLE
                + "</Cells>\n")
        f.write("<PointData Vectors=\"u\">\n")
        for k, (v, nc) in point_data.items():
            f.write(_arr(k, v, nc))
        f.write("</PointData>\n<CellData>\n")
        for k, (v, nc, typ) in cell_data.items():
            f.write(_arr(k, v, nc, typ))
        f.write("</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n")


def convert(npz):
    run = os.path.basename(npz)[len("growth_fields_"):-len(".npz")]
    d = np.load(npz)
    xy, cells, labels = d["xy"], d["cells"], d["labels"].astype(np.int64)
    times = sorted({float(re.match(r"t([\d.]+)_", k).group(1))
                    for k in d.files if k.startswith("t")})
    entries = []
    for t in times:
        key = f"t{t:.2f}"
        u = d[f"{key}_u"]
        fg = d[f"{key}_gyy"]
        wall = labels == 1
        name = f"{run}_t{t:.2f}h.vtu"
        write_vtu(os.path.join(VTK, name), xy, cells,
                  {"u": (np.column_stack([u, np.zeros(len(u))]), 3)},
                  {"region": (labels, 1, "Int32"),
                   "growth_yy": (np.where(wall, fg, np.nan), 1, "Float64"),
                   "flow_yy": (np.where(wall, np.nan, fg), 1, "Float64"),
                   "detF": (d[f"{key}_detF"], 1, "Float64")})
        entries.append((t, name))
    with open(os.path.join(VTK, f"{run}.pvd"), "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n'
                "<Collection>\n")
        for t, name in entries:
            f.write(f'<DataSet timestep="{t:g}" file="{name}"/>\n')
        f.write("</Collection>\n</VTKFile>\n")
    print(f"{run}: {len(xy)} nodes, {len(cells)} triangles, t = {times} h")


if __name__ == "__main__":
    os.makedirs(VTK, exist_ok=True)
    for npz in sorted(glob.glob(os.path.join(OUT, "growth_fields_*.npz"))):
        convert(npz)
    print("wrote", VTK, "(regions:", REGION, ")")
