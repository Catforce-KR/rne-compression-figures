"""Convert CalculiX FRD nodal results to ParaView VTU files."""

from pathlib import Path
import json
import re
import shutil
import subprocess
from argparse import ArgumentParser

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

ROOT = Path(__file__).resolve().parent
CASES = ("diagonal", "bridge", "revi")

def read_frd(path):
    fields={}
    current=None
    values={}
    for line in path.open(encoding="ascii"):
        if line.startswith(" -4"):
            current=line[3:].split()[0]
            values={}
        elif line.startswith(" -1") and current is not None:
            pos=int(line[3:13])
            cols=line[13:].rstrip("\r\n")
            if cols.strip():
                values[pos]=[float(cols[p:p+12]) for p in range(0,len(cols),12) if cols[p:p+12].strip()]
        elif line.startswith(" -3") and current is not None:
            fields[current]=values
            current=None
    return fields

def forces(path):
    matches=re.findall(r"total force \(fx,fy,fz\) for set (\S+) and time\s+(\S+)\s+([^\n]+)",path.read_text())
    final={group:list(map(float,raw.split())) for group,t,raw in matches if abs(float(t)-1)<1e-7}
    return final

def scalar(attributes,name,data):
    arr=numpy_to_vtk(np.ascontiguousarray(data),deep=True)
    arr.SetName(name)
    attributes.AddArray(arr)

def convert(p):
    if "Job finished" not in (p / "solver.log").read_text():
        raise RuntimeError(f"CalculiX did not finish for {p.name}.")
    finite=np.load(p/"mesh.npz")
    meta=json.loads((p/"model.json").read_text())
    outfields=read_frd(p/"compression.frd")
    nodes=finite["node_ids"]
    xyz = finite["xyz"]
    full=np.array([outfields["STRESS"][i] for i in nodes])
    disp=np.array([outfields["DISP"][i][:3] for i in nodes])
    cpress=np.array([outfields["CONTACT"].get(i,[0]*6)[3] for i in nodes])
    assert full.shape==(len(xyz),6) and np.isfinite(full).all()
    assert np.isfinite(cpress).all() and cpress.max()>0
    axis="xyz".index(meta["axis"])
    normal=-full[:,axis]
    points=vtk.vtkPoints()
    points.SetData(numpy_to_vtk(xyz,deep=True))
    indices=np.searchsorted(nodes,finite["tets"]).astype(np.int64)
    cells=vtk.vtkCellArray()
    cells.SetData(numpy_to_vtkIdTypeArray(np.arange(len(indices)+1,dtype=np.int64)*4,deep=True),
                  numpy_to_vtkIdTypeArray(indices.ravel(),deep=True))
    grid=vtk.vtkUnstructuredGrid()
    grid.SetPoints(points)
    grid.SetCells(vtk.VTK_TETRA,cells)
    for k,v in (
        ("AxialCompression",normal),("AxialStress",-normal),("ContactPressure",cpress),
        ("StressTensor6",full),("Displacement",disp),
    ):
        scalar(grid.GetPointData(),k,v)
    scalar(grid.GetCellData(),"PartID",finite["part_ids"].astype(np.int32))
    writer=vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(p/"fields.vtu"))
    writer.SetInputData(grid)
    assert writer.Write()==1
    reaction=forces(p/"compression.dat")
    load=np.asarray(reaction["LOAD"])
    supported=np.asarray(reaction["BASE"])
    relative=np.linalg.norm(load+supported)/abs(load[axis])
    assert relative<0.01,(case,relative)
    active_nodes=int((cpress>0).sum())
    report=dict(meta,force_N=reaction,equilibrium_relative=relative,peak_nodal_CPRESS_MPa=float(cpress.max()),
                active_contact_nodes=active_nodes,axial_nodal_percentiles_MPa=np.percentile(normal,[1,5,25,50,75,90,95,98,99,100]).tolist())
    (p/"results.json").write_text(json.dumps(report,indent=2))
    print(p.name, report, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cases-dir", type=Path, default=ROOT / "rebuilt-cases")
    parser.add_argument("--ccx", help="Run this CalculiX executable before converting its results.")
    args = parser.parse_args()

    executable = shutil.which(args.ccx) if args.ccx else None
    if args.ccx and not executable:
        parser.error(f"CalculiX executable not found: {args.ccx}")
    if executable:
        executable = str(Path(executable).resolve())

    for case in CASES:
        case_dir = args.cases_dir.resolve() / case
        if executable:
            log_path = case_dir / "solver.log"
            with log_path.open("wb") as log:
                process = subprocess.run(
                    [executable, "-i", "compression"],
                    cwd=case_dir,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                )
            if process.returncode:
                raise RuntimeError(f"CalculiX failed for {case}; inspect {log_path}.")
        convert(case_dir)
