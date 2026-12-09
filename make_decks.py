"""Generate Gmsh meshes and CalculiX contact-analysis inputs."""

from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np
import gmsh

ROOT = Path(__file__).resolve().parent
# Maximum mesh size (mm), loading axis (x=0, y=1, z=2), prescribed displacement (mm).
CASES = {
    "diagonal": (0.50, 2, -0.001),
    "bridge": (0.95, 2, -0.010),
    "revi": (0.85, 1, +0.012),
}
# Three face nodes and the opposing node, in the order of CalculiX faces S1 to S4.
FACES = ((0, 1, 2, 3), (0, 3, 1, 2), (1, 3, 2, 0), (2, 3, 0, 1))


def collect_case(case, case_dir):
    target_size, axis, displacement = CASES[case]
    xyz={}
    tets={}
    part_nodes={}
    labels=('A','B','KEY') if case=='revi' else 'ABCD'
    next_node=1
    next_element=1
    for part in labels:
        gmsh.clear()
        gmsh.model.add(case+"_"+part)
        gmsh.model.occ.importShapes(str(case_dir / f"part_{part}.brep"),highestDimOnly=True)
        gmsh.model.occ.synchronize()
        volumes=[v for _,v in gmsh.model.getEntities(3)]
        assert len(volumes)==1, volumes
        volume=volumes[0]
        if case=="revi" and part=="A":
            # Start from the seated state of the axial contact pair.
            gmsh.model.occ.translate([(3,volume)],0,0.25,0)
            gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMax", target_size)
        gmsh.option.setNumber("Mesh.MeshSizeMin", target_size*(0.4 if case=="diagonal" else 0.52))
        gmsh.option.setNumber("Mesh.Algorithm3D",1)
        gmsh.option.setNumber("Mesh.ElementOrder",1)
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.optimize("")
        tags,raw_xyz,_=gmsh.model.mesh.getNodes()
        coordinates=dict(zip(map(int,tags),np.reshape(raw_xyz,(-1,3))))
        types,elemtags,verts=gmsh.model.mesh.getElements(3,volume)
        assert list(types)==[4],types
        used=np.unique(verts[0])
        now={int(tag):next_node+i for i,tag in enumerate(used)}
        xyz.update((now[i],coordinates[i]) for i in used)
        form=np.asarray([now[int(k)] for k in verts[0]],dtype=int).reshape(-1,4)
        tets[part]=list(zip(range(next_element,next_element+len(form)),form))
        part_nodes[part]=set(now.values())
        next_node+=len(used)
        next_element+=len(form)
    return axis,displacement,xyz,tets,part_nodes

def boundary_faces(tets,xyz,axis):
    result = []
    for part, elements in tets.items():
        seen = {}
        for eid,nodes in elements:
            for face_num,(i,j,k,l) in enumerate(FACES,1):
                face = (int(nodes[i]),int(nodes[j]),int(nodes[k]))
                key = tuple(sorted(face))
                if key in seen:
                    seen.pop(key)
                else:
                    seen[key]=(eid,face_num,face,int(nodes[l]))
        for eid, face_num, face, interior in seen.values():
            pos = np.asarray([xyz[x] for x in face])
            vals = pos[:,axis]
            if np.ptp(vals)<1e-5:
                sign = 1 if xyz[interior][axis] < vals[0] else -1
                result.append((part,round(float(vals[0]),5),sign, eid,face_num,face))
    return result

def face_selection(faces,name,levels,sign):
    levels=set(levels)
    return [(eid,s,nodes) for part,level,normal,eid,s,nodes in faces if part==name and level in levels and normal==sign]

def node_ids(parts, xyz, axis, part, value, tol=1e-5):
    chosen = sorted(x for x in parts[part] if abs(xyz[x][axis]-value)<tol)
    assert len(chosen)>2, (part,value,len(chosen))
    return chosen

def guide(nodes, xyz, axis):
    in_plane = [i for i in range(3) if i!=axis]
    u,v=in_plane
    seed=np.mean(np.asarray([xyz[i] for i in nodes]),axis=0)
    p=min(nodes,key=lambda n:np.linalg.norm(xyz[n]-seed))
    q=max(nodes,key=lambda n:abs(xyz[n][u]-xyz[p][u]))
    assert p!=q
    return [(p,u+1),(p,v+1),(q,v+1)]

def stabilization(nodes,xyz):
    a=min(nodes)
    b=max(nodes,key=lambda n:abs(xyz[n][0]-xyz[a][0]))
    c=max(nodes,key=lambda n:abs((xyz[b][0]-xyz[a][0])*(xyz[n][1]-xyz[a][1])-(xyz[b][1]-xyz[a][1])*(xyz[n][0]-xyz[a][0])))
    assert len({a,b,c})==3
    return [(a,1),(a,2),(a,3),(b,2),(b,3),(c,3)]

def compose(case, case_dir):
    axis,displacement,xyz,tets,part_nodes = collect_case(case,case_dir)
    faces = boundary_faces(tets,xyz,axis)
    if case=="diagonal":
        b=[node_ids(part_nodes,xyz,axis,x,0.) for x in "AB"]
        a=[node_ids(part_nodes,xyz,axis,x,2.) for x in "CD"]
        contacts=[(f"{upper}_{lower}_{level}",face_selection(faces,upper,[level],-1),face_selection(faces,lower,[level],1)) for upper in "CD" for lower in "AB" for level in (0.5,1.5)]
        inactive=[]
    elif case=="bridge":
        b=[node_ids(part_nodes,xyz,axis,"A",0.)]
        a=[node_ids(part_nodes,xyz,axis,"B",20.)]
        contacts=[("AB",face_selection(faces,"B",[10.],-1),face_selection(faces,"A",[10.],1))]
        inactive=["C","D"]
    else:
        anchors=node_ids(part_nodes,xyz,axis,"B",-10.566,tol=4e-5)
        b=[[n for n in anchors if xyz[n][0]<1],[n for n in anchors if xyz[n][0]>1]]
        a=[node_ids(part_nodes,xyz,axis,"A",-16.35599,tol=4e-5)]
        contacts=[("END",face_selection(faces,"A",[8.684],1),face_selection(faces,"B",[8.684],-1))]
        inactive=["KEY"]
    assert all(sl and ma for _,sl,ma in contacts), [(n,len(sl),len(ma)) for n,sl,ma in contacts]
    deck = ["*HEADING",f"{case}: static compression of meshed STEP solids",
            "*NODE"]
    for n,point in sorted(xyz.items()):
        deck.append(f"{n},"+",".join(f"{p:.12g}" for p in point))
    for part, elements in tets.items():
        deck.append(f"*ELEMENT,TYPE=C3D4,ELSET={part}")
        deck.extend(f"{e},"+",".join(str(x) for x in n) for e,n in elements)
    deck.extend(["*MATERIAL,NAME=TI64","*ELASTIC","110000.,0.33"])
    for part in tets:
        deck.extend([f"*SOLID SECTION,ELSET={part},MATERIAL=TI64",","])
    for name,nodes in [("LOAD",sum(a,[])),("BASE",sum(b,[]))]+[(f"SUPPORT{i+1}",nv) for i,nv in enumerate(b)]:
        deck.append(f"*NSET,NSET={name}")
        for start in range(0,len(nodes),14):
            deck.append(",".join(str(x) for x in nodes[start:start+14]))
    deck.extend(["*SURFACE INTERACTION,NAME=FRICTIONLESS",
                 "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR","1000000.,0."])
    for index,(_name,slave,master) in enumerate(contacts,1):
        for side,data in (("SL",slave),("MA",master)):
            deck.append(f"*SURFACE,TYPE=ELEMENT,NAME={side}{index}")
            deck.extend(f"{e},S{s}" for e,s,_ in data)
        deck.extend(["*CONTACT PAIR,INTERACTION=FRICTIONLESS,TYPE=SURFACE TO SURFACE",f"SL{index},MA{index}"])
    pinned = set()
    for nodes in a+b:
        pinned.update(guide(nodes,xyz,axis))
    for part in inactive:
        pinned.update(stabilization(part_nodes[part],xyz))
    deck.extend(["*BOUNDARY",f"BASE,{axis+1},{axis+1},0."])
    deck.extend(f"{n},{d},{d},0." for n,d in sorted(pinned))
    deck.extend(["*STEP,NLGEOM,INC=100","*STATIC","0.25,1.,0.00001,0.5",
                 "*BOUNDARY",f"LOAD,{axis+1},{axis+1},{displacement}",
                 "*NODE FILE","U,RF","*EL FILE","S","*CONTACT FILE","CDIS,CSTR",
                 "*NODE PRINT,NSET=LOAD,TOTALS=ONLY","RF",
                 "*NODE PRINT,NSET=BASE,TOTALS=ONLY","RF"])
    for i in range(len(b)):
        deck.extend([f"*NODE PRINT,NSET=SUPPORT{i+1},TOTALS=ONLY","RF"])
    deck.append("*END STEP")
    case_dir.mkdir(exist_ok=True)
    (case_dir/"compression.inp").write_text("\n".join(deck)+"\n")
    np.savez_compressed(case_dir/"mesh.npz",
         node_ids=np.array(sorted(xyz)), xyz=np.array([xyz[k] for k in sorted(xyz)]),
         tets=np.vstack([nodes for elements in tets.values() for e,nodes in elements]),
         file_element_ids=np.array([e for elements in tets.values() for e,_ in elements]),
         part_ids=np.array([i for i, elements in enumerate(tets.values()) for _ in elements]),
         part_labels=np.array(list(tets)))
    meta={"axis":"xyz"[axis], "displacement_mm":displacement, "mesh_factor":1.0,
          "nodes":len(xyz),"elements":sum(len(e) for e in tets.values()),
          "contact_pairs":[[n,len(sl),len(ma)] for n,sl,ma in contacts],"inactive":inactive}
    (case_dir/"model.json").write_text(json.dumps(meta,indent=2))
    print(case,meta,flush=True)

if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cases-dir", type=Path, default=ROOT / "rebuilt-cases")
    args = parser.parse_args()

    gmsh.initialize(["gmsh", "-nopopup"])
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        for case in CASES:
            gmsh.option.setNumber("General.NumThreads", 1 if case == "diagonal" else 2)
            compose(case, args.cases_dir.resolve() / case)
    finally:
        gmsh.finalize()
