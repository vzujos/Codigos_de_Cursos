"""True-scale meridional sections from the exported sector displacement."""
import h5py
from matplotlib.collections import LineCollection, PolyCollection
import numpy as np
import pyvista as pv


class SavedSector:
    def __init__(self, path, load_rows=None):
        with h5py.File(path) as store:
            self.x = store["Mesh/mesh/geometry"][:]
            self.tets = store["Mesh/mesh/topology"][:]
            fields = store.get("Function/displacement", {})
            if load_rows and all("state_index" in row for row in load_rows):
                ordered_fields = sorted(fields.items(), key=lambda item: float(item[0].replace("_",".",1)))
                self.states = {}
                for row in load_rows:
                    state_index = int(row["state_index"])
                    self.states[float(row["pressure_pa"])] = ordered_fields[state_index][1][:]
            else:
                self.states = {float(key.replace("_",".",1)): field[:] for key,field in fields.items()}

    def displacement_at(self, pressure_pa):
        best = min(self.states,key=lambda key:abs(key-pressure_pa))
        if abs(pressure_pa-best) > 1e-8:
            raise ValueError(f"Missing numerical solution at {pressure_pa:g} Pa")
        return self.states[best]


def meridian(ax, sector, pressure_pa, edgecolor, facecolor, contact=None):
    azimuth = np.pi / 16
    radial = np.array([np.cos(azimuth),np.sin(azimuth),0])
    plane_normal = np.array([-np.sin(azimuth),np.cos(azimuth),0])
    points = (sector.x+sector.displacement_at(pressure_pa))*1e6
    mesh = pv.UnstructuredGrid(np.c_[np.full(len(sector.tets),4),sector.tets].ravel(),
                               np.full(len(sector.tets),pv.CellType.TETRA),points)
    mesh.point_data["reference_radius"] = np.linalg.norm(sector.x,axis=1)*1e6
    sliced = (mesh.slice(normal=plane_normal,origin=(0,0,0))
              .clip(normal=radial,origin=(0,0,0),invert=False)
              .triangulate().clean(tolerance=1e-6,absolute=True))
    rz = np.column_stack((sliced.points.astype(float)@radial,sliced.points[:,2]))
    polygons = rz[sliced.faces.reshape(-1,4)[:,1:]]
    boundary = sliced.extract_feature_edges(boundary_edges=True,feature_edges=False, manifold_edges=False,non_manifold_edges=False)
    line_coordinates = np.column_stack((boundary.points.astype(float)@radial,boundary.points[:,2]))
    edges = boundary.lines.reshape(-1,3)[:,1:]
    segments = line_coordinates[edges]
    visible = np.max(np.abs(segments[:,:,0]),axis=1) > 1e-5
    for side in (1,-1):
        reflect = np.array([side,1])
        ax.add_collection(PolyCollection(polygons*reflect,facecolor=facecolor, edgecolor=facecolor,linewidth=.24))
        ax.add_collection(LineCollection(segments[visible]*reflect,colors=edgecolor,linewidths=.8))
    if contact is not None:
        inner = np.all(np.isclose(boundary.point_data["reference_radius"][edges],100,atol=.15),axis=1)
        crosses = segments[inner]
        crosses = crosses[(crosses[:,0,1]-contact)*(crosses[:,1,1]-contact)<=0]
        if len(crosses):
            a,b = crosses[0] if crosses[0,0,1] <= crosses[0,1,1] else crosses[0,::-1]
            radius = np.interp(contact,[a[1],b[1]],[a[0],b[0]])
            ax.hlines(contact,-radius,radius,color="#216db2",ls=(0,(3,2)),lw=.85)
