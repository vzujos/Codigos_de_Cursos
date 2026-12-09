"""Utilidades de malla e integracion para el cascaron esferico."""

from __future__ import annotations

import gmsh
import numpy as np
from dolfinx import fem
from dolfinx.io import gmsh as gmshio
from mpi4py import MPI

# Etiquetas fisicas Gmsh.
VOLUME_TAG = 1
INNER_TAG = 11
OUTER_TAG = 12
AZIM1_TAG = 21
AZIM2_TAG = 22


def create_spherical_shell_mesh(
    comm: MPI.Comm, ri: float, ro: float, h: float
):
    """Genera Omega_0 = {X: ri < |X| < ro} y etiqueta ambas superficies."""
    if not (0.0 < ri < ro):
        raise ValueError("Se requiere 0 < ri < ro.")

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)

        if comm.rank == 0:
            gmsh.model.add("spherical_shell")
            outer_sphere = gmsh.model.occ.addSphere(0.0, 0.0, 0.0, ro)
            inner_sphere = gmsh.model.occ.addSphere(0.0, 0.0, 0.0, ri)
            cut_result, _ = gmsh.model.occ.cut(
                [(3, outer_sphere)], [(3, inner_sphere)]
            )
            gmsh.model.occ.synchronize()

            volumes = [tag for dim, tag in cut_result if dim == 3]
            if len(volumes) != 1:
                raise RuntimeError(
                    f"Se esperaba un volumen de solido, se encontraron {len(volumes)}."
                )
            gmsh.model.addPhysicalGroup(3, [volumes[0]], VOLUME_TAG)
            gmsh.model.setPhysicalName(3, VOLUME_TAG, "solid_shell")

            inner_surfaces: list[int] = []
            outer_surfaces: list[int] = []
            boundary = gmsh.model.getBoundary(
                [(3, volumes[0])], oriented=False, recursive=False
            )

            for dim, surface in boundary:
                if dim != 2:
                    continue
                area = gmsh.model.occ.getMass(2, surface)
                if abs(area - 4.0 * np.pi * ri**2) < abs(
                    area - 4.0 * np.pi * ro**2
                ):
                    inner_surfaces.append(surface)
                else:
                    outer_surfaces.append(surface)

            if not inner_surfaces or not outer_surfaces:
                raise RuntimeError(
                    "No fue posible identificar las superficies interna y externa."
                )

            gmsh.model.addPhysicalGroup(2, inner_surfaces, INNER_TAG)
            gmsh.model.setPhysicalName(2, INNER_TAG, "inner_surface")
            gmsh.model.addPhysicalGroup(2, outer_surfaces, OUTER_TAG)
            gmsh.model.setPhysicalName(2, OUTER_TAG, "outer_surface")

            gmsh.option.setNumber("Mesh.MeshSizeMin", h)
            gmsh.option.setNumber("Mesh.MeshSizeMax", h)
            gmsh.option.setNumber("Mesh.Algorithm3D", 1)
            gmsh.model.mesh.generate(3)

        mesh_data = gmshio.model_to_mesh(gmsh.model, comm, rank=0, gdim=3)
    finally:
        gmsh.finalize()

    if mesh_data.facet_tags is None:
        raise RuntimeError(
            "Gmsh no entrego facet_tags. Verifica los grupos fisicos 2D."
        )
    return mesh_data.mesh, mesh_data.facet_tags


def create_spherical_shell_sector_mesh(
    comm: MPI.Comm, ri: float, ro: float, azim: float, h: float
):
    """Genera un sector azimutal y etiqueta sus cuatro caras de frontera."""

    def angular_distance(a: float, b: float) -> float:
        return abs((a - b + np.pi) % (2.0 * np.pi) - np.pi)

    if not (0.0 < ri < ro):
        raise ValueError("Se requiere 0 < ri < ro.")
    if not (0.0 < azim < 2.0 * np.pi):
        raise ValueError("La apertura azimutal debe estar entre 0 y 2*pi.")

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)

        if comm.rank == 0:
            gmsh.model.add("spherical_sector_shell")
            outer_sphere = gmsh.model.occ.addSphere(
                0.0, 0.0, 0.0, ro, angle3=azim
            )
            inner_sphere = gmsh.model.occ.addSphere(
                0.0, 0.0, 0.0, ri, angle3=azim
            )
            cut_result, _ = gmsh.model.occ.cut(
                [(3, outer_sphere)], [(3, inner_sphere)]
            )
            gmsh.model.occ.synchronize()

            volumes = [tag for dim, tag in cut_result if dim == 3]
            if len(volumes) != 1:
                raise RuntimeError(
                    f"Se esperaba un volumen de gajo, se encontraron {len(volumes)}."
                )
            gmsh.model.addPhysicalGroup(3, [volumes[0]], VOLUME_TAG)
            gmsh.model.setPhysicalName(3, VOLUME_TAG, "solid_shell")

            inner_surfaces: list[int] = []
            outer_surfaces: list[int] = []
            azim1_surfaces: list[int] = []
            azim2_surfaces: list[int] = []

            area_inner_expected = 2.0 * azim * ri**2
            area_outer_expected = 2.0 * azim * ro**2
            area_plane_expected = np.pi * (ro**2 - ri**2) / 2.0

            boundary = gmsh.model.getBoundary(
                [(3, volumes[0])], oriented=False, recursive=False
            )

            for dim, surface in boundary:
                if dim != 2:
                    continue
                area = gmsh.model.occ.getMass(2, surface)
                cx, cy, _ = gmsh.model.occ.getCenterOfMass(2, surface)
                surface_type = gmsh.model.getType(2, surface).lower()

                if "plane" in surface_type:
                    centroid_phi = float(np.arctan2(cy, cx))
                    d0 = angular_distance(centroid_phi, 0.0)
                    d1 = angular_distance(centroid_phi, azim)
                    if min(d0, d1) > 1.0e-5:
                        raise RuntimeError(
                            "Se encontro una cara plana que no coincide con "
                            "ninguno de los dos planos meridionales."
                        )
                    if d0 <= d1:
                        azim1_surfaces.append(surface)
                    else:
                        azim2_surfaces.append(surface)
                    continue

                err_inner = abs(area - area_inner_expected) / area_inner_expected
                err_outer = abs(area - area_outer_expected) / area_outer_expected
                err_plane = abs(area - area_plane_expected) / area_plane_expected

                if min(err_inner, err_outer) <= 1.0e-4:
                    if err_inner <= err_outer:
                        inner_surfaces.append(surface)
                    else:
                        outer_surfaces.append(surface)
                    continue

                if err_plane <= 1.0e-4:
                    centroid_phi = float(np.arctan2(cy, cx))
                    d0 = angular_distance(centroid_phi, 0.0)
                    d1 = angular_distance(centroid_phi, azim)
                    if d0 <= d1:
                        azim1_surfaces.append(surface)
                    else:
                        azim2_surfaces.append(surface)
                    continue

                raise RuntimeError(
                    "No se pudo clasificar una cara del gajo: "
                    f"tipo={surface_type}, area={area:.8e}."
                )

            if not (
                inner_surfaces
                and outer_surfaces
                and azim1_surfaces
                and azim2_surfaces
            ):
                raise RuntimeError(
                    "No fue posible identificar las superficies interna, externa "
                    "y las dos caras meridionales del gajo."
                )

            for tag, surfaces, name in (
                (INNER_TAG, inner_surfaces, "inner_surface"),
                (OUTER_TAG, outer_surfaces, "outer_surface"),
                (AZIM1_TAG, azim1_surfaces, "azim1_surface"),
                (AZIM2_TAG, azim2_surfaces, "azim2_surface"),
            ):
                gmsh.model.addPhysicalGroup(2, surfaces, tag)
                gmsh.model.setPhysicalName(2, tag, name)

            gmsh.option.setNumber("Mesh.MeshSizeMin", h)
            gmsh.option.setNumber("Mesh.MeshSizeMax", h)
            gmsh.option.setNumber("Mesh.Algorithm3D", 1)
            gmsh.model.mesh.generate(3)

        mesh_data = gmshio.model_to_mesh(gmsh.model, comm, rank=0, gdim=3)
    finally:
        gmsh.finalize()

    if mesh_data.facet_tags is None:
        raise RuntimeError(
            "Gmsh no entrego facet_tags. Verifica los grupos fisicos 2D."
        )
    return mesh_data.mesh, mesh_data.facet_tags


def global_integral(mesh, expression) -> float:
    """Integra una expresion UFL sobre el dominio y suma todos los rangos MPI."""
    local_value = fem.assemble_scalar(fem.form(expression))
    return float(mesh.comm.allreduce(local_value, op=MPI.SUM))
