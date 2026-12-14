import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import meshio
from input_data import input_data


def generate_axisymmetric_cylinder_mesh(
    msh_file,
    a=1.0,
    b=1.5,
    H=0.25,
    nr=12,
    nz=2,
    cell_type='quad8',
):
    """
    Generates a quadratic Gmsh `.msh` file in the axisymmetric meridian (r, z)
    plane for a cylinder [a, b] x [0, H] discretized with `nr` radial cells and
    `nz` axial cells using either 8-node serendipity quadrilaterals (`quad8`)
    or 6-node triangles (`triangle6`), along with 3-node quadratic boundary
    elements (`line3`) oriented counter-clockwise around the perimeter:
      - Tag 1 ('bottom'): z = 0, r from a to b
      - Tag 2 ('outer') : r = b, z from 0 to H
      - Tag 3 ('top')   : z = H, r from b to a
      - Tag 4 ('inner') : r = a, z from H to 0
      - Tag 5 ('surf1') : meridian domain surface
    """
    nr_pts = 2 * nr + 1
    nz_pts = 2 * nz + 1
    r_grid = np.linspace(a, b, nr_pts)
    z_grid = np.linspace(0.0, H, nz_pts)

    pts_list = []
    grid_id = -np.ones((nr_pts, nz_pts), dtype=np.int32)
    for j in range(nz_pts):
        for i in range(nr_pts):
            if cell_type == 'quad8' and (i % 2 == 1) and (j % 2 == 1):
                continue
            grid_id[i, j] = len(pts_list)
            pts_list.append([r_grid[i], z_grid[j], 0.0])

    points = np.array(pts_list, dtype=np.float64)

    # Build counter-clockwise line3 boundary elements: Gmsh line3 order is [start, end, mid]
    line3_list = []
    phys_line_list = []

    # 1. Bottom edge (z = 0, i = 0 -> 2*nr): tag 1 ('bottom')
    for ir in range(nr):
        n_start = grid_id[2 * ir, 0]
        n_mid = grid_id[2 * ir + 1, 0]
        n_end = grid_id[2 * ir + 2, 0]
        line3_list.append([n_start, n_end, n_mid])
        phys_line_list.append(1)

    # 2. Outer wall (r = b, j = 0 -> 2*nz): tag 2 ('outer')
    for iz in range(nz):
        n_start = grid_id[2 * nr, 2 * iz]
        n_mid = grid_id[2 * nr, 2 * iz + 1]
        n_end = grid_id[2 * nr, 2 * iz + 2]
        line3_list.append([n_start, n_end, n_mid])
        phys_line_list.append(2)

    # 3. Top edge (z = H, i = 2*nr -> 0): tag 3 ('top')
    for ir in range(nr - 1, -1, -1):
        n_start = grid_id[2 * ir + 2, 2 * nz]
        n_mid = grid_id[2 * ir + 1, 2 * nz]
        n_end = grid_id[2 * ir, 2 * nz]
        line3_list.append([n_start, n_end, n_mid])
        phys_line_list.append(3)

    # 4. Inner wall (r = a, j = 2*nz -> 0): tag 4 ('inner')
    for iz in range(nz - 1, -1, -1):
        n_start = grid_id[0, 2 * iz + 2]
        n_mid = grid_id[0, 2 * iz + 1]
        n_end = grid_id[0, 2 * iz]
        line3_list.append([n_start, n_end, n_mid])
        phys_line_list.append(4)

    line3 = np.array(line3_list, dtype=np.int32)
    phys_line = np.array(phys_line_list, dtype=np.int32)

    # Build domain cells (quad8 or triangle6)
    cell_list = []
    for iz in range(nz):
        j0, j1, j2 = 2 * iz, 2 * iz + 1, 2 * iz + 2
        for ir in range(nr):
            i0, i1, i2 = 2 * ir, 2 * ir + 1, 2 * ir + 2
            if cell_type == 'quad8':
                # [corner1, corner2, corner3, corner4, mid12, mid23, mid34, mid41]
                cell_list.append([
                    grid_id[i0, j0],
                    grid_id[i2, j0],
                    grid_id[i2, j2],
                    grid_id[i0, j2],
                    grid_id[i1, j0],
                    grid_id[i2, j1],
                    grid_id[i1, j2],
                    grid_id[i0, j1],
                ])
            elif cell_type == 'triangle6':
                # Lower-right triangle: (i0,j0) -> (i2,j0) -> (i2,j2)
                cell_list.append([
                    grid_id[i0, j0],
                    grid_id[i2, j0],
                    grid_id[i2, j2],
                    grid_id[i1, j0],
                    grid_id[i2, j1],
                    grid_id[i1, j1],
                ])
                # Upper-left triangle: (i0,j0) -> (i2,j2) -> (i0,j2)
                cell_list.append([
                    grid_id[i0, j0],
                    grid_id[i2, j2],
                    grid_id[i0, j2],
                    grid_id[i1, j1],
                    grid_id[i1, j2],
                    grid_id[i0, j1],
                ])
            else:
                raise ValueError(f"Unsupported cell_type '{cell_type}'. Use 'quad8' or 'triangle6'.")

    domain_cells = np.array(cell_list, dtype=np.int32)
    phys_surf = np.full(domain_cells.shape[0], 5, dtype=np.int32)
    geom_surf = np.ones(domain_cells.shape[0], dtype=np.int32)

    cells = [('line3', line3), (cell_type, domain_cells)]
    cell_data = {
        'gmsh:physical': [phys_line, phys_surf],
        'gmsh:geometrical': [phys_line.copy(), geom_surf],
    }
    field_data = {
        'bottom': np.array([1, 1], dtype=np.int32),
        'outer':  np.array([2, 1], dtype=np.int32),
        'top':    np.array([3, 1], dtype=np.int32),
        'inner':  np.array([4, 1], dtype=np.int32),
        'surf1':  np.array([5, 2], dtype=np.int32),
    }

    mesh = meshio.Mesh(points=points, cells=cells, cell_data=cell_data, field_data=field_data)
    meshio.write(msh_file, mesh, file_format='gmsh22')
    print(f"Mesh file '{msh_file}' generated ({cell_type}, {domain_cells.shape[0]} cells, {line3.shape[0]} boundary elements).")


def ensure_mesh_exists(file_name, analytical_params=None, cell_type='quad8'):
    """
    Ensures `<file_name>.msh` exists with the requested quadratic cell type
    (`quad8` or `triangle6`). If missing or if the existing mesh uses a
    different cell type, generates `<file_name>.msh`.
    """
    msh_file = file_name + '.msh'
    if os.path.exists(msh_file):
        try:
            existing_mesh = meshio.read(msh_file)
            if cell_type in existing_mesh.cells_dict:
                return
        except Exception:
            pass

    params = analytical_params or {}
    a = params.get('a', 1.0)
    b = params.get('b', 1.5)
    H = params.get('H', 0.25)
    nr = params.get('nr', 12)
    nz = params.get('nz', 2)
    generate_axisymmetric_cylinder_mesh(
        msh_file, a=a, b=b, H=H, nr=nr, nz=nz, cell_type=cell_type
    )


def compute_inodes(file_name, bound_cond, analytical_params=None, cell_type='quad8'):
    """
    Reads a Gmsh `.msh` file in axisymmetric (r, z) coordinates and extracts
    nodes, quadratic boundary elements (`line3`), 1-based BEM boundary
    connectivity (`conec`), domain internal cells (`quad8` with 8 nodes or
    `triangle6` with 6 nodes), 1-based BEM cell connectivity (`conec_cells`),
    internal nodes, and boundary condition mappings.
    """
    ensure_mesh_exists(file_name, analytical_params=analytical_params, cell_type=cell_type)
    mesh = meshio.read(file_name + '.msh')
    coordinates = mesh.points
    line_elements = mesh.cells_dict['line3']
    segments = mesh.cell_data_dict['gmsh:physical']['line3']
    edges = mesh.field_data

    # Detect quadratic domain cells: 8-node quadrilaterals ('quad8') or 6-node triangles ('triangle6')
    if 'quad8' in mesh.cells_dict:
        domain_cells = mesh.cells_dict['quad8']
        nodc = 8
    elif 'triangle6' in mesh.cells_dict:
        domain_cells = mesh.cells_dict['triangle6']
        nodc = 6
    else:
        raise ValueError("Mesh must contain 'triangle6' (6-node) or 'quad8' (8-node) internal cells.")

    triangle_elements = mesh.cells_dict.get('triangle6', domain_cells)

    bc_info = {}
    for key, value in bound_cond.items():
        segment = mesh.field_data[key][0]
        tp_r = value.get('type_r', value.get('type_x', 1))
        vl_r = value.get('value_r', value.get('value_x', 0.0))
        tp_z = value.get('type_z', value.get('type_y', 1))
        vl_z = value.get('value_z', value.get('value_y', 0.0))
        bc_info[key] = {
            'type_r': tp_r,
            'value_r': vl_r,
            'type_z': tp_z,
            'value_z': vl_z,
            'type_x': tp_r,
            'value_x': vl_r,
            'type_y': tp_z,
            'value_y': vl_z,
            'segment': segment,
            'edge': edges[key],
        }

    # Build ordered list of boundary nodes and 1-based BEM connectivity matrix
    # Note: Gmsh line3 format is [node_start, node_end, node_mid].
    # BEM local node numbering is [node_start (xi=-1), node_mid (xi=0), node_end (xi=+1)].
    ordered_boundary_nodes = []
    gmsh_to_bem = {}
    for elem in line_elements:
        for gmsh_node in (int(elem[0]), int(elem[2]), int(elem[1])):
            if gmsh_node not in gmsh_to_bem:
                ordered_boundary_nodes.append(gmsh_node)
                gmsh_to_bem[gmsh_node] = len(ordered_boundary_nodes)

    conec = np.zeros((line_elements.shape[0], 3), dtype=np.int64)
    for i, elem in enumerate(line_elements):
        conec[i, 0] = gmsh_to_bem[int(elem[0])]  # Node 1 (xi = -1)
        conec[i, 1] = gmsh_to_bem[int(elem[2])]  # Node 2 (xi =  0, mid-node)
        conec[i, 2] = gmsh_to_bem[int(elem[1])]  # Node 3 (xi = +1)

    boundary_nodes = np.unique(line_elements)
    all_nodes = np.unique(domain_cells)
    internal_nodes = [int(node) for node in all_nodes if node not in boundary_nodes]

    # Map internal nodes to 1-based BEM global indices N + 1 .. N + L
    n_bou = len(ordered_boundary_nodes)
    for k, gmsh_node in enumerate(internal_nodes):
        gmsh_to_bem[int(gmsh_node)] = n_bou + k + 1

    # Build 1-based BEM internal cell connectivity matrix (NCELL x NODC)
    # For triangle6: [corner1, corner2, corner3, mid12, mid23, mid31]
    # For quad8    : [corner1, corner2, corner3, corner4, mid12, mid23, mid34, mid41]
    ncell = domain_cells.shape[0]
    conec_cells = np.zeros((ncell, nodc), dtype=np.int64)
    for icell, cell in enumerate(domain_cells):
        for j in range(nodc):
            conec_cells[icell, j] = gmsh_to_bem[int(cell[j])]

    return {
        'nodes': boundary_nodes,
        'ordered_boundary_nodes': ordered_boundary_nodes,
        'conec': conec,
        'internal_nodes': internal_nodes,
        'all_nodes': all_nodes,
        'coordinates': coordinates,
        'elements': line_elements,
        'triangles': triangle_elements,
        'domain_cells': domain_cells,
        'nodc': nodc,
        'conec_cells': conec_cells,
        'gmsh_to_bem': gmsh_to_bem,
        'segments': segments,
        'bc_info': bc_info,
    }


def mount_bcs(segments, bc_info, elements=None, coordinates=None):
    """
    Constructs boundary condition type (`KODE`) and value (`DFI`) arrays
    for each 3-node quadratic boundary element (6 DOFs per element) in
    cylindrical meridian coordinates (r, z).

    Supports:
      * type_r, type_z in (0, 1): Prescribed displacement (0) or traction (1)
        in global (r, z) coordinates.
      * type_r == 2: Prescribed normal traction/pressure (value_r = t_n) along
        the boundary, decomposed at each quadratic element node into global
        (t_r, t_z) traction components (type = 1 in both r and z).
    """
    num_elements = len(segments)
    type_bcs = np.zeros((num_elements, 6), dtype=np.int64)
    val_bcs = np.zeros((num_elements, 6), dtype=np.float64)

    for i, segment_index in enumerate(segments):
        for _, bc_data in bc_info.items():
            if bc_data['segment'] == segment_index:
                tp_r = bc_data['type_r']
                vl_r = bc_data['value_r']
                tp_z = bc_data['type_z']
                vl_z = bc_data['value_z']

                if tp_r == 2:
                    if elements is None or coordinates is None:
                        raise ValueError(
                            "elements and coordinates are required in mount_bcs when type_r == 2."
                        )
                    # Local BEM node ordering: node1 (xi=-1), node2 (xi=0), node3 (xi=+1)
                    n1, n3, n2 = int(elements[i, 0]), int(elements[i, 1]), int(elements[i, 2])
                    r1, z1 = coordinates[n1, 0], coordinates[n1, 1]
                    r2, z2 = coordinates[n2, 0], coordinates[n2, 1]
                    r3, z3 = coordinates[n3, 0], coordinates[n3, 1]

                    for j, xi in enumerate((-1.0, 0.0, 1.0)):
                        dn1 = xi - 0.5
                        dn2 = -2.0 * xi
                        dn3 = xi + 0.5

                        drdxi = dn1 * r1 + dn2 * r2 + dn3 * r3
                        dzdxi = dn1 * z1 + dn2 * z2 + dn3 * z3
                        jac = np.hypot(drdxi, dzdxi)

                        # Outward unit normal vector (nr, nz) in meridian (r, z) plane
                        nr_vec = dzdxi / jac
                        nz_vec = -drdxi / jac

                        # Decompose normal traction vl_r into global r and z tractions
                        type_bcs[i, 2 * j] = 1
                        type_bcs[i, 2 * j + 1] = 1
                        val_bcs[i, 2 * j] = vl_r * nr_vec
                        val_bcs[i, 2 * j + 1] = vl_r * nz_vec
                else:
                    type_bcs[i, :] = np.array([tp_r, tp_z, tp_r, tp_z, tp_r, tp_z])
                    val_bcs[i, :] = np.array([vl_r, vl_z, vl_r, vl_z, vl_r, vl_z])
                break

    return type_bcs, val_bcs


def comp_xyplot(elem, nodes):
    """
    Interpolates (r, z) coordinates along each quadratic boundary element for plotting.
    """
    npp = 8
    eta = np.linspace(-1.0, 1.0, npp)
    num_elements = elem.shape[0]

    rplot = np.zeros((num_elements, npp))
    zplot = np.zeros((num_elements, npp))

    for i in range(num_elements):
        node1, node3, node2 = elem[i]
        r1, z1 = nodes[node1][0:2]
        r2, z2 = nodes[node2][0:2]
        r3, z3 = nodes[node3][0:2]

        for k in range(npp):
            N1 = 0.5 * eta[k] * (eta[k] - 1.0)
            N2 = 1.0 - eta[k] ** 2
            N3 = 0.5 * eta[k] * (eta[k] + 1.0)
            rplot[i, k] = N1 * r1 + N2 * r2 + N3 * r3
            zplot[i, k] = N1 * z1 + N2 * z2 + N3 * z3

    return rplot, zplot


def show_geometry(coord, rplot, zplot, elem, cells_conn, type_bcs, val_bcs, save_path='geometry.png'):
    """
    Visualizes the quadratic meridian mesh and (r, z) boundary conditions of the
    axisymmetric elastoplastic problem, saving the figure to `geometry.png`.
    """
    num_elements = elem.shape[0]
    b_nodes = np.zeros((3 * num_elements, 2), dtype=np.float64)
    bcs = np.zeros((3 * num_elements, 4), dtype=np.float64)

    for i in range(num_elements):
        # Local nodes in BEM order: [node1 (xi=-1), node2 (xi=0), node3 (xi=+1)]
        local_gmsh_nodes = [elem[i, 0], elem[i, 2], elem[i, 1]]
        for j, gnode in enumerate(local_gmsh_nodes):
            idx = 3 * i + j
            b_nodes[idx, 0] = coord[gnode, 0]
            b_nodes[idx, 1] = coord[gnode, 1]
            bcs[idx, 0] = type_bcs[i, 2 * j]      # bc_type in r (0=displacement, 1=traction)
            bcs[idx, 1] = val_bcs[i, 2 * j]       # bc_value in r
            bcs[idx, 2] = type_bcs[i, 2 * j + 1]  # bc_type in z (0=displacement, 1=traction)
            bcs[idx, 3] = val_bcs[i, 2 * j + 1]   # bc_value in z

    indknown_ur = np.where(bcs[:, 0] == 0)[0]  # Dirichlet BC in r
    indknown_tr = np.where(bcs[:, 0] == 1)[0]  # Neumann BC in r
    indknown_uz = np.where(bcs[:, 2] == 0)[0]  # Dirichlet BC in z
    indknown_tz = np.where(bcs[:, 2] == 1)[0]  # Neumann BC in z

    r_min, r_max = np.min(coord[:, 0]), np.max(coord[:, 0])
    z_min, z_max = np.min(coord[:, 1]), np.max(coord[:, 1])
    delta_r, delta_z = r_max - r_min, z_max - z_min
    max_delta = max(delta_r, delta_z) if max(delta_r, delta_z) > 0 else 1.0
    max_bc_val = np.max(np.abs(bcs[:, [1, 3]]))
    arrow_scale = (10.0 * max_bc_val / max_delta) if max_bc_val > 0 else 10.0

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.grid(True, linestyle='--', alpha=0.4)

    # Plot the underlying cell mesh
    if cells_conn.shape[1] == 6:
        tri3 = cells_conn[:, :3]
        ax.triplot(coord[:, 0], coord[:, 1], tri3, color="black", linewidth=0.4)
    elif cells_conn.shape[1] == 8:
        for q in cells_conn:
            pts_q = coord[[q[0], q[4], q[1], q[5], q[2], q[6], q[3], q[7], q[0]], :2]
            ax.plot(pts_q[:, 0], pts_q[:, 1], color="black", linewidth=0.45)

    # Plot all cell nodes (including mid-side and internal nodes)
    ax.plot(coord[:, 0], coord[:, 1], 'ko', markersize=2.5, alpha=0.6)

    # Plot quadratic boundary element curves
    for i in range(num_elements):
        line_segments = LineCollection(
            [list(zip(rplot[i, :], zplot[i, :]))],
            linestyles='solid',
            colors='black',
            linewidths=1.0,
        )
        ax.add_collection(line_segments)

    # Plot radial (r) vectors for known traction (blue) and displacement (red)
    if len(indknown_tr) > 0:
        ax.quiver(
            b_nodes[indknown_tr, 0], b_nodes[indknown_tr, 1],
            bcs[indknown_tr, 1], np.zeros_like(bcs[indknown_tr, 1]),
            color="blue", angles='xy', scale_units='xy', scale=arrow_scale,
            width=0.004, headaxislength=4,
        )
    if len(indknown_ur) > 0:
        ax.quiver(
            b_nodes[indknown_ur, 0], b_nodes[indknown_ur, 1],
            bcs[indknown_ur, 1], np.zeros_like(bcs[indknown_ur, 1]),
            color="red", angles='xy', scale_units='xy', scale=arrow_scale,
            width=0.004, headaxislength=4,
        )

    # Plot axial (z) vectors for known traction (blue) and displacement (red)
    if len(indknown_tz) > 0:
        ax.quiver(
            b_nodes[indknown_tz, 0], b_nodes[indknown_tz, 1],
            np.zeros_like(bcs[indknown_tz, 3]), bcs[indknown_tz, 3],
            color="blue", angles='xy', scale_units='xy', scale=arrow_scale,
            width=0.004, headaxislength=4,
        )
    if len(indknown_uz) > 0:
        ax.quiver(
            b_nodes[indknown_uz, 0], b_nodes[indknown_uz, 1],
            np.zeros_like(bcs[indknown_uz, 3]), bcs[indknown_uz, 3],
            color="red", angles='xy', scale_units='xy', scale=arrow_scale,
            width=0.004, headaxislength=4,
        )

    ax.plot(b_nodes[indknown_tr, 0], b_nodes[indknown_tr, 1], 'bx', markersize=6, label='Known $t_r$')
    ax.plot(b_nodes[indknown_tz, 0], b_nodes[indknown_tz, 1], 'bP', markersize=4, label='Known $t_z$')
    ax.plot(b_nodes[indknown_ur, 0], b_nodes[indknown_ur, 1], 'rx', markersize=6, label='Known $u_r$')
    ax.plot(b_nodes[indknown_uz, 0], b_nodes[indknown_uz, 1], 'rP', markersize=4, label='Known $u_z$')

    ax.set_aspect("equal")
    ax.set_xlim(r_min - 0.18 * max_delta, r_max + 0.15 * max_delta)
    ax.set_ylim(z_min - 0.15 * max_delta, z_max + 0.24 * max_delta)
    ax.set_xlabel('Radial Coordinate $r$ (m)')
    ax.set_ylabel('Axial Coordinate $z$ (m)')
    cell_label = 'QUAD8' if cells_conn.shape[1] == 8 else 'TRIANGLE6'
    ax.set_title(f'Axisymmetric Meridian Mesh ({cell_label}) & Boundary Conditions')
    ax.legend(loc='upper center', ncol=4, fontsize=8.5, framealpha=0.95)

    plt.savefig(save_path, dpi=300, bbox_inches='tight')
    print(f"Geometry plot saved to '{save_path}'.")
    plt.close(fig)


def format_coord(val):
    val_rounded = round(float(val), 8)
    if abs(val_rounded) < 1e-12:
        return "0."
    if val_rounded.is_integer():
        return f"{int(val_rounded)}."
    return f"{val_rounded:.8f}".rstrip('0')


def format_bc_val(val):
    val_rounded = round(float(val), 8)
    if abs(val_rounded) < 1e-12:
        return "0.0"
    if val_rounded.is_integer():
        return f"{val_rounded:.1f}"
    return f"{val_rounded:.8f}".rstrip('0')


def create_input_file(filename, computed_data, int_points, type_bcs, val_bcs, input_params):
    """
    Writes the formatted input file (`eq12cb.dat`) for the Fortran Axisymmetric
    Elastoplastic BEM solver (`bem_axis_ep.exe`), including:
      1. Title
      2. Basic parameters (NE, L, GE, XNU)
      3. Boundary node coordinates (R, Z)
      4. Boundary element connectivity (CONEC)
      5. Boundary conditions (KODE, DFI in R and Z)
      6. Internal point coordinates (R, Z)
      7. Internal cell parameters (NCELL, NODC, NSIG, TOLGP, NAUTO)
      8. Internal cell connectivity (LNDC: NCELL lines with NODC nodes each)
      9. Plasticity material properties (NCRIT, UNIAX, FRICT, HARDI, HARDK, EM)
     10. Incremental-iterative control parameters (NINCS, FINCR, MITER, TOLER)
    """
    with open(filename, 'w') as f:
        # 1. Title Line
        f.write(f"{input_params['title']}\n")

        nodes = computed_data['coordinates']
        elements = computed_data['elements']
        ordered_boundary_nodes = computed_data['ordered_boundary_nodes']
        conec = computed_data['conec']
        conec_cells = computed_data['conec_cells']
        nodc = computed_data['nodc']
        ncell = conec_cells.shape[0]
        num_elements = elements.shape[0]
        num_internal_points = len(int_points)

        shear_modulus = input_params['E'] / (2.0 * (1.0 + input_params['nu']))
        poisson_ratio = input_params['nu']

        # 2. Basic Parameter Line: NE, L, GE, XNU
        f.write(f" {num_elements},{num_internal_points},        {shear_modulus:.12g},{poisson_ratio:.4f}\n")

        # 3. Boundary Nodes Coordinates Line (R, Z)
        node_coords_list = []
        for gmsh_node_id in ordered_boundary_nodes:
            r_val, z_val = nodes[gmsh_node_id][0], nodes[gmsh_node_id][1]
            node_coords_list.append(f"{format_coord(r_val)}  {format_coord(z_val)}")

        node_coords_str = "  ".join(node_coords_list)
        f.write("  " + node_coords_str + "\n")

        # 4. Element Connectivity Matrix (NE lines: NO1 NO2 NO3 for each quadratic element)
        for i in range(num_elements):
            f.write(f" {conec[i, 0]} {conec[i, 1]} {conec[i, 2]}\n")

        # 5. Boundary Conditions Lines (6 pairs of KODE, DFI per element)
        for i in range(num_elements):
            f.write(f"{type_bcs[i, 0]} {format_bc_val(val_bcs[i, 0])} ")
            f.write(f"{type_bcs[i, 1]} {format_bc_val(val_bcs[i, 1])} ")
            f.write(f"{type_bcs[i, 2]} {format_bc_val(val_bcs[i, 2])} ")
            f.write(f"{type_bcs[i, 3]} {format_bc_val(val_bcs[i, 3])} ")
            f.write(f"{type_bcs[i, 4]} {format_bc_val(val_bcs[i, 4])} ")
            f.write(f"{type_bcs[i, 5]} {format_bc_val(val_bcs[i, 5])} \n")

        # 6. Internal Points Coordinates Line (R, Z)
        if num_internal_points > 0:
            int_points_str = " ".join(
                f"{format_coord(nodes[p][0])}  {format_coord(nodes[p][1])}" for p in int_points
            )
            f.write(" " + int_points_str + "\n")

        # 7. Internal Cell Control Parameters: NCELL, NODC, NSIG, TOLGP, NAUTO
        plast = input_params.get('plasticity', {})
        nsig = plast.get('nsig', 4)
        tolgp = plast.get('tolgp', 1.0e-5)
        nauto = plast.get('nauto', -6)
        f.write(f" {ncell} {nodc} {nsig} {tolgp:.6e} {nauto}\n")

        # 8. Internal Cell Connectivity Matrix (NCELL lines: NODC global BEM node indices per cell)
        for icell in range(ncell):
            cell_nodes_str = " ".join(str(int(nd)) for nd in conec_cells[icell, :])
            f.write(f" {cell_nodes_str}\n")

        # 9. Material Plasticity Properties: NCRIT, UNIAX, FRICT, HARDI, HARDK, EM
        ncrit = plast.get('ncrit', 2)
        uniax = plast.get('uniax', 24.0)
        frict = plast.get('frict', 0.0)
        hardi = plast.get('hardi', 0.0)
        hardk = plast.get('hardk', 0.0)
        em = plast.get('em', 1.0)
        f.write(f" {ncrit} {uniax:.8e} {frict:.8e} {hardi:.8e} {hardk:.8e} {em:.8e}\n")

        # 10. Incremental-Iterative Parameters: NINCS, FINCR, MITER, TOLER
        nincs = plast.get('nincs', 0)
        fincr = plast.get('fincr', 0.95)
        miter = plast.get('miter', 50)
        toler = plast.get('toler', 1.0e-5)
        f.write(f" {nincs} {fincr:.6f} {miter} {toler:.6e}\n")

    print(
        f"Input file '{filename}' generated successfully "
        f"(NE={num_elements}, L={num_internal_points}, NCELL={ncell}, NODC={nodc})."
    )


if __name__ == '__main__':
    inp_data = input_data()
    computed_data = compute_inodes(
        inp_data['file_name'],
        inp_data['bound_cond'],
        analytical_params=inp_data.get('analytical_params'),
        cell_type=inp_data.get('cell_type', 'quad8'),
    )
    type_bcs, val_bcs = mount_bcs(
        computed_data['segments'],
        computed_data['bc_info'],
        computed_data['elements'],
        computed_data['coordinates'],
    )
    rplot, zplot = comp_xyplot(computed_data['elements'], computed_data['coordinates'])
    show_geometry(
        computed_data['coordinates'],
        rplot,
        zplot,
        computed_data['elements'],
        computed_data['domain_cells'],
        type_bcs,
        val_bcs,
    )

    inp_data_filename = 'eq12cb.dat'
    int_points = computed_data['internal_nodes']
    create_input_file(
        inp_data_filename,
        computed_data,
        int_points,
        type_bcs,
        val_bcs,
        inp_data,
    )
