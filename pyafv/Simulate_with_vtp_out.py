import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pyvista as pv
import tqdm
import pyafv as afv
import os
import multiprocessing

def write_vtp(filename, diag, N, pts_N, step, total_forces=None):
    all_verts, all_polys, cell_gids = [], [], []
    voff = 0
    for gids, dplot in zip(diag["owned_global_ids"], diag["diag_plot"]):
        gids = np.asarray(gids, dtype=int)
        verts = np.asarray(dplot["vertices"])
        for li, gi in enumerate(gids):
            if gi < N:
                all_polys.append(np.asarray(dplot["regions"][li], dtype=int) + voff)
                cell_gids.append(gi)
        all_verts.append(verts)
        voff += len(verts)

    sort = np.argsort(cell_gids)
    cids = [cell_gids[i] for i in sort]
    verts3 = np.column_stack([np.vstack(all_verts), np.zeros(voff)])

    faces = []
    for i in sort:
        p = all_polys[i]
        faces += [len(p)] + p.tolist()

    mesh = pv.PolyData(verts3, faces=np.array(faces))
    fe = diag["forces"][:N][cids]
    ft = total_forces[cids] if total_forces is not None else fe
    mesh.cell_data["area"]          = diag["areas"][:N][cids]
    mesh.cell_data["perimeter"]     = diag["perimeters"][:N][cids]
    mesh.cell_data["elastic_force"] = np.column_stack([fe, np.zeros(len(cids))])
    mesh.cell_data["total_force"]   = np.column_stack([ft, np.zeros(len(cids))])
    mesh.cell_data["cell_center"]   = np.column_stack([pts_N[cids], np.zeros(len(cids))])
    mesh.field_data["step"]         = np.array([step])
    mesh.save(filename)


# Function to implement periodic boundary conditions in both X and Y directions
def tile_pbc_xy(pts, Lx, Ly, r):
    """Periodic Boundary Tiling for X and Y (8 neighbours + self)"""
    x, y = pts[:, 0], pts[:, 1]
    tx = min(4.01 * r, Lx)
    ty = min(4.01 * r, Ly)

    nl = x <= tx;          nr = x >= (Lx - tx)
    nb = y <= ty;          nt = y >= (Ly - ty)

    out = [pts]
    if np.any(nl):  p = pts[nl].copy();        p[:, 0] += Lx;                  out.append(p)
    if np.any(nr):  p = pts[nr].copy();        p[:, 0] -= Lx;                  out.append(p)
    if np.any(nb):  p = pts[nb].copy();        p[:, 1] += Ly;                  out.append(p)
    if np.any(nt):  p = pts[nt].copy();        p[:, 1] -= Ly;                  out.append(p)
    if np.any(nl & nb): p = pts[nl & nb].copy(); p[:, 0] += Lx; p[:, 1] += Ly; out.append(p)
    if np.any(nl & nt): p = pts[nl & nt].copy(); p[:, 0] += Lx; p[:, 1] -= Ly; out.append(p)
    if np.any(nr & nb): p = pts[nr & nb].copy(); p[:, 0] -= Lx; p[:, 1] += Ly; out.append(p)
    if np.any(nr & nt): p = pts[nr & nt].copy(); p[:, 0] -= Lx; p[:, 1] -= Ly; out.append(p)

    return np.vstack(out)


if __name__ == '__main__':

    radius = 1.0                   # Maximal cell radius
    mu = 1.0                       # Mobility
    dt = 0.005                     # Time step
    flow_force = 1.5               # Driving force magnitude
    Lx = 120.0                     # Visualization Box size X
    Ly = 60.0                      # Box size Y (Lateral PBC)

    #  Obstacle
    obs_center = np.array([50.0, Ly / 2])
    obs_radius = 5.0
    obs_stiffness = 50.0
    #  Simulation steps
    steps = 12000

    #  Tissuse parameters
    target_p0 = 3.8
    A0 = np.pi * radius ** 2
    P0 = target_p0 * np.sqrt(A0)

    phys = afv.PhysicalParams(
        r=radius,
        A0=A0,
        P0=P0,
        KA=1.0,
        KP=1.0,
        Lambda=0.1
    )

    # To check number of CPU cores available for multiprocessing
    print(f"CPU cores available: {multiprocessing.cpu_count()}")
    print(f"radius = {radius:.4f}, A0 = {A0:.4f}, P0 = {P0:.4f}, p0 = {target_p0:2f}")

    #  Initialization two rectangular partitions flanking the obstacle
    np.random.seed(42)
    gap         = 4 * radius                            # 2 cell-diameter clearance on each side
    x_left_max  = obs_center[0] - obs_radius - gap      # right edge of left block  (= 43.0)
    x_right_min = obs_center[0] + obs_radius + gap      # left edge of right block  (= 57.0)

    density = 750.0 / (30.0 * Ly)                      # target cells per unit area
    N_left  = round(density * x_left_max * Ly)
    N_right = round(density * (Lx - x_right_min) * Ly)
    N = N_left + N_right

    left_pts  = np.random.rand(N_left,  2) * np.array([x_left_max,           Ly])
    right_pts = np.random.rand(N_right, 2) * np.array([Lx - x_right_min,     Ly]) \
                + np.array([x_right_min, 0.0])
    pts = np.vstack([left_pts, right_pts])

    pts_pbc = tile_pbc_xy(pts, Lx, Ly, radius)

    n_workers = multiprocessing.cpu_count()
    grid_shape = (4, 3)
    sim = afv.ParallelFiniteVoronoiSimulator(pts_pbc, phys, grid_shape=grid_shape, n_workers=n_workers)

    with sim:
        #  Export: Unrelaxed Initial State
        diag_unrelaxed = sim.build(plot_mode=True)
        write_vtp("initial_unrelaxed.vtp", diag_unrelaxed, N, pts, -500)
        print("Saved: initial_unrelaxed.vtp")

        #  Relaxation  (inside context: workers created once, reused every step)
        print("Relaxing initial configuration...")
        for _ in tqdm.tqdm(range(500), desc="Relaxation"):
            diag = sim.build()
            forces = diag["forces"][:N]
            pts += mu * forces * dt
            pts[:, 0] %= Lx
            pts[:, 1] %= Ly
            pts_pbc = tile_pbc_xy(pts, Lx, Ly, radius)
            sim.update_positions(pts_pbc)
        #  Export: Relaxed State
        diag = sim.build(plot_mode=True)
        write_vtp("initial_relaxed.vtp", diag, N, pts, 0)
        print("Saved: initial_relaxed.vtp")

        trajectories = []
        os.makedirs("vtk_frames", exist_ok=True)
        print("Running active dynamics & exporting VTK frames...")
        save_interval = 40
        frame = 0

        for step in tqdm.tqdm(range(steps), desc="Flow simulation"):
            plot_this_step = (step % save_interval == 0)
            diag = sim.build(plot_mode=plot_this_step)

            forces = diag["forces"][:N]

            driving = np.zeros_like(forces)
            driving[:, 0] = flow_force

            # Obstacle repulsion
            dist_vec = pts - obs_center
            dx = dist_vec[:, 0]
            dy = dist_vec[:, 1]
            dx -= Lx * np.round(dx / Lx)   # X wrapping
            dy -= Ly * np.round(dy / Ly)    # Y wrapping
            dist = np.sqrt(dx ** 2 + dy ** 2)
            dist_vec_mic = np.column_stack((dx, dy))

            overlap = obs_radius + radius - dist
            repulsive_mag = np.where(overlap > 0, obs_stiffness * overlap, 0.0)
            repulsive_forces = (dist_vec_mic / (dist[:, None] + 1e-8)) * repulsive_mag[:, None]

            total_forces = forces + driving + repulsive_forces

            #  VTK Export
            if plot_this_step:
                write_vtp(f"vtk_frames/frame_{frame:04d}.vtp", diag, N, pts, step, total_forces)
                trajectories.append(pts[:N].copy())
                frame += 1

            pts += mu * total_forces * dt
            pts[:, 0] %= Lx
            pts[:, 1] %= Ly
            pts_pbc = tile_pbc_xy(pts, Lx, Ly, radius)
            sim.update_positions(pts_pbc)

        trajectories = np.array(trajectories)
        np.save("trajectories.npy", trajectories)


    fig_traj, ax_traj = plt.subplots(figsize=(20, 20))

    for i in range (N):
        ax_traj.plot(trajectories[:, i, 0], trajectories[:, i, 1], color = 'blue', alpha=0.3, linewidth= 1.0)
    circle1 = plt.Circle(obs_center, obs_radius, color='red', fill=True, alpha=0.5)
    ax_traj.add_patch(circle1)
    ax_traj.set_title("Trajectories")
    ax_traj.set_xlim(0, Lx)
    ax_traj.set_ylim(0, Ly)
    ax_traj.set_aspect('equal')
    plt.savefig("trajectories.png", bbox_inches='tight', dpi=100)
    plt.close(fig_traj)
    print("Saved: trajectories.png")
