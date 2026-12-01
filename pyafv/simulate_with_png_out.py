import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
from matplotlib.collections import PatchCollection
import tqdm
import pyafv as afv
import os
import multiprocessing


def write_png(filename, diag, N, pts_N, step, obs_center, obs_radius, Lx, Ly, A0, total_forces=None):
    fig, ax = plt.subplots(figsize=(12, 6))

    patches, colors = [], []
    for gids, dplot in zip(diag["owned_global_ids"], diag["diag_plot"]):
        gids = np.asarray(gids, dtype=int)
        verts = np.asarray(dplot["vertices"])
        areas = diag["areas"]
        for li, gi in enumerate(gids):
            if gi < N:
                idx = np.asarray(dplot["regions"][li], dtype=int)
                patches.append(Polygon(verts[idx], closed=True))
                colors.append(areas[gi] / A0)

    pc = PatchCollection(patches, array=np.array(colors), cmap='RdBu_r',
                         clim=(0.6, 1.4), linewidths=0.3, edgecolors='white')
    ax.add_collection(pc)
    plt.colorbar(pc, ax=ax, label='Area / A₀', fraction=0.02, pad=0.01)

    circle = Circle(obs_center, obs_radius, color='#444', zorder=5)
    ax.add_patch(circle)

    ax.set_xlim(0, Lx)
    ax.set_ylim(0, Ly)
    ax.set_aspect('equal')
    ax.set_title(f"step {step}", fontsize=9)
    ax.axis('off')
    fig.tight_layout()
    plt.savefig(filename, dpi=100, bbox_inches='tight')
    plt.close(fig)


def tile_pbc_xy(pts, Lx, Ly, r):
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

    radius = 1.0
    mu = 1.0
    dt = 0.005
    flow_force = 1.5
    Lx = 120.0
    Ly = 60.0

    obs_center = np.array([50.0, Ly / 2])
    obs_radius = 5.0
    obs_stiffness = 50.0
    steps = 12000

    target_p0 = 3.84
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

    print(f"CPU cores available: {multiprocessing.cpu_count()}")
    print(f"radius = {radius:.4f}, A0 = {A0:.4f}, P0 = {P0:.4f}, p0 = {target_p0:.2f}")

    np.random.seed(42)
    N = round(1000 * (Lx / 30.0))
    excl_r = obs_radius + 2 * radius
    pts_list = []
    while len(pts_list) < N:
        p = np.random.rand(2) * np.array([Lx, Ly])
        d = p - obs_center
        d[0] -= Lx * np.round(d[0] / Lx)
        d[1] -= Ly * np.round(d[1] / Ly)
        if np.linalg.norm(d) >= excl_r:
            pts_list.append(p)
    pts = np.array(pts_list)

    pts_pbc = tile_pbc_xy(pts, Lx, Ly, radius)

    n_workers = multiprocessing.cpu_count()
    grid_shape = (4, 3)
    sim = afv.ParallelFiniteVoronoiSimulator(pts_pbc, phys, grid_shape=grid_shape, n_workers=n_workers)

    with sim:
        print("Relaxing initial configuration...")
        for _ in tqdm.tqdm(range(500), desc="Relaxation"):
            diag = sim.build()
            forces = diag["forces"][:N]
            pts += mu * forces * dt
            pts[:, 0] %= Lx
            pts[:, 1] %= Ly
            pts_pbc = tile_pbc_xy(pts, Lx, Ly, radius)
            sim.update_positions(pts_pbc)

        trajectories = []
        os.makedirs("png_frames", exist_ok=True)
        print("Running active dynamics & exporting PNG frames...")
        save_interval = 40
        frame = 0

        for step in tqdm.tqdm(range(steps), desc="Flow simulation"):
            plot_this_step = (step % save_interval == 0)
            diag = sim.build(plot_mode=plot_this_step)

            forces = diag["forces"][:N]

            driving = np.zeros_like(forces)
            driving[:, 0] = flow_force

            dist_vec = pts - obs_center
            dx = dist_vec[:, 0]
            dy = dist_vec[:, 1]
            dx -= Lx * np.round(dx / Lx)
            dy -= Ly * np.round(dy / Ly)
            dist = np.sqrt(dx ** 2 + dy ** 2)
            dist_vec_mic = np.column_stack((dx, dy))

            overlap = obs_radius + radius - dist
            repulsive_mag = np.where(overlap > 0, obs_stiffness * overlap, 0.0)
            repulsive_forces = (dist_vec_mic / (dist[:, None] + 1e-8)) * repulsive_mag[:, None]

            total_forces = forces + driving + repulsive_forces

            if plot_this_step:
                write_png(
                    f"png_frames/frame_{frame:04d}.png",
                    diag, N, pts, step,
                    obs_center, obs_radius, Lx, Ly, A0,
                    total_forces
                )
                trajectories.append(pts[:N].copy())
                frame += 1

            pts += mu * total_forces * dt
            pts[:, 0] %= Lx
            pts[:, 1] %= Ly
            pts_pbc = tile_pbc_xy(pts, Lx, Ly, radius)
            sim.update_positions(pts_pbc)

        trajectories = np.array(trajectories)
        np.save("trajectories.npy", trajectories)

    fig_traj, ax_traj = plt.subplots(figsize=(20, 10))
    for i in range(N):
        ax_traj.plot(trajectories[:, i, 0], trajectories[:, i, 1],
                     color='blue', alpha=0.3, linewidth=0.8)
    circle1 = Circle(obs_center, obs_radius, color='red', fill=True, alpha=0.5)
    ax_traj.add_patch(circle1)
    ax_traj.set_title("Trajectories")
    ax_traj.set_xlim(0, Lx)
    ax_traj.set_ylim(0, Ly)
    ax_traj.set_aspect('equal')
    plt.savefig("trajectories.png", bbox_inches='tight', dpi=100)
    plt.close(fig_traj)
    print("Saved: trajectories.png")
