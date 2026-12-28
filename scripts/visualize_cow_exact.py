from pathlib import Path
import numpy as np
import pyvista as pv

ROOT = Path("/home/bgkang/Projects/fumo_aero")
RENDERS = ROOT / "renders"
pv.OFF_SCREEN = True

reader = pv.POpenFOAMReader(str(ROOT / "case.foam"))
reader.set_active_time_value(reader.time_values[-1])
raw = reader.read()["internalMesh"].cell_data_to_point_data()
u_pts = raw.point_data["U"].copy()
raw.clear_data()
raw.point_data["U"] = u_pts

# Resample onto a clean uniform 3D Cartesian grid to eliminate snappyHexMesh hanging-node artifacts
nx, ny, nz = 110, 56, 56
xmin, xmax = -0.26, 0.56
ymin, ymax = -0.18, 0.18
zmin, zmax = 0.0, 0.36
grid = pv.ImageData(
    dimensions=(nx, ny, nz),
    spacing=((xmax - xmin) / (nx - 1), (ymax - ymin) / (ny - 1), (zmax - zmin) / (nz - 1)),
    origin=(xmin, ymin, zmin),
)
sampled = grid.sample(raw)
U_grid = sampled.point_data["U"].reshape((nz, ny, nx, 3))  # VTK Fortran-order (x fastest, z slowest)

# Simple, rock-solid RK4 integrator directly on the uniform Cartesian grid
def interp_u(pts):
    # pts: (M, 3)
    fx = (pts[:, 0] - xmin) / (xmax - xmin) * (nx - 1)
    fy = (pts[:, 1] - ymin) / (ymax - ymin) * (ny - 1)
    fz = (pts[:, 2] - zmin) / (zmax - zmin) * (nz - 1)
    in_b = (fx >= 0) & (fx <= nx - 1.001) & (fy >= 0) & (fy <= ny - 1.001) & (fz >= 0) & (fz <= nz - 1.001)
    out = np.zeros_like(pts)
    if not np.any(in_b):
        return out, in_b
    x0 = np.floor(fx[in_b]).astype(int)
    y0 = np.floor(fy[in_b]).astype(int)
    z0 = np.floor(fz[in_b]).astype(int)
    dx = (fx[in_b] - x0)[:, None]
    dy = (fy[in_b] - y0)[:, None]
    dz = (fz[in_b] - z0)[:, None]
    c000 = U_grid[z0, y0, x0]
    c100 = U_grid[z0, y0, x0 + 1]
    c010 = U_grid[z0, y0 + 1, x0]
    c110 = U_grid[z0, y0 + 1, x0 + 1]
    c001 = U_grid[z0 + 1, y0, x0]
    c101 = U_grid[z0 + 1, y0, x0 + 1]
    c011 = U_grid[z0 + 1, y0 + 1, x0]
    c111 = U_grid[z0 + 1, y0 + 1, x0 + 1]
    c00 = c000 * (1 - dx) + c100 * dx
    c10 = c010 * (1 - dx) + c110 * dx
    c01 = c001 * (1 - dx) + c101 * dx
    c11 = c011 * (1 - dx) + c111 * dx
    c0 = c00 * (1 - dy) + c10 * dy
    c1 = c01 * (1 - dy) + c11 * dy
    out[in_b] = c0 * (1 - dz) + c1 * dz
    return out, in_b

# Dense upstream seed grid (Cow image style: silky parallel ribbons curving smoothly around Cirno!)
ys = np.linspace(-0.085, 0.085, 11)
zs = np.linspace(0.012, 0.255, 38)
yy, zz = np.meshgrid(ys, zs)
seeds = np.column_stack([np.full(yy.size, -0.24), yy.ravel(), zz.ravel()])

dt = 0.00025  # ~5 mm per step at 20 m/s
n_steps = 180
traj = np.zeros((n_steps, len(seeds), 3), dtype=np.float32)
speeds = np.zeros((n_steps, len(seeds)), dtype=np.float32)
alive = np.ones(len(seeds), dtype=bool)
p = seeds.copy()

for s in range(n_steps):
    traj[s] = p
    k1, ok1 = interp_u(p)
    sp = np.linalg.norm(k1, axis=1)
    speeds[s] = sp
    alive &= ok1 & (sp > 0.4)
    k2, _ = interp_u(p + 0.5 * dt * k1)
    k3, _ = interp_u(p + 0.5 * dt * k2)
    k4, _ = interp_u(p + dt * k3)
    step = (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    p = np.where(alive[:, None], p + step, p)

# Build clean PyVista MultiBlock/PolyData lines
all_pts = []
all_lines = []
all_spd = []
offset = 0
for i in range(len(seeds)):
    # Stop at first point that stops moving
    d = np.linalg.norm(np.diff(traj[:, i, :], axis=0), axis=1)
    end = np.argmax(d < 1e-5) + 1 if np.any(d < 1e-5) else n_steps
    if end < 4:
        continue
    pts_i = traj[:end, i, :]
    all_pts.append(pts_i)
    all_spd.append(speeds[:end, i])
    all_lines.append(np.concatenate([[end], np.arange(offset, offset + end)]))
    offset += end

poly = pv.PolyData(np.vstack(all_pts), lines=np.concatenate(all_lines))
poly.point_data["U_mag"] = np.concatenate(all_spd)
print(f"Pure RK4 streamlines: {len(all_lines)} ribbons, {poly.n_points} points")

fumo = pv.read(str(ROOT / "model/cirno_aligned.obj"))
tex = pv.read_texture(str(ROOT / "model/source/cirno_low_u1_v1.jpg"))

for name, cam, parallel in [
    ("cirno_streamlines.png", [(0.16, -0.82, 0.14), (0.16, 0.0, 0.135), (0.0, 0.0, 1.0)], True),
    ("cirno_streamlines_front.png", [(-0.48, -0.40, 0.20), (0.08, 0.0, 0.11), (0.0, 0.0, 1.0)], False),
]:
    pl = pv.Plotter(off_screen=True, window_size=(1400, 900))
    pl.set_background("black")
    pl.add_mesh(fumo, texture=tex, color="white", smooth_shading=True)
    pl.add_mesh(
        poly,
        scalars="U_mag",
        cmap="jet",
        clim=(0.0, 26.0),
        line_width=1.2,
        opacity=0.62,
        show_scalar_bar=True,
        scalar_bar_args={
            "title": "|U| (m/s)",
            "color": "white",
            "vertical": True,
            "position_x": 0.90,
            "position_y": 0.18,
            "height": 0.64,
        },
    )
    pl.camera_position = cam
    if parallel:
        pl.camera.parallel_projection = True
        pl.camera.parallel_scale = 0.20
    pl.screenshot(str(RENDERS / name))
    pl.close()
    print("Saved:", RENDERS / name)
