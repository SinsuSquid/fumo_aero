from pathlib import Path
import subprocess
import numpy as np
import pyvista as pv

ROOT = Path("/home/bgkang/Projects/fumo_aero")
RENDERS = ROOT / "renders"
FRAMES_DIR = ROOT / "renders/_frames"
FRAMES_DIR.mkdir(parents=True, exist_ok=True)
pv.OFF_SCREEN = True

reader = pv.POpenFOAMReader(str(ROOT / "case.foam"))
reader.set_active_time_value(reader.time_values[-1])
raw = reader.read()["internalMesh"].cell_data_to_point_data()
u_pts = raw.point_data["U"].copy()
raw.clear_data()
raw.point_data["U"] = u_pts

nx, ny, nz = 110, 56, 56
xmin, xmax = -0.26, 0.56
ymin, ymax = -0.18, 0.18
zmin, zmax = 0.0, 0.36
grid = pv.ImageData(
    dimensions=(nx, ny, nz),
    spacing=((xmax - xmin) / (nx - 1), (ymax - ymin) / (ny - 1), (zmax - zmin) / (nz - 1)),
    origin=(xmin, ymin, zmin),
)
U_grid = grid.sample(raw).point_data["U"].reshape((nz, ny, nx, 3))

def interp_u(pts):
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
    c00 = U_grid[z0, y0, x0] * (1 - dx) + U_grid[z0, y0, x0 + 1] * dx
    c10 = U_grid[z0, y0 + 1, x0] * (1 - dx) + U_grid[z0, y0 + 1, x0 + 1] * dx
    c01 = U_grid[z0 + 1, y0, x0] * (1 - dx) + U_grid[z0 + 1, y0, x0 + 1] * dx
    c11 = U_grid[z0 + 1, y0 + 1, x0] * (1 - dx) + U_grid[z0 + 1, y0 + 1, x0 + 1] * dx
    c0 = c00 * (1 - dy) + c10 * dy
    c1 = c01 * (1 - dy) + c11 * dy
    out[in_b] = c0 * (1 - dz) + c1 * dz
    return out, in_b

ys = np.linspace(-0.085, 0.085, 11)
zs = np.linspace(0.012, 0.255, 36)
yy, zz = np.meshgrid(ys, zs)
seeds = np.column_stack([np.full(yy.size, -0.24), yy.ravel(), zz.ravel()])

dt = 0.00025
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
    p = np.where(alive[:, None], p + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4), p)

# Precompute valid trajectory lengths & staggered starting phases
valid = []
rng = np.random.default_rng(9)
for i in range(len(seeds)):
    d = np.linalg.norm(np.diff(traj[:, i, :], axis=0), axis=1)
    end = int(np.argmax(d < 1e-5)) + 1 if np.any(d < 1e-5) else n_steps
    if end >= 24:
        valid.append((traj[:end, i, :], speeds[:end, i], int(rng.integers(0, end))))

fumo = pv.read(str(ROOT / "model/cirno_aligned.obj"))
tex = pv.read_texture(str(ROOT / "model/source/cirno_low_u1_v1.jpg"))

n_frames = 60
seg_len = 24
cam = [(-0.48, -0.40, 0.20), (0.08, 0.0, 0.11), (0.0, 0.0, 1.0)]

# Subtle static background streamlines + bright animated flying rays on top
bg_pts, bg_lines, bg_spd, bg_off = [], [], [], 0
for pts_i, spd_i, _ in valid:
    m = len(pts_i)
    bg_pts.append(pts_i)
    bg_spd.append(spd_i)
    bg_lines.append(np.concatenate([[m], np.arange(bg_off, bg_off + m)]))
    bg_off += m
bg_poly = pv.PolyData(np.vstack(bg_pts), lines=np.concatenate(bg_lines))
bg_poly.point_data["U_mag"] = np.concatenate(bg_spd)

pl = pv.Plotter(off_screen=True, window_size=(960, 620))
pl.set_background("black")
pl.add_mesh(fumo, texture=tex, color="white", smooth_shading=True)
pl.add_mesh(bg_poly, scalars="U_mag", cmap="jet", clim=(0.0, 26.0), line_width=1.0, opacity=0.14, show_scalar_bar=False)
pl.camera_position = cam

ray_actor = None
for f_idx in range(n_frames):
    r_pts, r_lines, r_spd, r_off = [], [], [], 0
    for pts_i, spd_i, phase in valid:
        L = len(pts_i)
        # 2 seamless dashes per streamline moving along the arc
        step_shift = int(round((f_idx / n_frames) * L))
        for dash in (0, L // 2):
            start = (phase + step_shift + dash) % L
            end = start + seg_len
            if end <= L:
                seg_p = pts_i[start:end]
                seg_s = spd_i[start:end]
                m = len(seg_p)
                r_pts.append(seg_p)
                r_spd.append(seg_s)
                r_lines.append(np.concatenate([[m], np.arange(r_off, r_off + m)]))
                r_off += m
    if ray_actor is not None:
        pl.remove_actor(ray_actor)
    ray_poly = pv.PolyData(np.vstack(r_pts), lines=np.concatenate(r_lines))
    ray_poly.point_data["U_mag"] = np.concatenate(r_spd)
    ray_actor = pl.add_mesh(
        ray_poly,
        scalars="U_mag",
        cmap="jet",
        clim=(0.0, 26.0),
        line_width=2.2,
        opacity=0.92,
        show_scalar_bar=False,
    )
    pl.screenshot(str(FRAMES_DIR / f"frame_{f_idx:03d}.png"))
    if (f_idx + 1) % 15 == 0:
        print(f"Rendered {f_idx + 1}/{n_frames} frames", flush=True)

pl.close()

mp4_out = RENDERS / "cirno_streamlines.mp4"
gif_out = RENDERS / "cirno_streamlines.gif"
subprocess.run([
    "ffmpeg", "-y", "-loglevel", "error",
    "-framerate", "20", "-i", str(FRAMES_DIR / "frame_%03d.png"),
    "-c:v", "libopenh264", "-b:v", "3500k", "-pix_fmt", "yuv420p",
    "-movflags", "+faststart", str(mp4_out),
], check=True)
subprocess.run([
    "ffmpeg", "-y", "-loglevel", "error",
    "-framerate", "20", "-i", str(FRAMES_DIR / "frame_%03d.png"),
    "-vf", "scale=640:-1:flags=lanczos,split[s0][s1];[s0]palettegen[p];[s1][p]paletteuse",
    str(gif_out),
], check=True)
for fp in FRAMES_DIR.glob("*.png"):
    fp.unlink()
FRAMES_DIR.rmdir()
print("Saved:", mp4_out, gif_out)
