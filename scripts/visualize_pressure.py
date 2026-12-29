from pathlib import Path
import numpy as np
import pyvista as pv

ROOT = Path("/home/bgkang/Projects/fumo_aero")
RENDERS = ROOT / "renders"
RENDERS.mkdir(parents=True, exist_ok=True)
pv.OFF_SCREEN = True

reader = pv.POpenFOAMReader(str(ROOT / "case.foam"))
reader.set_active_time_value(reader.time_values[-1])
data = reader.read()

internal = data["internalMesh"].cell_data_to_point_data()
p_pts = internal.point_data["p"].copy()
internal.clear_data()
internal.point_data["p"] = p_pts

fumo = pv.read(str(ROOT / "model/cirno_aligned.obj"))
tex = pv.read_texture(str(ROOT / "model/source/cirno_low_u1_v1.jpg"))

fumo_n = fumo.compute_normals(auto_orient_normals=True, consistent_normals=True)
probe = fumo.copy()
probe.points = fumo_n.points + 0.003 * fumo_n.point_data["Normals"]
sampled_vals = probe.sample(internal)

u_inf = 20.0
cp = sampled_vals.point_data["p"] / (0.5 * u_inf * u_inf)

# Slightly lifted translucent Cp shell so the original Fumo texture shows cleanly underneath
overlay = fumo.copy()
overlay.points = fumo_n.points + 0.0005 * fumo_n.point_data["Normals"]
overlay.point_data["Cp"] = cp
print(f"Surface Cp range: {cp.min():.3f} .. {cp.max():.3f}")

scalar_bar_args = {
    "title": "Cp",
    "color": "white",
    "vertical": True,
    "position_x": 0.90,
    "position_y": 0.20,
    "height": 0.60,
}

pl = pv.Plotter(shape=(1, 2), off_screen=True, window_size=(1500, 760))
views = [
    (0, "Anterior (Stagnation Zone)", [(-0.40, -0.34, 0.20), (0.0, 0.0, 0.105), (0.0, 0.0, 1.0)]),
    (1, "Posterior (Low-Pressure Wake)", [(0.38, 0.34, 0.22), (0.0, 0.0, 0.105), (0.0, 0.0, 1.0)]),
]
for col, title, cam in views:
    pl.subplot(0, col)
    pl.set_background("#0b0b12")
    pl.add_mesh(fumo, texture=tex, color="white", smooth_shading=True)
    pl.add_mesh(
        overlay,
        scalars="Cp",
        cmap="coolwarm",
        clim=(-0.9, 1.0),
        opacity=0.72,
        smooth_shading=True,
        show_scalar_bar=(col == 1),
        scalar_bar_args=scalar_bar_args,
    )
    pl.add_text(title, font_size=12, color="white")
    pl.camera_position = cam

out_path = RENDERS / "cirno_pressure_map.png"
pl.screenshot(str(out_path))
pl.close()
print("Saved:", out_path)
