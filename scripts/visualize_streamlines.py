from pathlib import Path
import numpy as np
import pyvista as pv

ROOT = Path("/home/bgkang/Projects/fumo_aero")
RENDERS = ROOT / "renders"
pv.OFF_SCREEN = True

reader = pv.POpenFOAMReader(str(ROOT / "case.foam"))
reader.set_active_time_value(reader.time_values[-1])
internal = reader.read()["internalMesh"].cell_data_to_point_data()
u_pts = internal.point_data["U"].copy()
internal.clear_data()
internal.point_data["U"] = u_pts
internal.point_data["U_mag"] = np.linalg.norm(u_pts, axis=1)
internal.set_active_vectors("U", preference="point")

# 1. Clean upstream rake (forward only, avoids backward wild rays)
stream_list = []
for y_off in np.linspace(-0.04, 0.04, 5):
    s = internal.streamlines(
        vectors="U",
        pointa=(-0.22, y_off, 0.015),
        pointb=(-0.22, y_off, 0.255),
        n_points=42,
        integration_direction="forward",
        max_length=0.85,
        initial_step_length=0.25,
        min_step_length=0.05,
        max_step_length=0.5,
        step_unit="cl",
        max_steps=4500,
    )
    if s.n_points > 0:
        stream_list.append(s)

# 2. Compact wake recirculation seeds, clipped strictly behind Cirno to remove stray rays
wake_list = []
for y_off in (-0.015, 0.0, 0.015):
    wake_s = internal.streamlines(
        vectors="U",
        pointa=(0.13, y_off, 0.03),
        pointb=(0.35, y_off, 0.175),
        n_points=26,
        integration_direction="both",
        max_length=0.75,
        initial_step_length=0.25,
        min_step_length=0.05,
        max_step_length=0.5,
        step_unit="cl",
        max_steps=3500,
    )
    if wake_s.n_points > 0:
        wake_list.append(wake_s)

wake_all = wake_list[0].merge(wake_list[1:])
# Clip wake strictly inside the wake box so no wild rays shoot past Cirno's face/top
wake_clipped = wake_all.clip_box(bounds=(0.04, 0.52, -0.14, 0.14, 0.002, 0.26), invert=False)

all_parts = stream_list + ([wake_clipped] if wake_clipped.n_points > 0 else [])
streams = all_parts[0].merge(all_parts[1:])
streams.point_data["U_mag"] = np.linalg.norm(streams.point_data["U"], axis=1)
streams = streams.clip_box(bounds=(-0.23, 0.55, -0.16, 0.16, 0.002, 0.275), invert=False)
print("Cleaned streamlines:", streams.n_cells, "lines,", streams.n_points, "points")

fumo = pv.read(str(ROOT / "model/cirno_aligned.obj"))
tex = pv.read_texture(str(ROOT / "model/source/cirno_low_u1_v1.jpg"))

scalar_bar_args = {
    "title": "|U| (m/s)",
    "color": "white",
    "vertical": True,
    "position_x": 0.90,
    "position_y": 0.18,
    "height": 0.64,
}

# Side profile
pl = pv.Plotter(off_screen=True, window_size=(1400, 900))
pl.set_background("black")
pl.add_mesh(fumo, texture=tex, color="white", smooth_shading=True)
pl.add_mesh(
    streams,
    scalars="U_mag",
    cmap="jet",
    clim=(0.0, 26.0),
    line_width=1.5,
    opacity=0.72,
    show_scalar_bar=True,
    scalar_bar_args=scalar_bar_args,
)
pl.camera_position = [(0.16, -0.82, 0.14), (0.16, 0.0, 0.13), (0.0, 0.0, 1.0)]
pl.camera.parallel_projection = True
pl.camera.parallel_scale = 0.20
pl.screenshot(str(RENDERS / "cirno_streamlines.png"))
pl.close()

# Front 3/4 deadpan view
pl = pv.Plotter(off_screen=True, window_size=(1400, 900))
pl.set_background("black")
pl.add_mesh(fumo, texture=tex, color="white", smooth_shading=True)
pl.add_mesh(
    streams,
    scalars="U_mag",
    cmap="jet",
    clim=(0.0, 26.0),
    line_width=1.5,
    opacity=0.72,
    show_scalar_bar=True,
    scalar_bar_args=scalar_bar_args,
)
pl.camera_position = [(-0.42, -0.34, 0.22), (0.08, 0.0, 0.115), (0.0, 0.0, 1.0)]
pl.screenshot(str(RENDERS / "cirno_streamlines_front.png"))
pl.close()
print("Saved cleaned side & front 3/4 streamlines!")
