from pathlib import Path
import numpy as np
import pyvista as pv

ROOT = Path(__file__).resolve().parent.parent
RENDERS = ROOT / "renders"
RENDERS.mkdir(parents=True, exist_ok=True)

pv.OFF_SCREEN = True

# Load OpenFOAM results (latest converged time) and convert cell -> point data
reader = pv.POpenFOAMReader(str(ROOT / "case.foam"))
reader.set_active_time_value(reader.time_values[-1])
print("Loaded OpenFOAM time:", reader.time_values[-1])
data = reader.read()
internal = data["internalMesh"].cell_data_to_point_data()
internal.point_data["U_mag"] = np.linalg.norm(internal.point_data["U"], axis=1)
print("Internal mesh:", internal.n_cells, "cells, U_mag range:",
      f"{internal.point_data['U_mag'].min():.2f} .. {internal.point_data['U_mag'].max():.2f} m/s")

# Load textured Cirno Fumo aligned identically to constant/triSurface/cirno.stl
fumo = pv.read(str(ROOT / "model/cirno_aligned.obj"))
tex = pv.read_texture(str(ROOT / "model/source/cirno_low_u1_v1.jpg"))

# ---- SHOT 1: Centerline 2D Velocity Magnitude Slice (Cow image #2) ----
slc = internal.slice(normal=(0, 1, 0), origin=(0, 0, 0))
pl = pv.Plotter(off_screen=True, window_size=(1400, 900))
pl.set_background("#0b0b12")
pl.add_mesh(
    slc,
    scalars="U_mag",
    cmap="jet",
    clim=(0.0, 26.0),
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
pl.add_mesh(fumo, texture=tex, color="white", smooth_shading=True)
pl.camera_position = [(0.26, -0.95, 0.14), (0.26, 0.0, 0.14), (0.0, 0.0, 1.0)]
pl.camera.parallel_projection = True
pl.camera.parallel_scale = 0.23
out_slice = RENDERS / "cirno_velocity_slice.png"
pl.screenshot(str(out_slice))
pl.close()
print("Saved:", out_slice)

# ---- SHOT 2: Dense 3D Streamlines on Black Background (Cow image #1) ----
stream_list = []
for y_off in np.linspace(-0.045, 0.045, 5):
    s = internal.streamlines(
        vectors="U",
        pointa=(-0.22, y_off, 0.012),
        pointb=(-0.22, y_off, 0.245),
        n_points=65,
        integration_direction="forward",
        max_length=1.1,
        initial_step_length=0.004,
        max_steps=4000,
    )
    if s.n_points > 0:
        stream_list.append(s)
streams = stream_list[0].merge(stream_list[1:]) if len(stream_list) > 1 else stream_list[0]
streams["U_mag"] = np.linalg.norm(streams["U"], axis=1)
print("Streamlines:", streams.n_cells, "lines,", streams.n_points, "points")

pl = pv.Plotter(off_screen=True, window_size=(1400, 900))
pl.set_background("black")
pl.add_mesh(fumo, texture=tex, color="white", smooth_shading=True)
pl.add_mesh(
    streams,
    scalars="U_mag",
    cmap="jet",
    clim=(0.0, 26.0),
    line_width=1.4,
    opacity=0.65,
    show_scalar_bar=False,
)
pl.camera_position = [(0.16, -0.78, 0.14), (0.16, 0.0, 0.13), (0.0, 0.0, 1.0)]
pl.camera.parallel_projection = True
pl.camera.parallel_scale = 0.20
out_stream = RENDERS / "cirno_streamlines.png"
pl.screenshot(str(out_stream))
pl.close()
print("Saved:", out_stream)
