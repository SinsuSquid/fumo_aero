# Aerodynamic Characterization of a Seated Plush Specimen (`fumo_aero`)

![Animated Velocity-Colored Streamlines](renders/cirno_streamlines.gif)

**[360° Orbit Animation (YouTube, 1080p)](https://youtu.be/3UEXPN1tkU8)**

Steady-state incompressible Reynolds-Averaged Navier–Stokes (RANS) investigation of external airflow around a 3D-scanned **Cirno Fumo** plush geometry, performed with **OpenFOAM v2512** (`simpleFoam`, $k\text{-}\omega$ SST turbulence closure) and post-processed in **PyVista**.

| Centerline Velocity Magnitude ($\lvert U \rvert$) Slice | 3D Streamlines (Front 3/4 View) |
| :---: | :---: |
| ![Velocity Slice](renders/cirno_velocity_slice.png) | ![Streamlines Front](renders/cirno_streamlines_front.png) |

| 3D Streamlines (Side Profile) | Scanned Specimen Geometry (Front & 3/4 Views) |
| :---: | :---: |
| ![Streamlines Side](renders/cirno_streamlines.png) | ![Specimen Preview](renders/cirno_preview.png) |

---

## Summary of Aerodynamic Coefficients

Converged steady-state force and moment coefficients evaluated over `400` SIMPLE iterations at freestream velocity $U_\infty = 20.0\text{ m/s}$ ($\text{Re} \approx 2.67 \times 10^5$ based on specimen height):

| Coefficient | Total | Pressure Component | Viscous Component |
| :--- | :---: | :---: | :---: |
| **Drag ($C_d$)** | **0.7686** | 0.7655 | 0.0030 |
| **Lift ($C_l$)** | **0.0032** | 0.0031 | 0.0001 |
| **Pitching Moment ($C_{m,\text{pitch}}$)** | **-0.0703** | -0.0699 | -0.0003 |
| **Side Force ($C_s$)** | **-0.0248** | -0.0251 | 0.0002 |

Pressure forces account for **99.6%** of total streamwise drag, consistent with a bluff geometry exhibiting early flow separation behind the cranial and ribbon regions and a large low-velocity recirculation wake.

---

## Reference Parameters & Domain Setup

| Parameter | Value |
| :--- | :--- |
| Specimen height ($l_{\text{ref}}$) | `0.2000 m` |
| Specimen width ($\Delta y$) | `0.1524 m` |
| Specimen depth ($\Delta x$) | `0.1467 m` |
| Projected frontal area ($A_{\text{ref}}$) | `0.02293 m²` |
| Freestream velocity ($U_\infty$) | `(20.0, 0, 0) m/s` (facing into `-X`) |
| Air density ($\rho_\infty$) | `1.225 kg/m³` |
| Kinematic viscosity ($\nu$) | `1.5 × 10⁻⁵ m²/s` |
| Center of rotation (`CofR`) | `(0, 0, 0.10) m` |

- **Computational domain (`blockMesh`)**: $X \in [-0.8, 2.0]\text{ m}$, $Y \in [-0.6, 0.6]\text{ m}$, $Z \in [0.0, 1.0]\text{ m}$ (`56 × 24 × 20` background cells).
- **Surface meshing (`snappyHexMesh`)**: Level `(3, 4)` surface refinement, level `4` feature refinement (`surfaceFeatureExtract`), and a wake refinement box spanning `[-0.18, 0.85] × [-0.22, 0.22] × [0.0, 0.36] m` at level `2`. Final mesh size: **`181,535` cells**.
- **Boundary conditions**: Uniform velocity inlet (`20 m/s`), zero-pressure outlet with `inletOutlet` velocity, `noSlip` floor and specimen walls with standard wall functions (`nutkWallFunction`, `kqRWallFunction`, `omegaWallFunction`), and `slip` top and lateral boundaries.
- **Discretization & solver**: `simpleFoam`, $k\text{-}\omega$ SST turbulence model, `bounded Gauss linearUpwind` convection for `U`, `GAMG` for pressure, `smoothSolver` (`symGaussSeidel`) for `U`, `k`, and `omega`.

---

## Geometry Preparation & Visualization

- **Geometry preparation**: The raw scan (`cirno_low.obj`, `10,000` faces) was rotated `+35°` about `+Z` to face `-X`, translated to sit on `z = 0`, scaled to `0.20 m` height, repaired via hole filling (`10,924` faces), and exported to `constant/triSurface/cirno.stl`.
- **Streamline integration (`scripts/visualize_cow_exact.py`, `scripts/animate_streamlines.py`)**: To avoid interpolation artifacts across hanging-node polyhedral interfaces in `snappyHexMesh`, the converged velocity field `U` is resampled onto a uniform `110 × 56 × 56` Cartesian grid spanning `[-0.26, 0.56] × [-0.18, 0.18] × [0.0, 0.36] m`, and `418` streamlines are integrated with fourth-order Runge–Kutta (`RK4`).
- **Slice rendering (`scripts/visualize_fumo.py`)**: Centerline symmetry slice (`y = 0`) rendered from point-interpolated velocity magnitude (`cell_data_to_point_data()`).

---

## Reproduction

```bash
# Run meshing and steady-state solve in the official OpenCFD container
podman run --rm --user 0:0 \
  -v "$PWD:/case:Z" -w /case \
  docker.io/opencfd/openfoam-default:latest \
  bash -c "cd /case && blockMesh && surfaceFeatureExtract && snappyHexMesh -overwrite && checkMesh && simpleFoam"

# Generate visualization assets (Python 3.12 with pyvista, trimesh, networkx, numpy, pillow)
touch case.foam
.venv/bin/python scripts/visualize_fumo.py
.venv/bin/python scripts/visualize_cow_exact.py
.venv/bin/python scripts/animate_streamlines.py
```

---

## Credits & Attribution

- **3D Scan**: [Project Cirno Fumo 3D Scan](https://sketchfab.com/3d-models/project-cirno-fumo-3d-scan-efd2a7f4dbf048c1a18438db7f86c4b9) on Sketchfab
- **Reference Case**: Derived from [`SinsuSquid/blahaj_aero`](https://github.com/SinsuSquid/blahaj_aero)
