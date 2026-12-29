# Aerodynamic Characterization of a Fluid-mechanics Unified Model Object (FUMO)

![Animated Velocity-Colored Streamlines](renders/cirno_streamlines.gif)

**[360° Orbit Animation (YouTube, 1080p)](https://youtu.be/3UEXPN1tkU8)**

Steady-state incompressible Reynolds-Averaged Navier–Stokes (RANS) investigation of external airflow around a 3D-scanned **Cirno Fumo** plush geometry, performed with **OpenFOAM v2512** (`simpleFoam`, $k\text{-}\omega$ SST turbulence closure) and post-processed in **PyVista**.

| Figure | Description |
| :---: | :--- |
| ![Specimen Preview](renders/cirno_preview.png) | **Fig. 1.** *Unmodified reference surface geometry of the $0.20\text{ m}$ seated test specimen.* Multi-angle photometric scan prior to wind-tunnel alignment ($+35^\circ$ yaw adjustment about $+Z$, normalized to $z = 0$), preserving native surface-textile creases and decorative appendages relevant to bluff-body separation behavior. |
| ![Velocity Slice](renders/cirno_velocity_slice.png) | **Fig. 2.** *Symmetry-plane velocity magnitude ($\lvert U \rvert$) contour at $y = 0$.* Incoming freestream flow ($20.0\text{ m/s}$) decelerates abruptly against the anterior facial surface, establishing a prominent stagnation zone. Strong flow acceleration ($\lvert U \rvert \approx 26\text{ m/s}$) occurs directly over the crown and hair ribbon, followed by premature boundary-layer separation and an expansive low-velocity recirculation wake ($\lvert U \rvert < 5\text{ m/s}$) extending downstream beyond $2.5\,l_{\text{ref}}$. |
| ![Pressure Map](renders/cirno_pressure_map.png) | **Fig. 3.** *Surface pressure coefficient ($C_p = (p/\rho_\infty)/(\frac{1}{2}U_\infty^2)$) distribution sampled $3\text{ mm}$ off the specimen surface.* Anterior impingement exhibits a textbook stagnation maximum ($C_p \approx +1.04$) across the facial plane, torso, and footwear, while the entire posterior region rests inside a uniform negative-pressure suction wake ($C_p < 0$), visually accounting for the ⑨⑨.6% pressure-drag dominance. |
| ![Streamlines Front](renders/cirno_streamlines_front.png) | **Fig. 4.** *Three-dimensional streamline ensemble (`418` RK4 trajectories) colored by local speed.* Flow exhibits marked lateral and vertical deflection around the blunt cranial geometry, concentrating shear energy along the outer perimeter of the dorsal ribbon assembly. Notably, the specimen maintains zero measurable lift ($C_l = 0.0032$) and an entirely unperturbed demeanor under $72\text{ km/h}$ dynamic loading. |
| ![Streamlines Side](renders/cirno_streamlines.png) | **Fig. 5.** *Streamwise trajectory deflection along the specimen centerline.* Parallel freestream filaments compress rapidly upon encountering the leading edge before diverging over the high-curvature ribbon tip, producing an elevated shear layer that drives the dominant pressure-drag contribution (⑨⑨.6% of total $C_d = 0.7686$). Minimal underbody clearance suppresses ground-effect recovery beneath the seated base. |

---

## Summary of Aerodynamic Coefficients

Converged steady-state force and moment coefficients evaluated over `400` SIMPLE iterations at freestream velocity $U_\infty = 20.0\text{ m/s}$ ($\text{Re} \approx 2.67 \times 10^5$ based on specimen height):

| Coefficient | Total | Pressure Component | Viscous Component |
| :--- | :---: | :---: | :---: |
| **Drag ($C_d$)** | **0.7686** | 0.7655 | 0.0030 |
| **Lift ($C_l$)** | **0.0032** | 0.0031 | 0.0001 |
| **Pitching Moment ($C_{m,\text{pitch}}$)** | **-0.0703** | -0.06⑨⑨ | -0.0003 |
| **Side Force ($C_s$)** | **-0.0248** | -0.0251 | 0.0002 |

Pressure forces account for **⑨⑨.6%** of total streamwise drag, consistent with a bluff geometry exhibiting early flow separation behind the cranial and ribbon regions and a large low-velocity recirculation wake.

---

## Scientific Method

### 1. Governing Equations (Steady Incompressible RANS)

Airflow around the specimen is modeled as steady, incompressible, Newtonian flow at kinematic viscosity $\nu = 1.5 \times 10^{-5}\text{ m}^2/\text{s}$ and density $\rho_\infty = 1.225\text{ kg/m}^3$. The Reynolds-Averaged Navier–Stokes (RANS) continuity and momentum equations solved by `simpleFoam` are:

```math
\nabla \cdot \mathbf{U} = 0
```

```math
(\mathbf{U} \cdot \nabla)\mathbf{U} = -\nabla \tilde{p} + \nabla \cdot \left[(\nu + \nu_t)\left(\nabla \mathbf{U} + (\nabla \mathbf{U})^T\right)\right]
```

where $\mathbf{U}$ is the mean velocity vector, $\tilde{p} = p / \rho_\infty$ is kinematic pressure, and $\nu_t$ is the eddy viscosity predicted by the $k\text{-}\omega$ SST turbulence closure.

### 2. Dimensionless Parameters & Force Coefficients

With reference height $l_{\text{ref}} = 0.20\text{ m}$, freestream speed $U_\infty = 20.0\text{ m/s}$, and projected frontal area `0.022⑨3 m²`, the Reynolds number is:

```math
\text{Re} = \frac{U_\infty l_{\text{ref}}}{\nu} \approx 2.67 \times 10^5
```

Streamwise drag ($C_d$) and vertical lift ($C_l$) coefficients are computed by integrating pressure and viscous wall stresses over the specimen surface $S$:

```math
C_d = \frac{F_x}{\frac{1}{2}\rho_\infty U_\infty^2 A_{\text{ref}}}, \qquad C_l = \frac{F_z}{\frac{1}{2}\rho_\infty U_\infty^2 A_{\text{ref}}}
```

### 3. Streamline Integration (RK4 on Uniform Cartesian Grid)

To eliminate interpolation discontinuities across hanging-node polyhedral interfaces in `snappyHexMesh`, the converged velocity field $\mathbf{U}$ is resampled onto a uniform `110 × 56 × 56` Cartesian lattice. Each streamline trajectory $\mathbf{x}(t)$ satisfies $\frac{d\mathbf{x}}{dt} = \mathbf{U}(\mathbf{x})$ and is integrated using the classical fourth-order Runge–Kutta scheme ($\Delta t = 2.5 \times 10^{-4}\text{ s}$):

```math
\mathbf{x}_{n+1} = \mathbf{x}_n + \frac{\Delta t}{6}\left(\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4\right)
```

where $\mathbf{k}_1, \dots, \mathbf{k}_4$ are trilinearly interpolated velocity evaluations across the step interval.

---

## Reference Parameters & Domain Setup

| Parameter | Value |
| :--- | :--- |
| Specimen height ($l_{\text{ref}}$) | `0.2000 m` |
| Specimen width ($\Delta y$) | `0.1524 m` |
| Specimen depth ($\Delta x$) | `0.1467 m` |
| Projected frontal area ($A_{\text{ref}}$) | `0.022⑨3 m²` |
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

- **Geometry preparation**: The raw scan (`cirno_low.obj`, `10,000` faces) was rotated `+35°` about `+Z` to face `-X`, translated to sit on `z = 0`, scaled to `0.20 m` height, repaired via hole filling (`10,⑨24` faces), and exported to `constant/triSurface/cirno.stl`.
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

## Future Work

- **Hypersonic Regime ($\text{Ma} =$ ⑨)**: Compressible shock-capturing simulation via `rhoCentralFoam` to characterize detached bow-shock standoff distance, shock–ribbon interaction, and stagnation-point thermal loads on the specimen.

---

## Credits & Attribution

- **3D Scan**: [Project Cirno Fumo 3D Scan](https://sketchfab.com/3d-models/project-cirno-fumo-3d-scan-efd2a7f4dbf048c1a18438db7f86c4b9) on Sketchfab
- **Reference Case**: Derived from [`SinsuSquid/blahaj_aero`](https://github.com/SinsuSquid/blahaj_aero)
