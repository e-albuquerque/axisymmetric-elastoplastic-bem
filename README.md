# Axisymmetric Elastoplastic BEM (`BEM-Axis-Elastoplastic`)

This repository contains a Fortran 90 implementation of the **Axisymmetric Elastoplastic Boundary Element Method (BEM)** in cylindrical meridian coordinates $`(r, z)`$, synthesizing:
1. **Axisymmetric Linear Elastic BEM** (`beacon-axis-bem`, based on **A. A. Becker, 1992**, *The Boundary Element Method in Engineering: A Complete Course*).
2. **Initial-Stress Elastoplastic Domain-Cell BEM** (`BEM2D-Elastoplasticity-ELQUABE`, based on **X.-W. Gao & T. G. Davies, 2002**, *Boundary Element Programming in Mechanics*).

The solver models three-dimensional axisymmetric elastic and elastoplastic bodies under arbitrary axisymmetric loading using 3-node continuous quadratic boundary elements (`line3`) and 6-node triangular (`triangle6`) or 8-node serendipity quadrilateral (`quad8`) meridian domain cells.

---

## 🚀 Key Features

1. **Axisymmetric Initial-Stress Elastoplastic Integral Equations**:
   - Solves the coupled axisymmetric boundary and interior Somigliana displacement/stress integral equations with meridian domain integrals of the 4-component initial plastic stress tensor $`\boldsymbol{\sigma}^p = [\sigma_{rr}^p,\, \sigma_{zz}^p,\, \tau_{rz}^p,\, \sigma_{\theta\theta}^p]^T`$:
     - Boundary system: $`\mathbf{A}_b \Delta \mathbf{X}_b = \mathbf{E}_b \Delta \boldsymbol{\sigma}^p`$
     - Interior displacements: $`\Delta \mathbf{u}_{\text{int}} = \mathbf{A}_u \Delta \mathbf{X}_b + \mathbf{E}_u \Delta \boldsymbol{\sigma}^p`$
     - Elastic stress predictor: $`\Delta \boldsymbol{\sigma}^e = \mathbf{A}_\sigma \Delta \mathbf{X}_b + \mathbf{E}_\sigma \Delta \boldsymbol{\sigma}^p`$
   - Explicitly includes the axisymmetric hoop coupling terms ($`\text{UXX}/r_q`$, $`\text{UYX}/r_q`$, and, normalized by $`2G = 1`$, $`\tilde{E}_{\theta\theta kl}^{\text{axi}} = (1+\nu)\,\tilde{E}_{rkl}^{\text{axi}}/r_p + \nu(\tilde{E}_{rrkl}^{\text{axi}} + \tilde{E}_{zzkl}^{\text{axi}})`$) derived from complete elliptic integrals of the first and second kinds ($`K(k), E(k)`$) and their exact derivatives with respect to $`(r_p, z_p)`$.
   - Eliminates boundary unknowns in memory via $`\mathbf{A}_c = \mathbf{A}_b^{-1} \mathbf{E}_b`$ (`SLNPD_MULTI` using LAPACK `DGESV`), forming the coupled plastic influence matrices $`\mathbf{E}_{ui} = \mathbf{E}_u + \mathbf{A}_u \mathbf{A}_c`$ and $`\mathbf{E} = \mathbf{E}_\sigma + \mathbf{A}_\sigma \mathbf{A}_c`$.

2. **Quadratic Meridian Domain Cells (`NODC = 6` and `NODC = 8`)**:
   - Supports **8-node serendipity quadrilateral cells (`quad8`)** and **6-node triangular cells (`triangle6`)** in the $`(r, z)`$ meridian plane with axisymmetric ring integration measure $`2\pi r_q \,\mathrm{d}r_q\,\mathrm{d}z_q`$.
   - **Regular & Nearly-Singular Cells (`ADAPTINT_CELL_AXI`)**: Distance-based adaptive Gauss–Legendre quadrature order selection (`CHOSEGP_1D`) with automatic uniform cell subdivision ($`N_{\text{sub},1} \times N_{\text{sub},2}`$).
   - **Singular Cells (`SIN_CELL_AXI` & `CELL_BOUND_2D`)**: Polar/Duffy sub-triangle coordinate transformation for weakly singular $`\tilde{E}_{ikl}^{\text{axi}}`$ kernels (`NTU = 4`) and strongly singular Cauchy principal value $`\tilde{E}_{ijkl}^{\text{axi}}`$ kernels (`NTU = 5`), paired with toroidal CPV subtraction $`(2\pi r_q \tilde{E}_{ijkl}^{\text{axi}} N_{\text{NCS}} - E_{ijkl}^{2\text{D}})`$, outer cell-side line integrals of $`E_{ijkl}^{2\text{D}}(\mathbf{r}\cdot\mathbf{n})\ln\rho`$, and analytical convective + initial-stress free terms $`F_{ijkl}^\sigma`$ (including $`F_{\theta\theta\theta\theta}^\sigma = -1`$).

3. **Natural Corner Traction Discontinuity & Axis of Revolution ($`r = 0`$) Handling**:
   - Retains element-wise boundary traction vectors `DFI(6*NE)` and explicit element connectivity `CONEC(NE, 3)`, naturally handling discontinuous tractions at geometric corners without duplicate boundary nodes.
   - Enforces exact radial symmetry ($`u_r = 0,\; \tau_{rz} = 0,\; \sigma_{rr} = \sigma_{\theta\theta}`$) and analytical $`r_p \to 0`$ kernel limits for nodes lying on the axis of revolution $`r = 0`$.

4. **General 3D Yield Criteria & Hardening Laws (`NSIG = 4`)**:
   - Built-in support for four classical yield criteria (`PL_FLOW`, `DF_DSIG`, `DF_MATRX`, `UPDATEV`):
     - `NCRIT = 1`: **Tresca**
     - `NCRIT = 2`: **von Mises**
     - `NCRIT = 3`: **Mohr–Coulomb**
     - `NCRIT = 4`: **Drucker–Prager**
   - Supports elastic–perfectly plastic materials, isotropic hardening (`HARDI`), kinematic hardening (`HARDK` with back-stress tensor `BACKS`), and mixed hardening (`EM`).

5. **OpenMP Parallelization & In-Memory LAPACK Linear Algebra**:
   - Boundary matrix assembly (`GHMATEQ`), internal point evaluation (`INTEREQ`), and meridian cell integration (`INT_CELL_AXI`) are parallelized with **OpenMP**.
   - Enforces **64-bit double precision** (`-fdefault-real-8`) and uses **LAPACK (`DGESV`)**.

---

## 📂 Project Structure

### Fortran Source Code
- [`main.f90`](main.f90): Main program entry point (`INPUTEQ` → `GHMATEQ` → `SLNPD` → `INTEREQ` → `NL_COEFS` → `NL_SOLVE` → `OUTPTEQ`).
- [`data_mod.f90`](data_mod.f90): Global variable declarations, boundary and cell connectivity arrays (`CONEC`, `LNDC`), elastoplastic state arrays (`ESTRS`, `BACKS`, `EPSTN`, `DFDS`), influence matrices, and dynamic memory allocation (`allocate_arrays`, `allocate_plastic_arrays`, `deallocate_arrays`).
- [`io_mod.f90`](io_mod.f90): Input/Output routines (`INPUTEQ`, `OUTPTEQ`), reading meridian $`(r, z)`$ boundary elements, internal points, quadratic cells (`NODC = 6` or `8`), and plasticity parameters, and exporting 6-column stress/strain files.
- [`assembly_mod.f90`](assembly_mod.f90):
  - Axisymmetric elliptic integrals & elastic boundary/interior kernels (`ELLIP_AXI`, `KARAX_AXI`, `KERAXI_AXI`, `DIFFAX_AXI`, `GHMATEQ`, `EXTINEQ`, `LOCINEQ`, `INTEREQ`, `SIGMAEQ`, `BSCOEF_AXI`, `PBSCOEF_AXI`).
  - Axisymmetric initial-stress domain cell integration (`NL_COEFS`, `INT_CELL_AXI`, `ADAPTINT_CELL_AXI`, `SIN_CELL_AXI`, `CELL_BOUND_2D`, `EVAL_KE_AXI`, `EVAL_KE_2D`).
  - Incremental-iterative elastoplastic solver (`NL_SOLVE`, `FORM_PLASTIC_MATRICES`, `P_M_ITER`, `SIG_SCALE`, `SIGCROSS`, `PL_FLOW`, `DF_DSIG`, `DF_MATRX`, `UPDATEV`).
- [`solver_mod.f90`](solver_mod.f90): LAPACK `DGESV` wrappers for single-RHS (`SLNPD`) and multi-RHS (`SLNPD_MULTI`) linear systems.

### Python Scripts, Build & Mesh Files
- [`input_data.py`](input_data.py): Problem configuration, elastic properties ($`E, \nu`$), meridian boundary conditions (`type_r`, `value_r`, `type_z`, `value_z`), and plasticity dictionary.
- [`preproc.py`](preproc.py): Gmsh `.msh` generator/reader (`quad8` and `triangle6`), cell connectivity mapper, boundary condition builder, `geometry.png` plotter, and `eq12cb.dat` writer.
- [`posproc.py`](posproc.py): Analytical Lamé–Hill elastoplastic cylinder validation, optional cross-comparison with 2D Plane-Strain BEM (`BEM2D-Elastoplasticity-ELQUABE`), VTK exporter (`resultado_axis_ep.vtk`), and meridian contour plotter (`result_plot.png`, `displacement_map.png`, `von_mises_map.png`, `plastic_strain_map.png`).
- [`Makefile`](Makefile) & [`build.bat`](build.bat): Build recipes for Linux/macOS/MSYS2 (`make`) and Windows (`build.bat`).
- [`requirements.txt`](requirements.txt): Python dependencies for pre- and post-processing.
- [`cilindro.geo`](cilindro.geo) / [`cilindro.msh`](cilindro.msh): Meridian cross-section ($`r \in [1.0, 1.5]\text{ m}`$, $`z \in [0.0, 0.25]\text{ m}`$) for the thick-walled cylinder under internal pressure.
- [`cilindro2.geo`](cilindro2.geo): Meridian cross-section ($`r \in [0.5, 1.5]\text{ m}`$, $`z \in [0.0, 1.0]\text{ m}`$) for a cylinder under uniaxial axial traction with isotropic hardening (`cilindro2.msh` is auto-generated by `preproc.py` when running Problem 2).

### Output Data Files
- [`eq12cb.out`](eq12cb.out): Formatted solver report (meridian mesh, boundary conditions, cell connectivity, plasticity convergence log, nodal displacements, tractions, 4 stress components + von Mises, and equivalent plastic strains).
- [`dpbou.dat`](dpbou.dat) / [`dpint.dat`](dpint.dat): Boundary and internal nodal displacements (`u_r`, `u_z`, `|u|`).
- [`stbou.dat`](stbou.dat) / [`stint.dat`](stint.dat): Boundary and internal nodal stresses and plastic strains in 6 columns (`sigma_rr`, `sigma_zz`, `sigma_rz`, `sigma_tt`, `sigma_vm`, `epstn`).
- [`resultado_axis_ep.vtk`](resultado_axis_ep.vtk): VTK unstructured grid with quadratic cells (`quad8` or `triangle6`) and nodal fields.

---

## ⚙️ Requirements, Compilation & Usage

### Requirements
- **GFortran** (GCC) with **OpenMP** (`libgomp`)
- **LAPACK** and **BLAS** libraries
- **Python 3** with the packages listed in [`requirements.txt`](requirements.txt) (`numpy`, `scipy`, `matplotlib`, `meshio`)

Install Python dependencies:
```bash
pip install -r requirements.txt
```

On Windows with MSYS2 (`UCRT64`), install the Fortran toolchain:
```bash
pacman -S mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-lapack mingw-w64-ucrt-x86_64-make
```

### 1. Build the Fortran Executable
On **Windows** (PowerShell / CMD):
```powershell
.\build.bat
```
On **Linux / macOS / MSYS2**:
```bash
make
```
Both compile `data_mod.f90`, `io_mod.f90`, `solver_mod.f90`, `assembly_mod.f90`, and `main.f90` with `-fopenmp -O3 -fdefault-real-8 -Wall -Wextra` and link against `-llapack -lblas` to generate `bem_axis_ep.exe` (Windows) or `bem_axis_ep` (Linux/macOS).

### 2. Run Pre-Processing, Solver, and Post-Processing
On **Windows**:
```powershell
python preproc.py
.\bem_axis_ep.exe
python posproc.py
```
On **Linux / macOS**:
```bash
python3 preproc.py
./bem_axis_ep
python3 posproc.py
```

---

## 📊 Benchmark Validation: Elastoplastic Thick-Walled Cylinder Under Internal Pressure

For an axisymmetric thick-walled cylinder ($`a = 1.0\text{ m}`$, $`b = 1.5\text{ m}`$, $`H = 0.25\text{ m}`$, $`E = 70\text{ GPa}`$, $`\nu = 0.3`$) subjected to internal pressure $`P = 10.0\text{ Pa}`$ under plane-strain axial confinement ($`u_z = 0,\; t_r = 0`$ on $`z = 0`$ and $`z = H`$) with a **von Mises** yield stress $`\sigma_Y = 24.0\text{ Pa}`$ (`NCRIT = 2`, elastic–perfectly plastic):

- **Analytical Elastic–Plastic Interface Radius (Lamé–Hill)**: $`c = 1.2015\text{ m}`$
- **Incremental-Iterative Convergence**: 18 load increments, converging in 3 iterations per increment ($`\text{RERR} < 3 \times 10^{-7} < \text{TOLER} = 10^{-5}`$)

| Field Quantity | `QUAD8` Meridian Mesh (`N=56, L=45, NCELL=24`) | `TRIANGLE6` Meridian Mesh (`N=56, L=69, NCELL=48`) |
| :--- | :---: | :---: |
| Radial Displacement $`u_r(r)`$ Relative $`L_2`$ Error | **0.48%** ($`4.75 \times 10^{-3}`$) | **0.37%** ($`3.69 \times 10^{-3}`$) |
| Radial Stress $`\sigma_{rr}(r)`$ Relative $`L_2`$ Error | **0.27%** ($`2.72 \times 10^{-3}`$) | **0.30%** ($`2.96 \times 10^{-3}`$) |
| Hoop Stress $`\sigma_{\theta\theta}(r)`$ Relative $`L_2`$ Error | **0.59%** ($`5.87 \times 10^{-3}`$) | **0.54%** ($`5.43 \times 10^{-3}`$) |
| Equivalent von Mises Stress $`\sigma_{\text{vM}}(r)`$ Relative $`L_2`$ Error | **0.35%** ($`3.52 \times 10^{-3}`$) | **0.28%** ($`2.78 \times 10^{-3}`$) |
| Maximum Parasitic Axial Displacement $`\lvert u_z \rvert`$ | $`4.64 \times 10^{-15}\text{ m}`$ | $`5.79 \times 10^{-14}\text{ m}`$ |

### Meridian Mesh & Contour Maps

| Meridian Mesh & Boundary Conditions | Radial Displacement $`u_r(r, z)`$ |
| :---: | :---: |
| ![Geometry](geometry.png) | ![Displacement](displacement_map.png) |
| **von Mises Equivalent Stress** $`\sigma_{\text{vM}}(r, z)`$ | **Equivalent Plastic Strain** $`\bar{\varepsilon}^p(r, z)`$ |
| ![von Mises](von_mises_map.png) | ![Plastic Strain](plastic_strain_map.png) |

### Analytical Lamé–Hill & 2D Plane-Strain BEM vs. Axisymmetric Elastoplastic BEM

![Analytical vs Axisymmetric BEM Validation](result_plot.png)

---

## 📖 References

* **Becker, A. A.** (1992). *The Boundary Element Method in Engineering: A Complete Course*. McGraw-Hill.
* **Gao, X.-W., & Davies, T. G.** (2002). *Boundary Element Programming in Mechanics*. Cambridge University Press.
* **Hill, R.** (1950). *The Mathematical Theory of Plasticity*. Oxford University Press.

---

## 📄 License

This project is released under the [MIT License](LICENSE).
