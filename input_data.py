def input_data(problem=1, cell_type='quad8'):
    """
    Defines input parameters for the Axisymmetric Elastoplastic Boundary Element
    Method (BEM) simulation in cylindrical meridian coordinates (r, z) using
    continuous 3-node quadratic boundary elements (`line3`) and quadratic internal
    domain cells (`quad8` 8-node quadrilaterals or `triangle6` 6-node triangles).

    Available problems:
        1 : Thick-walled cylinder under internal pressure in plane strain
            (cilindro.geo / cilindro.msh) — Lamé–Hill elastoplastic benchmark
        2 : Hollow cylinder under uniaxial axial traction with linear hardening
            (cilindro2.geo / cilindro2.msh)

    Boundary condition types in `bound_cond`:
        * type_r, type_z = 0 : Prescribed displacement in radial (r) or axial (z) direction
        * type_r, type_z = 1 : Prescribed traction in radial (r) or axial (z) direction
        * type_r = 2         : Prescribed normal traction/pressure (value_r = t_n);
                               decomposed into meridian (t_r, t_z) components in preproc.py

    Plasticity parameters in `plasticity`:
        * nsig  : Number of stress components (4 = [sigma_rr, sigma_zz, sigma_rz, sigma_tt])
        * tolgp : Gauss integration tolerance for internal cells
        * nauto : Gauss integration control (<0: adaptive sub-cells with |nauto| singular points)
        * ncrit : Yield criterion (1 = Tresca, 2 = von Mises, 3 = Mohr-Coulomb, 4 = Drucker-Prager)
        * uniax : Uniaxial yield stress (sigma_Y)
        * frict : Friction angle in degrees (for Mohr-Coulomb / Drucker-Prager)
        * hardi : Isotropic plastic hardening modulus (H')
        * hardk : Kinematic plastic hardening modulus
        * em    : Mixed hardening parameter (1.0 = isotropic, 0.0 = kinematic)
        * nincs : Number of load increments (0 = automatic default from BEM solver)
        * fincr : Load increment scaling factor
        * miter : Maximum iterations per load increment
        * toler : Convergence tolerance for plastic multiplier iterations
    """
    selected_problem = problem

    if selected_problem == 1:
        # Problem 1: Axisymmetric thick-walled cylinder under internal pressure (Plane Strain)
        # Meridian cross-section: r in [a, b] = [1.0, 1.5] m, z in [0.0, H] = [0.0, 0.25] m
        # Bottom face z = 0 ('bottom'): t_r = 0 (type_r = 1), u_z = 0 (type_z = 0)
        # Outer wall  r = b ('outer') : traction-free (t_r = 0, t_z = 0)
        # Top face    z = H ('top')   : plane-strain roller t_r = 0 (type_r = 1), u_z = 0 (type_z = 0)
        # Inner wall  r = a ('inner') : internal pressure P = 10.0 Pa (type_r = 2, value_r = -10.0)
        bound_cond = {
            'bottom': {'type_r': 1, 'value_r': 0.0,   'type_z': 0, 'value_z': 0.0},
            'outer':  {'type_r': 1, 'value_r': 0.0,   'type_z': 1, 'value_z': 0.0},
            'top':    {'type_r': 1, 'value_r': 0.0,   'type_z': 0, 'value_z': 0.0},
            'inner':  {'type_r': 2, 'value_r': -10.0, 'type_z': 0, 'value_z': 0.0},
        }
        E = 70.0e9
        nu = 0.3
        file_name = 'cilindro'
        title = 'AXISYMMETRIC ELASTOPLASTIC CYLINDER UNDER INTERNAL PRESSURE'
        problem_type = 'cylinder'
        plasticity = {
            'nsig':  4,        # Axisymmetric 4 stress components [sigma_rr, sigma_zz, sigma_rz, sigma_tt]
            'tolgp': 1.0e-5,   # Gauss integration tolerance
            'nauto': -6,       # Adaptive cell integration (6 Gauss points for singular integrals)
            'ncrit': 2,        # von Mises yield criterion
            'uniax': 24.0,     # Yield stress sigma_Y (elastic max sigma_eq at r=a is ~31.34 Pa)
            'frict': 0.0,      # Friction angle (degrees)
            'hardi': 0.0,      # Perfectly plastic (H' = 0)
            'hardk': 0.0,      # Kinematic hardening modulus
            'em':    1.0,      # Purely isotropic factor
            'nincs': 0,        # 0 = automatic number of increments
            'fincr': 0.95,     # Increment progression factor
            'miter': 50,       # Max plastic iterations per increment
            'toler': 1.0e-5,   # Plastic convergence tolerance
        }
        analytical_params = {
            'a': 1.0,
            'b': 1.5,
            'H': 0.25,
            'nr': 12,
            'nz': 2,
            'pressure': 10.0,
            'yield_stress': plasticity['uniax'],
            'ncrit': plasticity['ncrit'],
            'hardi': plasticity['hardi'],
        }

    elif selected_problem == 2:
        # Problem 2: Axisymmetric cylinder under uniaxial axial traction
        bound_cond = {
            'bottom': {'type_r': 1, 'value_r': 0.0, 'type_z': 0, 'value_z': 0.0},
            'outer':  {'type_r': 1, 'value_r': 0.0, 'type_z': 1, 'value_z': 0.0},
            'top':    {'type_r': 1, 'value_r': 0.0, 'type_z': 1, 'value_z': 1.0},
            'inner':  {'type_r': 1, 'value_r': 0.0, 'type_z': 1, 'value_z': 0.0},
        }
        E = 1.0
        nu = 0.3
        file_name = 'cilindro2'
        title = 'AXISYMMETRIC CYLINDER UNDER UNIAXIAL AXIAL TRACTION'
        problem_type = 'axial_traction'
        plasticity = {
            'nsig':  4,
            'tolgp': 1.0e-5,
            'nauto': -6,
            'ncrit': 2,
            'uniax': 0.8,
            'frict': 0.0,
            'hardi': 0.2,
            'hardk': 0.0,
            'em':    1.0,
            'nincs': 0,
            'fincr': 0.95,
            'miter': 50,
            'toler': 1.0e-5,
        }
        analytical_params = {
            'a': 0.5,
            'b': 1.5,
            'H': 1.0,
            'nr': 4,
            'nz': 4,
            'traction_z': 1.0,
            'yield_stress': plasticity['uniax'],
            'hardi': plasticity['hardi'],
        }

    else:
        raise ValueError(f"Unknown problem selection: {selected_problem}. Choose 1 or 2.")

    return {
        'problem': selected_problem,
        'problem_type': problem_type,
        'cell_type': cell_type,
        'title': title,
        'bound_cond': bound_cond,
        'E': E,
        'nu': nu,
        'file_name': file_name,
        'plasticity': plasticity,
        'analytical_params': analytical_params,
    }
