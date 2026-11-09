!-----------------------------------------------------------------------
! MODULE: assembly_mod
!> @brief Axisymmetric Elastostatic and Elastoplastic Boundary Element
!>        integration, diagonal H-matrix evaluation, boundary & internal
!>        stress recovery, coupling matrices (AB_MAT, AU_MAT, ASIG_MAT),
!>        axisymmetric initial-stress domain cell integration (EB_MAT,
!>        EU_MAT, ESIG_MAT for 6-node triangular and 8-node quadrilateral
!>        cells), and incremental-iterative plasticity solver.
!-----------------------------------------------------------------------
module assembly_mod
    use data_mod
    use solver_mod
    implicit none

    integer, parameter :: NPG  = 20
    integer, parameter :: NPGL = 10
    real,    parameter :: PI   = 4.0 * atan(1.0)

    ! 20-point Gauss-Legendre quadrature coordinates and weights on [-1, 1]
    real, parameter :: GI(NPG) = [ &
        -0.9931285991850949, -0.9639719272779138, &
        -0.9122344282513259, -0.8391169718222188, &
        -0.7463319064601508, -0.6360536807265150, &
        -0.5108670019508271, -0.3737060887154195, &
        -0.2277858511416451, -0.0765265211334973, &
         0.0765265211334973,  0.2277858511416451, &
         0.3737060887154195,  0.5108670019508271, &
         0.6360536807265150,  0.7463319064601508, &
         0.8391169718222188,  0.9122344282513259, &
         0.9639719272779138,  0.9931285991850949 ]
    real, parameter :: OME(NPG) = [ &
         0.0176140071391521,  0.0406014298003869, &
         0.0626720483341091,  0.0832767415767048, &
         0.1019301198172404,  0.1181945319615184, &
         0.1316886384491766,  0.1420961093183820, &
         0.1491729864726037,  0.1527533871307258, &
         0.1527533871307258,  0.1491729864726037, &
         0.1420961093183820,  0.1316886384491766, &
         0.1181945319615184,  0.1019301198172404, &
         0.0832767415767048,  0.0626720483341091, &
         0.0406014298003869,  0.0176140071391521 ]

    ! Full double-precision 10-point logarithmic Gauss quadrature on [0, 1] for weight ln(1/eta)
    real, parameter :: GIL(NPGL) = [ &
        0.00904263096219965, 0.05397126622250063, &
        0.13531182463925077, 0.24705241628715982, &
        0.38021253960933233, 0.52379231797184320, &
        0.66577520551642460, 0.79419041601196622, &
        0.89816109121900354, 0.96884798871863354 ]
    real, parameter :: OMEL(NPGL) = [ &
        0.12095513195457051, 0.18636354256407187, &
        0.19566087327775998, 0.17357714218290692, &
        0.13569567299548420, 0.09364675853811053, &
        0.05578772735141587, 0.02715981089923333, &
        0.00951518260284851, 0.00163815763359826 ]

    ! Intrinsic coordinates and side node definitions for 8-node quadrilateral cells
    real, parameter :: CORDL_QUAD(2, 8) = reshape([ &
        -1.0, -1.0,   1.0, -1.0,   1.0,  1.0,  -1.0,  1.0, &
         0.0, -1.0,   1.0,  0.0,   0.0,  1.0,  -1.0,  0.0 ], [2, 8])
    integer, parameter :: NODEF_QUAD(3, 4) = reshape([ &
        1, 2, 5,   2, 3, 6,   3, 4, 7,   4, 1, 8 ], [3, 4])

    ! Intrinsic area coordinates (L1, L2) and side node definitions for 6-node triangular cells
    real, parameter :: CORDL_TRI(2, 6) = reshape([ &
        1.0, 0.0,   0.0, 1.0,   0.0, 0.0, &
        0.5, 0.5,   0.0, 0.5,   0.5, 0.0 ], [2, 6])
    integer, parameter :: NODEF_TRI(3, 3) = reshape([ &
        1, 2, 4,   2, 3, 5,   3, 1, 6 ], [3, 3])

contains

    !-------------------------------------------------------------------
    !> @brief Computes the axisymmetric G and H matrices in parallel
    !>        using OpenMP, evaluates diagonal H blocks via axial rigid
    !>        body motion and Becker's radial inflation state, applies
    !>        boundary conditions, saves AB_MAT, and forms RHS FI.
    !-------------------------------------------------------------------
    subroutine GHMATEQ()
        implicit none
        real :: HW(2, 6), GW(2, 6), NR_NOD(NE, 3)
        real :: R1, Z1, R2, Z2, R3, Z3, QSI, DN1, DN2, DN3, DRDQ, DZDQ, XJ_N
        real :: E_MOD, FACTR, FACTZ, BN1, BN2, SUM1, SUM2, UR_I, UR_J, UZ_J, CH, AXIS_TOL
        integer :: EL, I, J, K, LL, NODO, IC
        integer :: NO1, NO2, NO3, NODE_LOC, DIR, NO_GLOB, COL_H, COL_G

        H        = 0.0
        G        = 0.0
        FI       = 0.0
        AXIS_TOL = 1.0e-12 * DMAX

        ! Precompute outward radial unit normal component n_r at the 3 nodes of each element
        ! (used in Becker's radial inflation diagonal relation DIAGAX)
        do EL = 1, NE
            NO1 = CONEC(EL, 1)
            NO2 = CONEC(EL, 2)
            NO3 = CONEC(EL, 3)
            R1 = X(NO1); Z1 = Y(NO1)
            R2 = X(NO2); Z2 = Y(NO2)
            R3 = X(NO3); Z3 = Y(NO3)
            do IC = 1, 3
                QSI  = real(IC - 2)
                call CALC_DFFORMA(QSI, DN1, DN2, DN3)
                DRDQ = DN1 * R1 + DN2 * R2 + DN3 * R3
                DZDQ = DN1 * Z1 + DN2 * Z2 + DN3 * Z3
                XJ_N = sqrt(DRDQ**2 + DZDQ**2)
                NR_NOD(EL, IC) = DZDQ / XJ_N
            end do
        end do

        ! Assemble off-diagonal H and full G matrices in parallel over elements
        !$omp parallel do default(shared) &
        !$omp private(EL, LL, NO1, NO2, NO3, R1, Z1, R2, Z2, R3, Z3, &
        !$omp         NODO, HW, GW, K, NODE_LOC, NO_GLOB, DIR, J, COL_H, COL_G) &
        !$omp schedule(dynamic)
        do EL = 1, NE
            NO1 = CONEC(EL, 1)
            NO2 = CONEC(EL, 2)
            NO3 = CONEC(EL, 3)

            R1 = X(NO1); Z1 = Y(NO1)
            R2 = X(NO2); Z2 = Y(NO2)
            R3 = X(NO3); Z3 = Y(NO3)

            do LL = 1, N
                if (LL == NO1) then
                    NODO = 1
                else if (LL == NO2) then
                    NODO = 2
                else if (LL == NO3) then
                    NODO = 3
                else
                    NODO = 0
                end if

                if (X(LL) <= AXIS_TOL) then
                    ! Collocation point lies on the axis of symmetry (r_p = 0)
                    call PZAXIS_AXI(Y(LL), R1, Z1, R2, Z2, R3, Z3, NODO, HW, GW)
                else if (NODO > 0) then
                    ! Singular integration (collocation node belongs to element EL)
                    call LOCINEQ_AXI(X(LL), Y(LL), R1, Z1, R2, Z2, R3, Z3, NODO, HW, GW)
                else
                    ! Regular / near-singular integration via sinh transformation
                    call EXTINEQ_AXI(X(LL), Y(LL), R1, Z1, R2, Z2, R3, Z3, HW, GW)
                end if

                do K = 1, 2
                    do NODE_LOC = 1, 3
                        NO_GLOB = CONEC(EL, NODE_LOC)
                        do DIR = 1, 2
                            J     = 2 * NODE_LOC - 2 + DIR
                            COL_G = 6 * EL - 6 + J
                            COL_H = 2 * NO_GLOB - 2 + DIR

                            G(2*LL-2+K, COL_G) = G(2*LL-2+K, COL_G) + GW(K, J)
                            if (NO_GLOB /= LL) then
                                !$omp atomic
                                H(2*LL-2+K, COL_H) = H(2*LL-2+K, COL_H) + HW(K, J)
                            end if
                        end do
                    end do
                end do
            end do
        end do
        !$omp end parallel do

        !---------------------------------------------------------------
        ! Diagonal 2x2 blocks of H (DIAGAX, Becker Sec. 6.2.3):
        !   1) Axial rigid-body translation (u_r = 0, u_z = 1) -> H_rz, H_zz
        !   2) Radial plane-stress inflation (sigma_rr = sigma_tt = 1,
        !      sigma_zz = 0 => u_r = (1-nu)/E * r, u_z = -2*nu/E * (z - z_I),
        !      t_r = n_r, t_z = 0) -> H_rr, H_zr for r_I > 0
        !---------------------------------------------------------------
        E_MOD = 2.0 * GE * (1.0 + XNU)
        FACTR = (1.0 - XNU) / E_MOD
        FACTZ = -2.0 * XNU / E_MOD

        do I = 1, N
            H(2*I-1, 2*I-1) = 0.0
            H(2*I,   2*I-1) = 0.0
            H(2*I-1, 2*I)   = 0.0
            H(2*I,   2*I)   = 0.0

            ! 1) Axial rigid-body motion for column 2*I (z-direction)
            do J = 1, N
                if (J /= I) then
                    H(2*I-1, 2*I) = H(2*I-1, 2*I) - H(2*I-1, 2*J)
                    H(2*I,   2*I) = H(2*I,   2*I) - H(2*I,   2*J)
                end if
            end do

            ! Azimuthal contribution for exterior unbounded domains (if any)
            if (H(2*I, 2*I) < 0.0) then
                H(2*I, 2*I) = 1.0 + H(2*I, 2*I)
            end if

            ! 2) Radial inflation state for column 2*I-1 (r-direction) when r_I > 0
            if (X(I) > AXIS_TOL) then
                BN1 = 0.0
                BN2 = 0.0
                do EL = 1, NE
                    do IC = 1, 3
                        COL_G = 6 * EL - 6 + 2 * IC - 1
                        BN1   = BN1 + G(2*I-1, COL_G) * NR_NOD(EL, IC)
                        BN2   = BN2 + G(2*I,   COL_G) * NR_NOD(EL, IC)
                    end do
                end do

                SUM1 = 0.0
                SUM2 = 0.0
                do J = 1, N
                    if (J /= I) then
                        UR_J = FACTR * X(J)
                        UZ_J = FACTZ * (Y(J) - Y(I))
                        SUM1 = SUM1 - H(2*I-1, 2*J-1) * UR_J - H(2*I-1, 2*J) * UZ_J
                        SUM2 = SUM2 - H(2*I,   2*J-1) * UR_J - H(2*I,   2*J) * UZ_J
                    end if
                end do

                UR_I            = FACTR * X(I)
                H(2*I-1, 2*I-1) = (SUM1 + BN1) / UR_I
                H(2*I,   2*I-1) = (SUM2 + BN2) / UR_I
            end if
        end do

        !---------------------------------------------------------------
        ! Apply boundary conditions: reorder columns of H and G so all
        ! boundary unknowns X_B sit on the LHS (tractions scaled by 1/GE)
        !---------------------------------------------------------------
        FIRST_G_DOF = 0
        do EL = 1, NE
            do NODE_LOC = 1, 3
                NO_GLOB = CONEC(EL, NODE_LOC)
                do DIR = 1, 2
                    J     = 2 * NODE_LOC - 2 + DIR
                    COL_G = 6 * EL - 6 + J
                    COL_H = 2 * NO_GLOB - 2 + DIR

                    if (KODE(COL_G) <= 0) then
                        if (FIRST_G_DOF(COL_H) == 0) then
                            FIRST_G_DOF(COL_H) = COL_G
                            do K = 1, NN
                                CH          = H(K, COL_H)
                                H(K, COL_H) = -G(K, COL_G) * GE
                                G(K, COL_G) = -CH
                            end do
                        else
                            do K = 1, NN
                                H(K, COL_H) = H(K, COL_H) - G(K, COL_G) * GE
                                G(K, COL_G) = 0.0
                            end do
                        end if
                    end if
                end do
            end do
        end do

        ! Enforce non-singular symmetry-axis radial condition at r_I = 0
        ! (since row 2*I-1 of G and H is identically zero from PZAXIS_AXI)
        do I = 1, N
            if (X(I) <= AXIS_TOL) then
                H(2*I-1, 2*I-1) = 1.0
            end if
        end do

        ! Save system matrix AB_MAT for plasticity before H is factored by SLNPD
        if (NCELL > 0) then
            AB_MAT = H
        end if

        ! Form the right-hand side vector F stored in FI
        do I = 1, NN
            FI(I) = 0.0
            do J = 1, NCOL_G
                FI(I) = FI(I) + G(I, J) * DFI(J)
            end do
        end do

    end subroutine GHMATEQ

    !-------------------------------------------------------------------
    !> @brief Evaluates complete elliptic integrals of the first and
    !>        second kind K(m) and E(m) to IEEE double precision via
    !>        Gauss's Arithmetic-Geometric Mean (AGM), where m^2 + m1 = 1.
    !-------------------------------------------------------------------
    pure subroutine AGM_KE(M_IN, M1_IN, K_OUT, E_OUT)
        implicit none
        real, intent(in)  :: M_IN, M1_IN
        real, intent(out) :: K_OUT, E_OUT

        real    :: A0, B0, C0, A_NEXT, B_NEXT, SUM_C, TWO_POW
        integer :: ITER

        if (M1_IN >= 1.0) then
            K_OUT = 0.5 * PI
            E_OUT = 0.5 * PI
            return
        end if

        A0      = 1.0
        B0      = sqrt(max(1.0e-300, M1_IN))
        C0      = M_IN
        SUM_C   = 0.5 * C0 * C0
        TWO_POW = 0.5

        do ITER = 1, 25
            A_NEXT  = 0.5 * (A0 + B0)
            B_NEXT  = sqrt(A0 * B0)
            C0      = 0.5 * (A0 - B0)
            TWO_POW = 2.0 * TWO_POW
            SUM_C   = SUM_C + TWO_POW * C0 * C0
            A0      = A_NEXT
            B0      = B_NEXT
            if (abs(C0) <= 1.0e-16 * A0) exit
        end do

        K_OUT = 0.5 * PI / A0
        E_OUT = K_OUT * (1.0 - SUM_C)
    end subroutine AGM_KE

    !-------------------------------------------------------------------
    !> @brief Double-precision evaluation of complete elliptic integrals
    !>        K(m) and E(m) (ISELF == 0) and their exact logarithmic /
    !>        non-logarithmic singular decompositions (ISELF == 1):
    !>          K(m) = PK(bm) + QK(bm) * ln(1/bm)
    !>          E(m) = PE(bm) + QE(bm) * ln(1/bm),   bm = 1 - m^2.
    !-------------------------------------------------------------------
    pure subroutine ELLIPT_AXI(AM_IN, BM_IN, ISELF, ILOG, SI, ELLIPK_OUT, ELLIPE_OUT)
        implicit none
        real,    intent(in)  :: AM_IN, BM_IN, SI
        integer, intent(in)  :: ISELF, ILOG
        real,    intent(out) :: ELLIPK_OUT, ELLIPE_OUT

        real    :: BM, PK, QK, PE, QE, CN, HN, DN, EN, M1_POW
        real    :: K_FULL, E_FULL, K_COMP, E_COMP
        integer :: N_TERM

        BM = max(0.0, min(1.0, BM_IN))

        if (ISELF == 0) then
            call AGM_KE(AM_IN, BM, ELLIPK_OUT, ELLIPE_OUT)
            return
        end if

        if (BM <= 0.25) then
            ! Exact hypergeometric series around bm = 0 (28 terms: 0.25^28 < 2e-17)
            CN     = 1.0
            HN     = log(4.0)
            QK     = 0.5
            PK     = HN
            QE     = 0.0
            PE     = 1.0
            M1_POW = 1.0
            do N_TERM = 1, 28
                M1_POW = M1_POW * BM
                CN     = CN * ((2.0 * N_TERM - 1.0) / (2.0 * N_TERM))**2
                DN     = (real(N_TERM) / (2.0 * N_TERM - 1.0)) * CN
                EN     = 2.0 * DN * (HN - 1.0 / (2.0 * N_TERM * (2.0 * N_TERM - 1.0)))
                HN     = HN - 1.0 / (real(N_TERM) * (2.0 * N_TERM - 1.0))
                QK     = QK + 0.5 * CN * M1_POW
                PK     = PK + CN * HN * M1_POW
                QE     = QE + DN * M1_POW
                PE     = PE + EN * M1_POW
            end do
        else
            ! Exact complementary AGM decomposition (cancellation-free for bm > 0.25)
            call AGM_KE(AM_IN, BM, K_FULL, E_FULL)
            call AGM_KE(sqrt(BM), 1.0 - BM, K_COMP, E_COMP)
            QK = K_COMP / PI
            QE = (K_COMP - E_COMP) / PI
            if (BM >= 1.0) then
                PK = 0.5 * PI
                PE = 0.5 * PI
            else
                PK = K_FULL - QK * log(1.0 / BM)
                PE = E_FULL - QE * log(1.0 / BM)
            end if
        end if

        if (ILOG == 0) then
            ! Non-logarithmic singular part
            ELLIPK_OUT = PK + QK * SI
            ELLIPE_OUT = PE + QE * SI
        else
            ! Logarithmic singular part (multiplies ln(1/eta), since ln(1/bm) = SI + 2*ln(1/eta))
            ELLIPK_OUT = 2.0 * QK
            ELLIPE_OUT = 2.0 * QE
        end if
    end subroutine ELLIPT_AXI

    !-------------------------------------------------------------------
    !> @brief Thread-safe evaluation of axisymmetric ring-load displacement
    !>        kernels (UXX, UXY, UYX, UYY) and traction kernels
    !>        (TXX, TXY, TYX, TYY) from Becker (Ch. 6 & Appendix D),
    !>        returning auxiliary K/E factors UK, UE, TK, TE for DIFFAX_AXI
    !>        and domain initial-stress kernels.
    !-------------------------------------------------------------------
    pure subroutine KERAXI_AXI(XMU, XNU_IN, XP, YP, XQ, YQ, XNORM, YNORM, ISELF, ILOG, SI_IN, &
                               UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY, &
                               UK, UE, TK, TE, AM, ELLIPK, ELLIPE)
        implicit none
        real,    intent(in)  :: XMU, XNU_IN, XP, YP, XQ, YQ, XNORM, YNORM, SI_IN
        integer, intent(in)  :: ISELF, ILOG
        real,    intent(out) :: UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY
        real,    intent(out) :: UK(4), UE(4), TK(8), TE(8), AM, ELLIPK, ELLIPE

        real :: XA, ZZ, XC, XD, XDC2, BM, XN1, XN2, XN3
        real :: X1, X2, X3, X4, X5, X6, X7, X8
        real :: UA1, UA2, UA3, UA4, XA1, XA2, XA3, XA5, XA6, XA7
        real :: TXXK, TXXE, TXYK, TXYE, TYXK, TYXE, TYYK, TYYE

        XA   = 1.0 / (16.0 * PI * PI * XMU * (1.0 - XNU_IN))
        ZZ   = (YP - YQ)**2
        XC   = sqrt((XP + XQ)**2 + ZZ)
        XD   = (XP - XQ)**2 + ZZ
        XDC2 = XD * XC * XC
        AM   = 2.0 * sqrt(XP * XQ) / XC
        BM   = XD / (XC * XC)

        XN1 = 1.0 - 2.0 * XNU_IN
        XN2 = 2.0 * XNU_IN - 3.0
        XN3 = 3.0 - 4.0 * XNU_IN

        X1 = 2.0 * XP**2 + XQ**2 + 2.0 * ZZ
        X2 = 2.0 * XP**2 + 3.0 * ZZ
        X3 = XP**2 + XQ**2 + ZZ
        X4 = XP**2 - XQ**2 + ZZ
        X5 = XQ**2 - XP**2 + ZZ
        X6 = 2.0 * XP**2 - 3.0 * XQ**2 + 4.0 * ZZ
        X7 = 3.0 * XQ**2 + 2.0 * ZZ
        X8 = ZZ * X3 * X4 / XDC2

        ! Displacement kernel components (Becker Eq. 6.33)
        UA1 = XA / (XP * XQ * XC)
        UA2 = XA * (YP - YQ) / (XP * XC)
        UA3 = XA * (YP - YQ) / (XQ * XC)
        UA4 = 2.0 * XA / XC

        UK(1) = UA1 * (XN3 * X3 + ZZ)
        UE(1) = UA1 * (-XN3 * XC * XC - ZZ * X3 / XD)
        UK(2) = UA2
        UE(2) = -UA2 * X5 / XD
        UK(3) = -UA3
        UE(3) = UA3 * X4 / XD
        UK(4) = UA4 * XN3
        UE(4) = UA4 * ZZ / XD

        ! Traction kernel components (Becker Appendix D)
        XA1 = XA / (XP * XQ * XQ * XC)
        XA2 = (YP - YQ) * XA / (XP * XQ * XC * XD)
        XA3 = XA / (XP * XC * XD)
        XA5 = (YP - YQ) * XA / (XC * XD)
        XA6 = XA / (XQ * XC * XD)
        XA7 = 2.0 * (YP - YQ) * XA / (XC * XD)

        TK(1) = XA1 * (2.0 * XNU_IN * X1 - 1.5 * X2 + 0.5 * X8)
        TE(1) = (XA1 / XD) * (-2.0 * XNU_IN * (XP * XP * X6 + ZZ * X7 + XQ**4) + &
                              3.0 * (XP * XP * X4 + ZZ * X1) - 2.0 * X8 * X3)
        TK(2) = XA2 * (XN2 * XD + ZZ * X3 / (XC * XC))
        TE(2) = XA2 * (3.0 * ZZ - XN2 * X3 - 4.0 * ZZ * X3 * X3 / XDC2)
        TK(3) = XA3 * (-XN1 * XD + ZZ * X5 / (XC * XC))
        TE(3) = XA3 * (-ZZ + XN1 * X5 + 8.0 * ZZ * XP * XP * X4 / XDC2)
        TK(4) = TK(2)
        TE(4) = TE(2)
        TK(5) = XA5 * (XD / (XQ * XQ) + 2.0 * ZZ / (XC * XC))
        TE(5) = XA5 * (4.0 * (1.0 + XNU_IN) - X3 / (XQ * XQ) - 8.0 * ZZ * X3 / XDC2)
        TK(6) = XA6 * (-XN1 * XD - ZZ * X4 / (XC * XC))
        TE(6) = XA6 * (-3.0 * ZZ + XN1 * X4 + 4.0 * ZZ * X3 * X4 / XDC2)
        TK(7) = XA7 * (-ZZ / (XC * XC))
        TE(7) = XA7 * (XN1 + 4.0 * ZZ * X3 / XDC2)
        TK(8) = TK(6)
        TE(8) = TE(6)

        TXXK = 2.0 * XMU * (TK(1) * XNORM + TK(2) * YNORM)
        TXXE = 2.0 * XMU * (TE(1) * XNORM + TE(2) * YNORM)
        TXYK = 2.0 * XMU * (TK(3) * YNORM + TK(4) * XNORM)
        TXYE = 2.0 * XMU * (TE(3) * YNORM + TE(4) * XNORM)
        TYXK = 2.0 * XMU * (TK(5) * XNORM + TK(6) * YNORM)
        TYXE = 2.0 * XMU * (TE(5) * XNORM + TE(6) * YNORM)
        TYYK = 2.0 * XMU * (TK(7) * YNORM + TK(8) * XNORM)
        TYYE = 2.0 * XMU * (TE(7) * YNORM + TE(8) * XNORM)

        call ELLIPT_AXI(AM, BM, ISELF, ILOG, SI_IN, ELLIPK, ELLIPE)

        UXX = UK(1) * ELLIPK + UE(1) * ELLIPE
        UXY = UK(2) * ELLIPK + UE(2) * ELLIPE
        UYX = UK(3) * ELLIPK + UE(3) * ELLIPE
        UYY = UK(4) * ELLIPK + UE(4) * ELLIPE
        TXX = TXXK  * ELLIPK + TXXE  * ELLIPE
        TXY = TXYK  * ELLIPK + TXYE  * ELLIPE
        TYX = TYXK  * ELLIPK + TYXE  * ELLIPE
        TYY = TYYK  * ELLIPK + TYYE  * ELLIPE
    end subroutine KERAXI_AXI

    !-------------------------------------------------------------------
    !> @brief Thread-safe analytical derivatives of axisymmetric kernels
    !>        with respect to source coordinates (XP, YP) = (r_p, z_p)
    !>        (Becker Appendix E / DIFFAX, with the p. 322 DTK3DR typo
    !>        XX4 -> XX40 corrected).
    !-------------------------------------------------------------------
    pure subroutine DIFFAX_AXI(XMU, XNU_IN, XP, YP, XQ, YQ, XNORM, YNORM, &
                               UK, UE, TK, TE, AM, ELLIPK, ELLIPE, &
                               DUXXDR, DUXXDZ, DUXYDR, DUXYDZ, DUYXDR, DUYXDZ, DUYYDR, DUYYDZ, &
                               DTXXDR, DTXXDZ, DTXYDR, DTXYDZ, DTYXDR, DTYXDZ, DTYYDR, DTYYDZ, &
                               DT_DR, DT_DZ)
        implicit none
        real, intent(in)  :: XMU, XNU_IN, XP, YP, XQ, YQ, XNORM, YNORM
        real, intent(in)  :: UK(4), UE(4), TK(8), TE(8), AM, ELLIPK, ELLIPE
        real, intent(out) :: DUXXDR, DUXXDZ, DUXYDR, DUXYDZ, DUYXDR, DUYXDZ, DUYYDR, DUYYDZ
        real, intent(out) :: DTXXDR, DTXXDZ, DTXYDR, DTXYDZ, DTYXDR, DTYXDZ, DTYYDR, DTYYDZ
        real, intent(out) :: DT_DR(8), DT_DZ(8)

        real :: XA, ZZ, XB, XC, XD, XDC2, BM, XF, XH, XM, XN, XS, XV
        real :: DBDR, DBDZ, DCDR, DCDZ, DDDR, DDDZ, DFDR, DFDZ, DHDR, DHDZ
        real :: DXMDR, DXMDZ, DNDR, DNDZ, DSDR, DSDZ, DVDR, DVDZ
        real :: DMDR, DMDZ, DKDM, DEDM, DKDR, DKDZ, DEDR, DEDZ
        real :: XN1, XN2, XN3, XN4
        real :: PP1, PP4, PP5, PP6, PP7, PP8, PP9, PP10
        real :: TT1, TT2, TT3, TT4, TT5, TT6, TT7, TT8, TT9, TT10, TT11, TT12
        real :: XX1, XX2, XX3, XX4, XX5, XX6, XX7, XX8, XX9, XX10, XX11, XX12, XX13, XX14, XX15
        real :: XX16, XX17, XX18, XX19, XX20, XX21, XX22, XX23, XX24, XX25, XX26, XX27, XX28, XX29
        real :: XX30, XX31, XX32, XX33, XX34, XX35, XX36, XX37, XX38, XX39, XX40, XX41, XX42, XX43
        real :: XX44, XX45, XX46, XX47, XX48, XX49, XX50, XX51, XX52, XX53, XX54, XX55, XX56, XX57
        real :: XX58, XX59, XX60, XX61, XX62, XX63
        real :: DRRKDR, DRRKDZ, DRREDR, DRREDZ, DZRKDR, DZRKDZ, DZREDR, DZREDZ
        real :: DRZKDR, DRZKDZ, DRZEDR, DRZEDZ, DZZKDR, DZZKDZ, DZZEDR, DZZEDZ
        real :: DTK1DR, DTK1DZ, DTE1DR, DTE1DZ, DTK2DR, DTK2DZ, DTE2DR, DTE2DZ
        real :: DTK3DR, DTK3DZ, DTE3DR, DTE3DZ, DTK5DR, DTK5DZ, DTE5DR, DTE5DZ
        real :: DTK6DR, DTK6DZ, DTE6DR, DTE6DZ, DTK7DR, DTK7DZ, DTE7DR, DTE7DZ

        XA   = 1.0 / (16.0 * PI * PI * XMU * (1.0 - XNU_IN))
        ZZ   = (YP - YQ)**2
        XB   = XP**2 + XQ**2 + ZZ
        XC   = sqrt((XP + XQ)**2 + ZZ)
        XD   = (XP - XQ)**2 + ZZ
        XDC2 = XD * XC**2
        BM   = XD / (XC**2)
        XF   = XP**2 - XQ**2 + ZZ
        XH   = XQ**2 - XP**2 + ZZ
        XM   = 2.0 * XP**2 + XQ**2 + 2.0 * ZZ
        XN   = 2.0 * XP**2 + 3.0 * ZZ
        XS   = 2.0 * XP**2 - 3.0 * XQ**2 + 4.0 * ZZ
        XV   = 3.0 * XQ**2 + 2.0 * ZZ

        DBDR  = 2.0 * XP;        DBDZ  = 2.0 * (YP - YQ)
        DCDR  = (XP + XQ) / XC;  DCDZ  = (YP - YQ) / XC
        DDDR  = 2.0 * (XP - XQ); DDDZ  = 2.0 * (YP - YQ)
        DFDR  = 2.0 * XP;        DFDZ  = 2.0 * (YP - YQ)
        DHDR  = -2.0 * XP;       DHDZ  = 2.0 * (YP - YQ)
        DXMDR = 4.0 * XP;        DXMDZ = 4.0 * (YP - YQ)
        DNDR  = 4.0 * XP;        DNDZ  = 6.0 * (YP - YQ)
        DSDR  = 4.0 * XP;        DSDZ  = 8.0 * (YP - YQ)
        DVDR  = 0.0;             DVDZ  = 4.0 * (YP - YQ)

        DMDR = (sqrt(XP * XQ) / XC) * (-2.0 * (XP + XQ) / XC**2 + 1.0 / XP)
        DMDZ = -2.0 * sqrt(XP * XQ) * (YP - YQ) / XC**3
        DKDM = ELLIPE / (AM * BM) - ELLIPK / AM
        DEDM = (ELLIPE - ELLIPK) / AM
        DKDR = DKDM * DMDR;  DKDZ = DKDM * DMDZ
        DEDR = DEDM * DMDR;  DEDZ = DEDM * DMDZ

        XN1 = 3.0 - 4.0 * XNU_IN
        XN2 = 1.0 - XNU_IN
        XN3 = 1.0 - 2.0 * XNU_IN
        XN4 = 2.0 * XNU_IN - 3.0

        PP1  = XA / (XP * XQ * XC)
        PP4  = -XA * (YP - YQ) / (XP * XC)
        PP5  = XA / (XP * XC)
        PP6  = XA * (YP - YQ) / (XP * XC * XD)
        PP7  = XA / (XP * XC * XD)
        PP8  = XA * (YP - YQ) / (XQ * XC * XD)
        PP9  = XA / (XQ * XC * XD)
        PP10 = 2.0 * XA * (YP - YQ) / (XC * XD)

        XX1  = XN1 * XB + ZZ
        XX2  = 1.0 / XP + DCDR / XC
        XX3  = -2.0 * XC * XN1 * DCDR
        XX4  = DBDR - XB * DDDR / XD
        XX5  = -XN1 * XC**2 - ZZ * XB / XD
        XX6  = (YP - YQ) * (2.0 * XB + (YP - YQ) * (DBDZ - XB * DDDZ / XD)) / XD
        XX7  = 2.0 * XN1 * XC * DCDZ
        XX8  = 1.0 - (YP - YQ) * DCDZ / XC
        XX9  = DCDR / XC + DDDR / XD
        XX10 = XB * DFDR + XF * DBDR - XB * XF * DDDR / XD - 2.0 * XB * XF * DCDR / XC
        XX11 = 1.0 / XP + DCDR / XC
        XX12 = 2.0 * XNU_IN * XM - 1.5 * XN + 0.5 * XB * XF * ZZ / XDC2
        XX13 = XF * (YP - YQ) * DBDZ + XB * (YP - YQ) * DFDZ + 2.0 * XB * XF
        XX14 = 0.5 * XB * XF * ZZ * (2.0 * DCDZ / XC + DDDZ / XD) / XDC2
        XX15 = DCDZ * XX12 / XC
        XX16 = XP * XP * DSDR + 2.0 * XS * XP + ZZ * DVDR
        XX17 = 3.0 * XP * XP * DFDR + 6.0 * XP * XF + 3.0 * ZZ * DXMDR
        XX18 = 2.0 * XB * XB * XF * ZZ * (DDDR / XD + 2.0 * DCDR / XC) / XDC2
        XX19 = 2.0 * XB * ZZ * (XB * DFDR + 2.0 * XF * DBDR) / XDC2
        XX20 = 1.0 / XP + DCDR / XC + DDDR / XD
        XX21 = XP * XP * XS + ZZ * XV + XQ**4
        XX22 = 3.0 * (XP * XP * XF + ZZ * XM) - 2.0 * XB * XB * XF * ZZ / XDC2
        XX23 = -2.0 * XNU_IN * XX21 + XX22
        XX24 = XP * XP * DSDZ + ZZ * DVDZ + 2.0 * (YP - YQ) * XV
        XX25 = 3.0 * XP * XP * DFDZ + 3.0 * ZZ * DXMDZ + 6.0 * XM * (YP - YQ)
        XX26 = 2.0 * XB * XB * XF * ZZ * (DDDZ / XD + 2.0 * DCDZ / XC) / XDC2
        XX27 = XB * (YP - YQ) * DFDZ + 2.0 * XF * (YP - YQ) * DBDZ + 2.0 * XB * XF
        XX28 = 2.0 * XB * (YP - YQ) * XX27 / XDC2
        XX29 = (DCDZ / XC + DDDZ / XD) * XX23
        XX30 = DBDR - 2.0 * XB * DCDR / XC
        XX31 = 1.0 / XP + DCDR / XC + DDDR / XD
        XX32 = (YP - YQ) * DBDZ + 2.0 * XB - 2.0 * XB * (YP - YQ) * DCDZ / XC
        XX33 = 1.0 - (YP - YQ) * DCDZ / XC - (YP - YQ) * DDDZ / XD
        XX34 = XN4 * XD + XB * ZZ / XC**2
        XX35 = 2.0 * DBDR - XB * DDDR / XD - 2.0 * XB * DCDR / XC
        XX36 = 1.0 / XP + DCDR / XC + DDDR / XD
        XX37 = 3.0 * ZZ - XN4 * XB - 4.0 * XB * XB * ZZ / XDC2
        XX38 = 4.0 * XB * ZZ * ((YP - YQ) * (XB * DDDZ / XD + 2.0 * XB * DCDZ / XC - 2.0 * DBDZ) - 2.0 * XB) / XDC2
        XX39 = ZZ * (DHDR - 2.0 * XH * DCDR / XC) / XC**2
        XX40 = DCDR / XC + DDDR / XD
        XX41 = -XN3 * XD + XH * ZZ / XC**2
        XX42 = 2.0 * XH + (YP - YQ) * DHDZ - 2.0 * XH * (YP - YQ) * DCDZ / XC
        XX43 = DCDZ / XC + DDDZ / XD
        XX44 = 8.0 * XF * XP * XP * ZZ * (DDDR / XD + 2.0 * DCDR / XC) / XDC2
        XX45 = 8.0 * XP * ZZ * (XP * DFDR + 2.0 * XF) / XDC2
        XX46 = -ZZ + XN3 * XH + 8.0 * XF * XP * XP * ZZ / XDC2
        XX47 = 2.0 * XF * (YP - YQ) * DCDZ / XC + XF * (YP - YQ) * DDDZ / XD - 2.0 * XF - (YP - YQ) * DFDZ
        XX48 = 8.0 * XP * XP * (YP - YQ) * XX47 / XDC2
        XX49 = XD / XQ**2 + 2.0 * ZZ / XC**2
        XX50 = 4.0 * ZZ * (1.0 - (YP - YQ) * DCDZ / XC) / XC**2
        XX51 = 1.0 - (YP - YQ) * XX43
        XX52 = 2.0 * XB * DCDR / XC + XB * DDDR / XD - DBDR
        XX53 = 4.0 * (1.0 + XNU_IN) - XB / XQ**2 - 8.0 * XB * ZZ / XDC2
        XX54 = (YP - YQ) * (2.0 * XB * DCDZ / XC + XB * DDDZ / XD - DBDZ) - 2.0 * XB
        XX55 = DFDR - 2.0 * XF * DCDR / XC
        XX56 = -XN3 * XD - XF * ZZ / XC**2
        XX57 = 2.0 * XF * (YP - YQ) * DCDZ / XC - 2.0 * XF - (YP - YQ) * DFDZ
        XX58 = XB * DFDR + XF * DBDR - XB * XF * DDDR / XD - 2.0 * XB * XF * DCDR / XC
        XX59 = -3.0 * ZZ + XN3 * XF + 4.0 * XB * XF * ZZ / XDC2
        XX60 = 2.0 * XB * XF + (YP - YQ) * (XF * DBDZ + XB * DFDZ - XB * XF * DDDZ / XD - 2.0 * XB * XF * DCDZ / XC)
        XX61 = DBDR - XB * DDDR / XD - 2.0 * XB * DCDR / XC
        XX62 = XN3 + 4.0 * XB * ZZ / XDC2
        XX63 = 2.0 * XB + (YP - YQ) * (DBDZ - 2.0 * XB * DCDZ / XC - XB * DDDZ / XD)

        DRRKDR = PP1 * (2.0 * XN1 * XP - XX1 * XX2)
        DRRKDZ = PP1 * (8.0 * XN2 * (YP - YQ) - DCDZ * XX1 / XC)
        DRREDR = PP1 * (XX3 - ZZ * XX4 / XD - XX2 * XX5)
        DRREDZ = PP1 * (-XX7 - XX6 - XX5 * DCDZ / XC)
        DZRKDR = PP4 * XX2
        DZRKDZ = PP5 * XX8
        DZREDR = PP6 * (XH * DCDR / XC + XH * DDDR / XD + XH / XP - DHDR)
        DZREDZ = PP7 * (XH * (YP - YQ) * XX43 - XH - (YP - YQ) * DHDZ)
        DRZKDR = XA * (YP - YQ) * DCDR / (XQ * XC**2)
        DRZKDZ = XA * ((YP - YQ) * DCDZ / XC - 1.0) / (XQ * XC)
        DRZEDR = PP8 * (DFDR - XF * DCDR / XC - XF * DDDR / XD)
        DRZEDZ = PP9 * (XF + (YP - YQ) * DFDZ - (YP - YQ) * XF * (DCDZ / XC + DDDZ / XD))
        DZZKDR = -2.0 * XN1 * XA * DCDR / XC**2
        DZZKDZ = -2.0 * XN1 * XA * DCDZ / XC**2
        DZZEDR = -2.0 * XA * ZZ * XX9 / (XC * XD)
        DZZEDZ = PP10 * (2.0 - (YP - YQ) * DCDZ / XC - (YP - YQ) * DDDZ / XD)

        DUXXDR = UK(1) * DKDR + UE(1) * DEDR + ELLIPK * DRRKDR + ELLIPE * DRREDR
        DUXXDZ = UK(1) * DKDZ + UE(1) * DEDZ + ELLIPK * DRRKDZ + ELLIPE * DRREDZ
        DUXYDR = UK(2) * DKDR + UE(2) * DEDR + ELLIPK * DZRKDR + ELLIPE * DZREDR
        DUXYDZ = UK(2) * DKDZ + UE(2) * DEDZ + ELLIPK * DZRKDZ + ELLIPE * DZREDZ
        DUYXDR = UK(3) * DKDR + UE(3) * DEDR + ELLIPK * DRZKDR + ELLIPE * DRZEDR
        DUYXDZ = UK(3) * DKDZ + UE(3) * DEDZ + ELLIPK * DRZKDZ + ELLIPE * DRZEDZ
        DUYYDR = UK(4) * DKDR + UE(4) * DEDR + ELLIPK * DZZKDR + ELLIPE * DZZEDR
        DUYYDZ = UK(4) * DKDZ + UE(4) * DEDZ + ELLIPK * DZZKDZ + ELLIPE * DZZEDZ

        TT1  = XA / (XP * XQ * XQ * XC)
        TT2  = XA / (XP * XQ * XQ * XC * XD)
        TT3  = XA * (YP - YQ) / (XP * XQ * XC * XD)
        TT4  = XA / (XP * XQ * XC * XD)
        TT5  = XA / (XP * XC * XD)
        TT6  = XA * (YP - YQ) / (XC * XD)
        TT7  = XA / (XC * XD)
        TT8  = XA / (XQ * XC * XD)
        TT9  = 2.0 * XA * (YP - YQ)**3 / (XD * XC**3)
        TT10 = 2.0 * XA * ZZ / (XD * XC**3)
        TT11 = 2.0 * XA * (YP - YQ) / (XC * XD)
        TT12 = 2.0 * XA / (XC * XD)

        DTK1DR = TT1  * (2.0 * XNU_IN * DXMDR - 1.5 * DNDR + 0.5 * ZZ * XX10 / XDC2 - XX11 * XX12)
        DTK1DZ = TT1  * (2.0 * XNU_IN * DXMDZ - 1.5 * DNDZ + 0.5 * (YP - YQ) * XX13 / XDC2 - XX14 - XX15)
        DTE1DR = TT2  * (-2.0 * XNU_IN * XX16 + XX17 + XX18 - XX19 - XX20 * XX23)
        DTE1DZ = TT2  * (-2.0 * XNU_IN * XX24 + XX25 + XX26 - XX28 - XX29)
        DTK2DR = TT3  * (XN4 * DDDR + ZZ * XX30 / XC**2 - XX31 * XX34)
        DTK2DZ = TT4  * (XN4 * (YP - YQ) * DDDZ + ZZ * XX32 / XC**2 + XX33 * XX34)
        DTE2DR = TT3  * (-XN4 * DBDR - 4.0 * XB * ZZ * XX35 / XDC2 - XX36 * XX37)
        DTE2DZ = TT4  * (6.0 * ZZ - XN4 * (YP - YQ) * DBDZ + XX38 + XX33 * XX37)
        ! Corrected Becker p. 322 misprint: XX40 instead of XX4
        DTK3DR = TT5  * (-XN3 * DDDR + XX39 - (1.0 / XP + XX40) * XX41)
        DTK3DZ = TT5  * (-XN3 * DDDZ + (YP - YQ) * XX42 / XC**2 - XX43 * XX41)
        DTE3DR = TT5  * (XN3 * DHDR - XX44 + XX45 - (1.0 / XP + XX40) * XX46)
        DTE3DZ = TT5  * (-2.0 * (YP - YQ) + XN3 * DHDZ - XX48 - XX43 * XX46)
        DTK5DR = TT6  * (DDDR / XQ**2 - 4.0 * ZZ * DCDR / XC**3 - XX40 * XX49)
        DTK5DZ = TT7  * ((YP - YQ) * DDDZ / XQ**2 + XX50 + XX51 * XX49)
        DTE5DR = TT6  * (-DBDR / XQ**2 + 8.0 * ZZ * XX52 / XDC2 - XX40 * XX53)
        DTE5DZ = TT7  * (-(YP - YQ) * DBDZ / XQ**2 + 8.0 * ZZ * XX54 / XDC2 + XX51 * XX53)
        DTK6DR = TT8  * (-XN3 * DDDR - ZZ * XX55 / XC**2 - XX40 * XX56)
        DTK6DZ = TT8  * (-XN3 * DDDZ + (YP - YQ) * XX57 / XC**2 - XX43 * XX56)
        DTE6DR = TT8  * (XN3 * DFDR + 4.0 * ZZ * XX58 / XDC2 - XX40 * XX59)
        DTE6DZ = TT8  * (-6.0 * (YP - YQ) + XN3 * DFDZ + 4.0 * (YP - YQ) * XX60 / XDC2 - XX43 * XX59)
        DTK7DR = TT9  * (3.0 * DCDR / XC + DDDR / XD)
        DTK7DZ = TT10 * ((YP - YQ) * DDDZ / XD + 3.0 * (YP - YQ) * DCDZ / XC - 3.0)
        DTE7DR = TT11 * (4.0 * ZZ * XX61 / XDC2 - XX40 * XX62)
        DTE7DZ = TT12 * (4.0 * ZZ * XX63 / XDC2 + (1.0 - (YP - YQ) * XX43) * XX62)

        DT_DR(1) = TK(1) * DKDR + TE(1) * DEDR + ELLIPK * DTK1DR + ELLIPE * DTE1DR
        DT_DZ(1) = TK(1) * DKDZ + TE(1) * DEDZ + ELLIPK * DTK1DZ + ELLIPE * DTE1DZ
        DT_DR(2) = TK(2) * DKDR + TE(2) * DEDR + ELLIPK * DTK2DR + ELLIPE * DTE2DR
        DT_DZ(2) = TK(2) * DKDZ + TE(2) * DEDZ + ELLIPK * DTK2DZ + ELLIPE * DTE2DZ
        DT_DR(3) = TK(3) * DKDR + TE(3) * DEDR + ELLIPK * DTK3DR + ELLIPE * DTE3DR
        DT_DZ(3) = TK(3) * DKDZ + TE(3) * DEDZ + ELLIPK * DTK3DZ + ELLIPE * DTE3DZ
        DT_DR(4) = DT_DR(2)
        DT_DZ(4) = DT_DZ(2)
        DT_DR(5) = TK(5) * DKDR + TE(5) * DEDR + ELLIPK * DTK5DR + ELLIPE * DTE5DR
        DT_DZ(5) = TK(5) * DKDZ + TE(5) * DEDZ + ELLIPK * DTK5DZ + ELLIPE * DTE5DZ
        DT_DR(6) = TK(6) * DKDR + TE(6) * DEDR + ELLIPK * DTK6DR + ELLIPE * DTE6DR
        DT_DZ(6) = TK(6) * DKDZ + TE(6) * DEDZ + ELLIPK * DTK6DZ + ELLIPE * DTE6DZ
        DT_DR(7) = TK(7) * DKDR + TE(7) * DEDR + ELLIPK * DTK7DR + ELLIPE * DTE7DR
        DT_DZ(7) = TK(7) * DKDZ + TE(7) * DEDZ + ELLIPK * DTK7DZ + ELLIPE * DTE7DZ
        DT_DR(8) = DT_DR(6)
        DT_DZ(8) = DT_DZ(6)

        DTXXDR = 2.0 * XMU * (DT_DR(1) * XNORM + DT_DR(2) * YNORM)
        DTXXDZ = 2.0 * XMU * (DT_DZ(1) * XNORM + DT_DZ(2) * YNORM)
        DTXYDR = 2.0 * XMU * (DT_DR(3) * YNORM + DT_DR(4) * XNORM)
        DTXYDZ = 2.0 * XMU * (DT_DZ(3) * YNORM + DT_DZ(4) * XNORM)
        DTYXDR = 2.0 * XMU * (DT_DR(5) * XNORM + DT_DR(6) * YNORM)
        DTYXDZ = 2.0 * XMU * (DT_DZ(5) * XNORM + DT_DZ(6) * YNORM)
        DTYYDR = 2.0 * XMU * (DT_DR(7) * YNORM + DT_DR(8) * XNORM)
        DTYYDZ = 2.0 * XMU * (DT_DZ(7) * YNORM + DT_DZ(8) * XNORM)
    end subroutine DIFFAX_AXI

    !-------------------------------------------------------------------
    !> @brief Hyperbolic sine (sinh) coordinate transformation
    !>        (Johnston & Elliott, 2005) for near-singular integrals.
    !-------------------------------------------------------------------
    pure subroutine SINHTRANS(U, A, B_IN, XI, JT)
        implicit none
        real, intent(in)  :: U, A, B_IN
        real, intent(out) :: XI, JT
        real :: B, MI, ETA

        B = max(B_IN, 1.0e-8)

        MI  = 0.5 * (asinh((1.0 + A) / B) + asinh((1.0 - A) / B))
        ETA = 0.5 * (asinh((1.0 + A) / B) - asinh((1.0 - A) / B))
        XI  = A + B * sinh(MI * U - ETA)
        JT  = B * MI * cosh(MI * U - ETA)
    end subroutine SINHTRANS

    !-------------------------------------------------------------------
    !> @brief Finds the closest intrinsic coordinate A_XI in [-1, 1] and
    !>        scaled distance B_DIST = d_min / J(A_XI) from (RP, ZP) to
    !>        a straight or curved 3-node quadratic element.
    !-------------------------------------------------------------------
    pure subroutine CLOSEST_XI_ELEM(RP, ZP, R1, Z1, R2, Z2, R3, Z3, A_XI, B_DIST)
        implicit none
        real, intent(in)  :: RP, ZP, R1, Z1, R2, Z2, R3, Z3
        real, intent(out) :: A_XI, B_DIST

        real    :: AR, BR, AZ, BZ, DR_CH, DZ_CH, CHORD2
        real    :: XI, N1, N2, N3, RQ, ZQ, DR, DZ, D2R, D2Z, F1, F2, XJ0
        integer :: ITER

        AR = R3 - 2.0 * R2 + R1
        BR = 0.5 * (R3 - R1)
        AZ = Z3 - 2.0 * Z2 + Z1
        BZ = 0.5 * (Z3 - Z1)

        DR_CH  = R3 - R1
        DZ_CH  = Z3 - Z1
        CHORD2 = DR_CH**2 + DZ_CH**2
        if (CHORD2 > 1.0e-24) then
            XI = 2.0 * (DR_CH * (RP - R1) + DZ_CH * (ZP - Z1)) / CHORD2 - 1.0
        else
            XI = 0.0
        end if
        XI = max(-1.0, min(1.0, XI))

        ! Refine closest point on curved quadratic arc via 4 Newton steps
        D2R = AR
        D2Z = AZ
        do ITER = 1, 4
            N1 = 0.5 * XI * (XI - 1.0)
            N2 = 1.0 - XI * XI
            N3 = 0.5 * XI * (XI + 1.0)
            RQ = N1 * R1 + N2 * R2 + N3 * R3
            ZQ = N1 * Z1 + N2 * Z2 + N3 * Z3
            DR = XI * AR + BR
            DZ = XI * AZ + BZ
            F1 = (RQ - RP) * DR + (ZQ - ZP) * DZ
            F2 = DR * DR + DZ * DZ + (RQ - RP) * D2R + (ZQ - ZP) * D2Z
            if (F2 > 1.0e-20) then
                XI = max(-1.0, min(1.0, XI - F1 / F2))
            end if
        end do

        A_XI = XI
        N1   = 0.5 * A_XI * (A_XI - 1.0)
        N2   = 1.0 - A_XI * A_XI
        N3   = 0.5 * A_XI * (A_XI + 1.0)
        RQ   = N1 * R1 + N2 * R2 + N3 * R3
        ZQ   = N1 * Z1 + N2 * Z2 + N3 * Z3
        XJ0  = sqrt((A_XI * AR + BR)**2 + (A_XI * AZ + BZ)**2)
        B_DIST = sqrt((RQ - RP)**2 + (ZQ - ZP)**2) / max(XJ0, 1.0e-20)
    end subroutine CLOSEST_XI_ELEM

    !-------------------------------------------------------------------
    !> @brief Integrates axisymmetric kernels when the source point lies
    !>        on the symmetry axis (RP = 0, Becker Sec. 6.2.4 / PZAXIS).
    !-------------------------------------------------------------------
    subroutine PZAXIS_AXI(ZP, R1, Z1, R2, Z2, R3, Z3, NODO, HW, GW)
        implicit none
        real,    intent(in)  :: ZP, R1, Z1, R2, Z2, R3, Z3
        integer, intent(in)  :: NODO
        real,    intent(out) :: HW(2, 6), GW(2, 6)

        real    :: AR, BR, AZ, BZ, A_XI, B_DIST, XI, JT
        real    :: F(3), RQ, ZQ, DR, DZ, XJ, XNORM, YNORM, FACT
        real    :: XA, ZZ, XB, XU, UYX, UYY, XX, XA1, XA2, XA3, P1, P2, P3, P4, TYX, TYY
        integer :: IG, IC

        HW   = 0.0
        GW   = 0.0
        A_XI = 0.0
        B_DIST = 1.0

        AR = R3 - 2.0 * R2 + R1
        BR = 0.5 * (R3 - R1)
        AZ = Z3 - 2.0 * Z2 + Z1
        BZ = 0.5 * (Z3 - Z1)
        XA = 1.0 / (16.0 * PI * PI * GE * (1.0 - XNU))

        if (NODO == 0) then
            call CLOSEST_XI_ELEM(0.0, ZP, R1, Z1, R2, Z2, R3, Z3, A_XI, B_DIST)
        end if

        do IG = 1, NPG
            if (NODO == 0) then
                call SINHTRANS(GI(IG), A_XI, B_DIST, XI, JT)
            else
                XI = GI(IG)
                JT = 1.0
            end if

            F(1) = 0.5 * XI * (XI - 1.0)
            F(2) = 1.0 - XI * XI
            F(3) = 0.5 * XI * (XI + 1.0)

            RQ    = F(1) * R1 + F(2) * R2 + F(3) * R3
            ZQ    = F(1) * Z1 + F(2) * Z2 + F(3) * Z3
            DR    = XI * AR + BR
            DZ    = XI * AZ + BZ
            XJ    = sqrt(DR * DR + DZ * DZ)
            XNORM =  DZ / XJ
            YNORM = -DR / XJ

            ZZ = (ZP - ZQ)**2
            XB = sqrt(RQ * RQ + ZZ)
            if (XB <= 1.0e-30) cycle

            XU  = -PI * XA / XB
            UYX =  XU * (ZP - ZQ) * RQ / (XB * XB)
            UYY = -XU * (3.0 - 4.0 * XNU + ZZ / (XB * XB))

            XX  = PI * XA / (XB**3)
            XA1 =  XX * (ZP - ZQ)
            XA2 = -XX * RQ
            XA3 =  XX * (ZP - ZQ)
            P1  = XA1 * (2.0 + 2.0 * XNU - 3.0 * ZZ / (XB * XB))
            P2  = XA2 * (1.0 - 2.0 * XNU + 3.0 * ZZ / (XB * XB))
            P3  = XA3 * (1.0 - 2.0 * XNU + 3.0 * ZZ / (XB * XB))
            P4  = P2
            TYX = 2.0 * GE * (P1 * XNORM + P2 * YNORM)
            TYY = 2.0 * GE * (P3 * YNORM + P4 * XNORM)

            FACT = 2.0 * PI * XJ * JT * OME(IG) * RQ

            do IC = 1, 3
                GW(2, 2*IC - 1) = GW(2, 2*IC - 1) + FACT * F(IC) * UYX
                GW(2, 2*IC)     = GW(2, 2*IC)     + FACT * F(IC) * UYY
                if (IC /= NODO) then
                    HW(2, 2*IC - 1) = HW(2, 2*IC - 1) + FACT * F(IC) * TYX
                    HW(2, 2*IC)     = HW(2, 2*IC)     + FACT * F(IC) * TYY
                end if
            end do
        end do
    end subroutine PZAXIS_AXI

    !-------------------------------------------------------------------
    !> @brief Regular / near-singular axisymmetric boundary element
    !>        integration (NODO == 0, RP > 0) using 20-point Gauss
    !>        quadrature with the sinh transformation (SINHTRANS).
    !-------------------------------------------------------------------
    subroutine EXTINEQ_AXI(RP, ZP, R1, Z1, R2, Z2, R3, Z3, HW, GW)
        implicit none
        real, intent(in)  :: RP, ZP, R1, Z1, R2, Z2, R3, Z3
        real, intent(out) :: HW(2, 6), GW(2, 6)

        real :: AR, BR, AZ, BZ, A_XI, B_DIST, XI, JT
        real :: F(3), RQ, ZQ, DR, DZ, XJ, XNORM, YNORM, FACT
        real :: UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY
        real :: UK(4), UE(4), TK(8), TE(8), AM, ELLIPK, ELLIPE
        integer :: IG, IC

        HW = 0.0
        GW = 0.0

        AR = R3 - 2.0 * R2 + R1
        BR = 0.5 * (R3 - R1)
        AZ = Z3 - 2.0 * Z2 + Z1
        BZ = 0.5 * (Z3 - Z1)

        call CLOSEST_XI_ELEM(RP, ZP, R1, Z1, R2, Z2, R3, Z3, A_XI, B_DIST)

        do IG = 1, NPG
            call SINHTRANS(GI(IG), A_XI, B_DIST, XI, JT)

            F(1) = 0.5 * XI * (XI - 1.0)
            F(2) = 1.0 - XI * XI
            F(3) = 0.5 * XI * (XI + 1.0)

            RQ    = F(1) * R1 + F(2) * R2 + F(3) * R3
            ZQ    = F(1) * Z1 + F(2) * Z2 + F(3) * Z3
            DR    = XI * AR + BR
            DZ    = XI * AZ + BZ
            XJ    = sqrt(DR * DR + DZ * DZ)
            XNORM =  DZ / XJ
            YNORM = -DR / XJ

            if (RQ <= 1.0e-30) cycle

            call KERAXI_AXI(GE, XNU, RP, ZP, RQ, ZQ, XNORM, YNORM, 0, 0, 0.0, &
                            UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY, &
                            UK, UE, TK, TE, AM, ELLIPK, ELLIPE)

            FACT = 2.0 * PI * XJ * JT * OME(IG) * RQ

            do IC = 1, 3
                GW(1, 2*IC - 1) = GW(1, 2*IC - 1) + FACT * F(IC) * UXX
                GW(1, 2*IC)     = GW(1, 2*IC)     + FACT * F(IC) * UXY
                GW(2, 2*IC - 1) = GW(2, 2*IC - 1) + FACT * F(IC) * UYX
                GW(2, 2*IC)     = GW(2, 2*IC)     + FACT * F(IC) * UYY

                HW(1, 2*IC - 1) = HW(1, 2*IC - 1) + FACT * F(IC) * TXX
                HW(1, 2*IC)     = HW(1, 2*IC)     + FACT * F(IC) * TXY
                HW(2, 2*IC - 1) = HW(2, 2*IC - 1) + FACT * F(IC) * TYX
                HW(2, 2*IC)     = HW(2, 2*IC)     + FACT * F(IC) * TYY
            end do
        end do
    end subroutine EXTINEQ_AXI

    !-------------------------------------------------------------------
    !> @brief Singular axisymmetric boundary element integration
    !>        (NODO = 1, 2, or 3, RP > 0) splitting BOTH GW and
    !>        non-collocation HW into non-logarithmic (20-pt Gauss,
    !>        SINGU1) and logarithmic (10-pt Log-Gauss, SINGU2) parts.
    !-------------------------------------------------------------------
    subroutine LOCINEQ_AXI(RP, ZP, R1, Z1, R2, Z2, R3, Z3, NODO, HW, GW)
        implicit none
        real,    intent(in)  :: RP, ZP, R1, Z1, R2, Z2, R3, Z3
        integer, intent(in)  :: NODO
        real,    intent(out) :: HW(2, 6), GW(2, 6)

        real :: AR, BR, AZ, BZ, XI, COEFF, FN1, FN2, SI, XC2
        real :: F(3), RQ, ZQ, DR, DZ, XJ, XNORM, YNORM, FACT
        real :: UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY
        real :: UK(4), UE(4), TK(8), TE(8), AM, ELLIPK, ELLIPE
        integer :: IG, IC, ISUB, NSUB_LOG

        HW    = 0.0
        GW    = 0.0
        FN1   = 0.0
        FN2   = 0.0
        COEFF = 1.0
        XI    = 0.0

        AR = R3 - 2.0 * R2 + R1
        BR = 0.5 * (R3 - R1)
        AZ = Z3 - 2.0 * Z2 + Z1
        BZ = 0.5 * (Z3 - Z1)

        !---------------------------------------------------------------
        ! 1. Non-logarithmic singular part (ILOG = 0, Becker SINGU1)
        !---------------------------------------------------------------
        do IG = 1, NPG
            XI = GI(IG)

            select case (NODO)
            case (1)
                FN1 = (XI - 2.0) * R1 + 2.0 * (1.0 - XI) * R2 + XI * R3
                FN2 = (XI - 2.0) * Z1 + 2.0 * (1.0 - XI) * Z2 + XI * Z3
            case (2)
                FN1 = 0.5 * (XI - 1.0) * R1 - XI * R2 + 0.5 * (1.0 + XI) * R3
                FN2 = 0.5 * (XI - 1.0) * Z1 - XI * Z2 + 0.5 * (1.0 + XI) * Z3
            case (3)
                FN1 = -XI * R1 + 2.0 * (1.0 + XI) * R2 - (XI + 2.0) * R3
                FN2 = -XI * Z1 + 2.0 * (1.0 + XI) * Z2 - (XI + 2.0) * Z3
            end select

            F(1) = 0.5 * XI * (XI - 1.0)
            F(2) = 1.0 - XI * XI
            F(3) = 0.5 * XI * (XI + 1.0)

            RQ    = F(1) * R1 + F(2) * R2 + F(3) * R3
            ZQ    = F(1) * Z1 + F(2) * Z2 + F(3) * Z3
            DR    = XI * AR + BR
            DZ    = XI * AZ + BZ
            XJ    = sqrt(DR * DR + DZ * DZ)
            XNORM =  DZ / XJ
            YNORM = -DR / XJ

            if (RQ <= 1.0e-30) cycle

            XC2 = (RP + RQ)**2 + (ZP - ZQ)**2
            SI  = log(XC2) - log(FN1 * FN1 + FN2 * FN2)

            call KERAXI_AXI(GE, XNU, RP, ZP, RQ, ZQ, XNORM, YNORM, 1, 0, SI, &
                            UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY, &
                            UK, UE, TK, TE, AM, ELLIPK, ELLIPE)

            FACT = 2.0 * PI * XJ * OME(IG) * RQ

            do IC = 1, 3
                GW(1, 2*IC - 1) = GW(1, 2*IC - 1) + FACT * F(IC) * UXX
                GW(1, 2*IC)     = GW(1, 2*IC)     + FACT * F(IC) * UXY
                GW(2, 2*IC - 1) = GW(2, 2*IC - 1) + FACT * F(IC) * UYX
                GW(2, 2*IC)     = GW(2, 2*IC)     + FACT * F(IC) * UYY

                if (IC /= NODO) then
                    HW(1, 2*IC - 1) = HW(1, 2*IC - 1) + FACT * F(IC) * TXX
                    HW(1, 2*IC)     = HW(1, 2*IC)     + FACT * F(IC) * TXY
                    HW(2, 2*IC - 1) = HW(2, 2*IC - 1) + FACT * F(IC) * TYX
                    HW(2, 2*IC)     = HW(2, 2*IC)     + FACT * F(IC) * TYY
                end if
            end do
        end do

        !---------------------------------------------------------------
        ! 2. Logarithmic singular part (ILOG = 1, Becker SINGU2)
        !---------------------------------------------------------------
        NSUB_LOG = 1
        if (NODO == 2) NSUB_LOG = 2

        do ISUB = 1, NSUB_LOG
            do IG = 1, NPGL
                select case (NODO)
                case (1)
                    XI    = 2.0 * GIL(IG) - 1.0
                    COEFF = 2.0
                case (2)
                    if (ISUB == 1) then
                        XI =  GIL(IG)
                    else
                        XI = -GIL(IG)
                    end if
                    COEFF = 1.0
                case (3)
                    XI    = 1.0 - 2.0 * GIL(IG)
                    COEFF = 2.0
                end select

                F(1) = 0.5 * XI * (XI - 1.0)
                F(2) = 1.0 - XI * XI
                F(3) = 0.5 * XI * (XI + 1.0)

                RQ    = F(1) * R1 + F(2) * R2 + F(3) * R3
                ZQ    = F(1) * Z1 + F(2) * Z2 + F(3) * Z3
                DR    = XI * AR + BR
                DZ    = XI * AZ + BZ
                XJ    = sqrt(DR * DR + DZ * DZ)
                XNORM =  DZ / XJ
                YNORM = -DR / XJ

                if (RQ <= 1.0e-30) cycle

                call KERAXI_AXI(GE, XNU, RP, ZP, RQ, ZQ, XNORM, YNORM, 1, 1, 0.0, &
                                UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY, &
                                UK, UE, TK, TE, AM, ELLIPK, ELLIPE)

                FACT = 2.0 * PI * COEFF * XJ * OMEL(IG) * RQ

                do IC = 1, 3
                    GW(1, 2*IC - 1) = GW(1, 2*IC - 1) + FACT * F(IC) * UXX
                    GW(1, 2*IC)     = GW(1, 2*IC)     + FACT * F(IC) * UXY
                    GW(2, 2*IC - 1) = GW(2, 2*IC - 1) + FACT * F(IC) * UYX
                    GW(2, 2*IC)     = GW(2, 2*IC)     + FACT * F(IC) * UYY

                    if (IC /= NODO) then
                        HW(1, 2*IC - 1) = HW(1, 2*IC - 1) + FACT * F(IC) * TXX
                        HW(1, 2*IC)     = HW(1, 2*IC)     + FACT * F(IC) * TXY
                        HW(2, 2*IC - 1) = HW(2, 2*IC - 1) + FACT * F(IC) * TYX
                        HW(2, 2*IC)     = HW(2, 2*IC)     + FACT * F(IC) * TYY
                    end if
                end do
            end do
        end do
    end subroutine LOCINEQ_AXI

    !-------------------------------------------------------------------
    !> @brief Evaluates interior displacement kernels (HW, GW) and all 4
    !>        axisymmetric stress kernels (DRR, DZZ, DRZ, DTT; SRR, SZZ,
    !>        SRZ, STT) over a 3-node boundary element via SINHTRANS,
    !>        KERAXI_AXI, DIFFAX_AXI, and 3D axisymmetric Hooke's law.
    !-------------------------------------------------------------------
    subroutine SIGMAEQ_AXI(RP_IN, ZP, R1, Z1, R2, Z2, R3, Z3, &
                           HW, GW, DRR, DZZ, DRZ, DTT, SRR, SZZ, SRZ, STT)
        implicit none
        real, intent(in)  :: RP_IN, ZP, R1, Z1, R2, Z2, R3, Z3
        real, intent(out) :: HW(2, 6), GW(2, 6)
        real, intent(out) :: DRR(6), DZZ(6), DRZ(6), DTT(6)
        real, intent(out) :: SRR(6), SZZ(6), SRZ(6), STT(6)

        real :: RP, AR, BR, AZ, BZ, A_XI, B_DIST, XI, JT
        real :: F(3), RQ, ZQ, DR, DZ, XJ, XNORM, YNORM, FACT, XN1
        real :: UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY
        real :: UK(4), UE(4), TK(8), TE(8), AM, ELLIPK, ELLIPE
        real :: DUXXDR, DUXXDZ, DUXYDR, DUXYDZ, DUYXDR, DUYXDZ, DUYYDR, DUYYDZ
        real :: DTXXDR, DTXXDZ, DTXYDR, DTXYDZ, DTYXDR, DTYXDZ, DTYYDR, DTYYDZ
        real :: DT_DR(8), DT_DZ(8)
        real :: EU1, EU2, ET1, ET2
        real :: D_RR(2), D_ZZ(2), D_RZ(2), D_TT(2)
        real :: S_RR(2), S_ZZ(2), S_RZ(2), S_TT(2)
        integer :: IG, IC, DIR, J

        HW  = 0.0; GW  = 0.0
        DRR = 0.0; DZZ = 0.0; DRZ = 0.0; DTT = 0.0
        SRR = 0.0; SZZ = 0.0; SRZ = 0.0; STT = 0.0

        ! Safe radial coordinate if an internal point is placed on r = 0
        RP  = max(RP_IN, 1.0e-6 * DMAX)
        XN1 = XNU / (1.0 - 2.0 * XNU)

        AR = R3 - 2.0 * R2 + R1
        BR = 0.5 * (R3 - R1)
        AZ = Z3 - 2.0 * Z2 + Z1
        BZ = 0.5 * (Z3 - Z1)

        call CLOSEST_XI_ELEM(RP, ZP, R1, Z1, R2, Z2, R3, Z3, A_XI, B_DIST)

        do IG = 1, NPG
            call SINHTRANS(GI(IG), A_XI, B_DIST, XI, JT)

            F(1) = 0.5 * XI * (XI - 1.0)
            F(2) = 1.0 - XI * XI
            F(3) = 0.5 * XI * (XI + 1.0)

            RQ    = F(1) * R1 + F(2) * R2 + F(3) * R3
            ZQ    = F(1) * Z1 + F(2) * Z2 + F(3) * Z3
            DR    = XI * AR + BR
            DZ    = XI * AZ + BZ
            XJ    = sqrt(DR * DR + DZ * DZ)
            XNORM =  DZ / XJ
            YNORM = -DR / XJ

            if (RQ <= 1.0e-30) cycle

            call KERAXI_AXI(GE, XNU, RP, ZP, RQ, ZQ, XNORM, YNORM, 0, 0, 0.0, &
                            UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY, &
                            UK, UE, TK, TE, AM, ELLIPK, ELLIPE)

            call DIFFAX_AXI(GE, XNU, RP, ZP, RQ, ZQ, XNORM, YNORM, &
                            UK, UE, TK, TE, AM, ELLIPK, ELLIPE, &
                            DUXXDR, DUXXDZ, DUXYDR, DUXYDZ, DUYXDR, DUYXDZ, DUYYDR, DUYYDZ, &
                            DTXXDR, DTXXDZ, DTXYDR, DTXYDZ, DTYXDR, DTYXDZ, DTYYDR, DTYYDZ, &
                            DT_DR, DT_DZ)

            ! Volumetric dilatations for U (traction kernels -> D) and T (displacement kernels -> S)
            EU1 = DUXXDR + DUYXDZ + UXX / RP
            EU2 = DUXYDR + DUYYDZ + UXY / RP
            ET1 = DTXXDR + DTYXDZ + TXX / RP
            ET2 = DTXYDR + DTYYDZ + TXY / RP

            D_RR(1) = 2.0 * GE * (DUXXDR + XN1 * EU1)
            D_ZZ(1) = 2.0 * GE * (DUYXDZ + XN1 * EU1)
            D_RZ(1) = GE * (DUXXDZ + DUYXDR)
            D_TT(1) = 2.0 * GE * (UXX / RP + XN1 * EU1)

            D_RR(2) = 2.0 * GE * (DUXYDR + XN1 * EU2)
            D_ZZ(2) = 2.0 * GE * (DUYYDZ + XN1 * EU2)
            D_RZ(2) = GE * (DUXYDZ + DUYYDR)
            D_TT(2) = 2.0 * GE * (UXY / RP + XN1 * EU2)

            S_RR(1) = 2.0 * GE * (DTXXDR + XN1 * ET1)
            S_ZZ(1) = 2.0 * GE * (DTYXDZ + XN1 * ET1)
            S_RZ(1) = GE * (DTXXDZ + DTYXDR)
            S_TT(1) = 2.0 * GE * (TXX / RP + XN1 * ET1)

            S_RR(2) = 2.0 * GE * (DTXYDR + XN1 * ET2)
            S_ZZ(2) = 2.0 * GE * (DTYYDZ + XN1 * ET2)
            S_RZ(2) = GE * (DTXYDZ + DTYYDR)
            S_TT(2) = 2.0 * GE * (TXY / RP + XN1 * ET2)

            FACT = 2.0 * PI * XJ * JT * OME(IG) * RQ

            do IC = 1, 3
                GW(1, 2*IC - 1) = GW(1, 2*IC - 1) + FACT * F(IC) * UXX
                GW(1, 2*IC)     = GW(1, 2*IC)     + FACT * F(IC) * UXY
                GW(2, 2*IC - 1) = GW(2, 2*IC - 1) + FACT * F(IC) * UYX
                GW(2, 2*IC)     = GW(2, 2*IC)     + FACT * F(IC) * UYY

                HW(1, 2*IC - 1) = HW(1, 2*IC - 1) + FACT * F(IC) * TXX
                HW(1, 2*IC)     = HW(1, 2*IC)     + FACT * F(IC) * TXY
                HW(2, 2*IC - 1) = HW(2, 2*IC - 1) + FACT * F(IC) * TYX
                HW(2, 2*IC)     = HW(2, 2*IC)     + FACT * F(IC) * TYY

                do DIR = 1, 2
                    J      = 2 * IC - 2 + DIR
                    DRR(J) = DRR(J) + FACT * F(IC) * D_RR(DIR)
                    DZZ(J) = DZZ(J) + FACT * F(IC) * D_ZZ(DIR)
                    DRZ(J) = DRZ(J) + FACT * F(IC) * D_RZ(DIR)
                    DTT(J) = DTT(J) + FACT * F(IC) * D_TT(DIR)

                    SRR(J) = SRR(J) + FACT * F(IC) * S_RR(DIR)
                    SZZ(J) = SZZ(J) + FACT * F(IC) * S_ZZ(DIR)
                    SRZ(J) = SRZ(J) + FACT * F(IC) * S_RZ(DIR)
                    STT(J) = STT(J) + FACT * F(IC) * S_TT(DIR)
                end do
            end do
        end do
    end subroutine SIGMAEQ_AXI

    !-------------------------------------------------------------------
    !> @brief Rearranges FI and DFI to store boundary displacements and
    !>        tractions, computes axisymmetric boundary stresses (and
    !>        boundary rows of ASIG_MAT & ESIG_MAT), and evaluates
    !>        displacements, stresses, AU_MAT, and ASIG_MAT at internal
    !>        points.
    !-------------------------------------------------------------------
    subroutine INTEREQ()
        implicit none
        real :: HW(2, 6), GW(2, 6)
        real :: DRR(6), DZZ(6), DRZ(6), DTT(6)
        real :: SRR(6), SZZ(6), SRZ(6), STT(6)
        real :: CH, S_RR, S_ZZ, S_RZ, S_TT, AXIS_TOL
        integer :: EL, I, J, K, ISG0
        integer :: NO1, NO2, NO3, NODE_LOC, DIR, NO_GLOB, COL_H, COL_G
        integer :: FIRST_DOF_LOC(NN)

        AXIS_TOL = 1.0e-12 * DMAX

        ! Save boundary unknown solution vector X_B before rearranging FI and DFI
        X_B = FI

        ! Rearrange FI and DFI so FI stores all boundary displacements (u_r, u_z)
        ! and DFI stores all element nodal tractions (t_r, t_z)
        FIRST_DOF_LOC = 0
        do EL = 1, NE
            do NODE_LOC = 1, 3
                NO_GLOB = CONEC(EL, NODE_LOC)
                do DIR = 1, 2
                    J     = 2 * NODE_LOC - 2 + DIR
                    COL_G = 6 * EL - 6 + J
                    COL_H = 2 * NO_GLOB - 2 + DIR

                    if (KODE(COL_G) <= 0) then
                        if (FIRST_DOF_LOC(COL_H) == 0) then
                            FIRST_DOF_LOC(COL_H) = COL_G
                            CH         = FI(COL_H) * GE
                            FI(COL_H)  = DFI(COL_G)
                            DFI(COL_G) = CH
                        else
                            DFI(COL_G) = DFI(FIRST_DOF_LOC(COL_H))
                        end if
                    end if
                end do
            end do
        end do

        ! Compute boundary nodal stresses [sigma_rr, sigma_zz, sigma_rz, sigma_tt, sigma_vm]
        ! and boundary rows of ASIG_MAT & ESIG_MAT
        call BOUND_STRESS()

        ! Store normalized elastic boundary stresses in ESTRS(1:4, 1:N)
        do I = 1, N
            ESTRS(1, I) = SBOU(I, 1) / (2.0 * GE)
            ESTRS(2, I) = SBOU(I, 2) / (2.0 * GE)
            ESTRS(3, I) = SBOU(I, 3) / (2.0 * GE)
            ESTRS(4, I) = SBOU(I, 4) / (2.0 * GE)
        end do

        ! Evaluate internal point displacements, stresses, AU_MAT, and ASIG_MAT
        if (L == 0) return

        !$omp parallel do default(shared) &
        !$omp private(K, EL, NO1, NO2, NO3, NODE_LOC, NO_GLOB, DIR, J, COL_G, COL_H, &
        !$omp         HW, GW, DRR, DZZ, DRZ, DTT, SRR, SZZ, SRZ, STT, &
        !$omp         S_RR, S_ZZ, S_RZ, S_TT, ISG0) &
        !$omp schedule(dynamic)
        do K = 1, L
            DSOL(2*K - 1) = 0.0
            DSOL(2*K)     = 0.0
            SSOL(4*K - 3) = 0.0
            SSOL(4*K - 2) = 0.0
            SSOL(4*K - 1) = 0.0
            SSOL(4*K)     = 0.0
            ISG0          = NSIG * (N + K - 1)

            do EL = 1, NE
                NO1 = CONEC(EL, 1)
                NO2 = CONEC(EL, 2)
                NO3 = CONEC(EL, 3)

                call SIGMAEQ_AXI(CX(K), CY(K), X(NO1), Y(NO1), X(NO2), Y(NO2), &
                                 X(NO3), Y(NO3), HW, GW, &
                                 DRR, DZZ, DRZ, DTT, SRR, SZZ, SRZ, STT)

                do NODE_LOC = 1, 3
                    NO_GLOB = CONEC(EL, NODE_LOC)
                    do DIR = 1, 2
                        J     = 2 * NODE_LOC - 2 + DIR
                        COL_G = 6 * EL - 6 + J
                        COL_H = 2 * NO_GLOB - 2 + DIR

                        DSOL(2*K - 1) = DSOL(2*K - 1) + GW(1, J) * DFI(COL_G) - HW(1, J) * FI(COL_H)
                        DSOL(2*K)     = DSOL(2*K)     + GW(2, J) * DFI(COL_G) - HW(2, J) * FI(COL_H)

                        SSOL(4*K - 3) = SSOL(4*K - 3) + DRR(J) * DFI(COL_G) - SRR(J) * FI(COL_H)
                        SSOL(4*K - 2) = SSOL(4*K - 2) + DZZ(J) * DFI(COL_G) - SZZ(J) * FI(COL_H)
                        SSOL(4*K - 1) = SSOL(4*K - 1) + DRZ(J) * DFI(COL_G) - SRZ(J) * FI(COL_H)
                        SSOL(4*K)     = SSOL(4*K)     + DTT(J) * DFI(COL_G) - STT(J) * FI(COL_H)

                        if (NCELL > 0) then
                            if (FIRST_G_DOF(COL_H) == 0) then
                                ! COL_H unknown is boundary displacement u(COL_H)
                                AU_MAT(2*K - 1, COL_H)  = AU_MAT(2*K - 1, COL_H)  - HW(1, J)
                                AU_MAT(2*K,     COL_H)  = AU_MAT(2*K,     COL_H)  - HW(2, J)
                                ASIG_MAT(ISG0+1, COL_H) = ASIG_MAT(ISG0+1, COL_H) - SRR(J) / (2.0 * GE)
                                ASIG_MAT(ISG0+2, COL_H) = ASIG_MAT(ISG0+2, COL_H) - SZZ(J) / (2.0 * GE)
                                ASIG_MAT(ISG0+3, COL_H) = ASIG_MAT(ISG0+3, COL_H) - SRZ(J) / (2.0 * GE)
                                ASIG_MAT(ISG0+4, COL_H) = ASIG_MAT(ISG0+4, COL_H) - STT(J) / (2.0 * GE)
                            else if (KODE(COL_G) <= 0) then
                                ! COL_H unknown is normalized boundary traction t(COL_G) / GE
                                AU_MAT(2*K - 1, COL_H)  = AU_MAT(2*K - 1, COL_H)  + GW(1, J) * GE
                                AU_MAT(2*K,     COL_H)  = AU_MAT(2*K,     COL_H)  + GW(2, J) * GE
                                ASIG_MAT(ISG0+1, COL_H) = ASIG_MAT(ISG0+1, COL_H) + 0.5 * DRR(J)
                                ASIG_MAT(ISG0+2, COL_H) = ASIG_MAT(ISG0+2, COL_H) + 0.5 * DZZ(J)
                                ASIG_MAT(ISG0+3, COL_H) = ASIG_MAT(ISG0+3, COL_H) + 0.5 * DRZ(J)
                                ASIG_MAT(ISG0+4, COL_H) = ASIG_MAT(ISG0+4, COL_H) + 0.5 * DTT(J)
                            end if
                        end if
                    end do
                end do
            end do

            ! Exact symmetry cleanup if internal point lies on r = 0
            if (CX(K) <= AXIS_TOL) then
                DSOL(2*K - 1) = 0.0
                SSOL(4*K - 1) = 0.0
                SSOL(4*K)     = SSOL(4*K - 3)
                if (NCELL > 0) then
                    AU_MAT(2*K - 1, 1:NN)  = 0.0
                    ASIG_MAT(ISG0+3, 1:NN) = 0.0
                    ASIG_MAT(ISG0+4, 1:NN) = ASIG_MAT(ISG0+1, 1:NN)
                end if
            end if

            S_RR = SSOL(4*K - 3)
            S_ZZ = SSOL(4*K - 2)
            S_RZ = SSOL(4*K - 1)
            S_TT = SSOL(4*K)

            ESTRS(1, N + K) = S_RR / (2.0 * GE)
            ESTRS(2, N + K) = S_ZZ / (2.0 * GE)
            ESTRS(3, N + K) = S_RZ / (2.0 * GE)
            ESTRS(4, N + K) = S_TT / (2.0 * GE)

            SVM_INT(K) = sqrt(0.5 * ((S_RR - S_ZZ)**2 + (S_ZZ - S_TT)**2 + (S_TT - S_RR)**2) + &
                              3.0 * S_RZ**2)
        end do
        !$omp end parallel do

    end subroutine INTEREQ

    !-------------------------------------------------------------------
    !> @brief Derivatives of 1D continuous quadratic shape functions
    !>        with respect to intrinsic coordinate QSI in [-1, 1].
    !-------------------------------------------------------------------
    pure subroutine CALC_DFFORMA(QSI, DN1DQSI, DN2DQSI, DN3DQSI)
        implicit none
        real, intent(in)  :: QSI
        real, intent(out) :: DN1DQSI, DN2DQSI, DN3DQSI

        DN1DQSI =  QSI - 0.5
        DN2DQSI = -2.0 * QSI
        DN3DQSI =  QSI + 0.5
    end subroutine CALC_DFFORMA

    !-------------------------------------------------------------------
    !> @brief Computes axisymmetric boundary stresses [sigma_rr,
    !>        sigma_zz, sigma_rz, sigma_tt, sigma_vm] from local
    !>        tangential-normal-hoop Hooke's law (including hoop strain
    !>        eps_tt = u_r / r and L'Hopital limit on r = 0), and
    !>        assembles boundary rows of ASIG_MAT and ESIG_MAT (PBSCOEF).
    !-------------------------------------------------------------------
    subroutine BOUND_STRESS()
        implicit none
        integer :: EL, NO, NO1, NO2, NO3, NO_GLOBAL, I
        integer :: ID, M_GLOB, J, COL_H, COL_H_R, COL_G
        integer :: MP, M, N_IDX, K_IDX, L_IDX, NTM3, ROW_S, COL_S, ISG0
        integer :: NODE_COUNT(N)
        real :: R1, Z1, R2, Z2, R3, Z3, RP_NODE, AXIS_TOL
        real :: QSI, DN1DQSI, DN2DQSI, DN3DQSI, DN_LOC(3)
        real :: DRDQSI, DZDQSI, DGAMADQSI
        real :: SR_TAN, SZ_TAN, NR_VEC, NZ_VEC
        real :: COSL(2, 2), S_GLOB(2, 2)
        real :: TR, TZ, T1_TAN, T2_NRM, E11_TAN, E33_HOOP, S11_TAN, S33_HOOP
        real :: U_EL(2, 3), DU1_DGAM, DUR_DGAM
        real :: S_RR, S_ZZ, S_RZ, S_TT, TM, TM4, TRM, HOOP_COEF

        SBOU       = 0.0
        NODE_COUNT = 0
        AXIS_TOL   = 1.0e-12 * DMAX

        if (NCELL > 0) then
            ASIG_MAT(1:NSIG*N, 1:NN)   = 0.0
            ESIG_MAT(1:NSIG*N, 1:NTSF) = 0.0
        end if

        do EL = 1, NE
            NO1 = CONEC(EL, 1)
            NO2 = CONEC(EL, 2)
            NO3 = CONEC(EL, 3)

            R1 = X(NO1); Z1 = Y(NO1)
            R2 = X(NO2); Z2 = Y(NO2)
            R3 = X(NO3); Z3 = Y(NO3)

            U_EL(1, 1) = FI(2*NO1 - 1); U_EL(2, 1) = FI(2*NO1)
            U_EL(1, 2) = FI(2*NO2 - 1); U_EL(2, 2) = FI(2*NO2)
            U_EL(1, 3) = FI(2*NO3 - 1); U_EL(2, 3) = FI(2*NO3)

            do NO = 1, 3
                QSI = real(NO - 2)
                call CALC_DFFORMA(QSI, DN1DQSI, DN2DQSI, DN3DQSI)

                DRDQSI    = DN1DQSI * R1 + DN2DQSI * R2 + DN3DQSI * R3
                DZDQSI    = DN1DQSI * Z1 + DN2DQSI * Z2 + DN3DQSI * Z3
                DGAMADQSI = sqrt(DRDQSI**2 + DZDQSI**2)

                ! Local basis: 1' = unit tangent (SR_TAN, SZ_TAN), 2' = outward normal (NR_VEC, NZ_VEC)
                SR_TAN =  DRDQSI / DGAMADQSI
                SZ_TAN =  DZDQSI / DGAMADQSI
                NR_VEC =  SZ_TAN
                NZ_VEC = -SR_TAN

                COSL(1, 1) = SR_TAN; COSL(1, 2) = SZ_TAN
                COSL(2, 1) = NR_VEC; COSL(2, 2) = NZ_VEC

                DN_LOC(1) = DN1DQSI / DGAMADQSI
                DN_LOC(2) = DN2DQSI / DGAMADQSI
                DN_LOC(3) = DN3DQSI / DGAMADQSI

                NO_GLOBAL = CONEC(EL, NO)
                RP_NODE   = X(NO_GLOBAL)
                ISG0      = NSIG * (NO_GLOBAL - 1)

                TR = DFI(6*EL - 6 + 2*NO - 1)
                TZ = DFI(6*EL - 6 + 2*NO)

                ! Local shear traction t_1' and normal traction t_2' = sigma_2'2'
                T1_TAN = SR_TAN * TR + SZ_TAN * TZ
                T2_NRM = NR_VEC * TR + NZ_VEC * TZ

                ! Tangential strain eps_1'1' = d(u_1')/dGamma
                DU1_DGAM = 0.0
                DUR_DGAM = 0.0
                do ID = 1, 3
                    DU1_DGAM = DU1_DGAM + DN_LOC(ID) * (SR_TAN * U_EL(1, ID) + SZ_TAN * U_EL(2, ID))
                    DUR_DGAM = DUR_DGAM + DN_LOC(ID) * U_EL(1, ID)
                end do
                E11_TAN = DU1_DGAM

                ! Hoop strain eps_tt = u_r / r (with exact L'Hopital limit du_r/dr on r = 0)
                if (RP_NODE > AXIS_TOL) then
                    E33_HOOP = U_EL(1, NO) / RP_NODE
                else if (abs(SR_TAN) > 1.0e-6) then
                    E33_HOOP = DUR_DGAM / SR_TAN
                else
                    E33_HOOP = 0.0
                end if

                ! 3D axisymmetric elastic Hooke's law in local (1', 2', theta) coordinates
                S11_TAN  = (2.0 * GE / PR1) * (E11_TAN + PR * E33_HOOP) + (PR / PR1) * T2_NRM
                S33_HOOP = (2.0 * GE / PR1) * (PR * E11_TAN + E33_HOOP) + (PR / PR1) * T2_NRM

                ! Rotate in-plane stress tensor from (1', 2') to global (r, z)
                do M = 1, 2
                    do N_IDX = 1, 2
                        S_GLOB(M, N_IDX) = COSL(1, M) * COSL(1, N_IDX) * S11_TAN + &
                                           (COSL(1, M) * COSL(2, N_IDX) + COSL(2, M) * COSL(1, N_IDX)) * T1_TAN + &
                                           COSL(2, M) * COSL(2, N_IDX) * T2_NRM
                    end do
                end do

                SBOU(NO_GLOBAL, 1)    = SBOU(NO_GLOBAL, 1) + S_GLOB(1, 1)
                SBOU(NO_GLOBAL, 2)    = SBOU(NO_GLOBAL, 2) + S_GLOB(2, 2)
                SBOU(NO_GLOBAL, 3)    = SBOU(NO_GLOBAL, 3) + S_GLOB(1, 2)
                SBOU(NO_GLOBAL, 4)    = SBOU(NO_GLOBAL, 4) + S33_HOOP
                NODE_COUNT(NO_GLOBAL) = NODE_COUNT(NO_GLOBAL) + 1

                !-------------------------------------------------------
                ! Assemble boundary rows of ASIG_MAT and ESIG_MAT
                !-------------------------------------------------------
                if (NCELL > 0) then
                    ! 1a. Tangential strain displacement sensitivity (d(u_1')/dGamma)
                    do ID = 1, 3
                        M_GLOB = CONEC(EL, ID)
                        do J = 1, 2
                            COL_H = 2 * M_GLOB - 2 + J
                            if (FIRST_G_DOF(COL_H) == 0) then
                                MP = 0
                                do M = 1, 2
                                    do N_IDX = M, 2
                                        MP    = MP + 1
                                        ROW_S = INX(MP)
                                        TM    = (1.0 / PR1) * COSL(1, M) * COSL(1, N_IDX) * &
                                                COSL(1, J) * DN_LOC(ID)
                                        ASIG_MAT(ISG0 + ROW_S, COL_H) = ASIG_MAT(ISG0 + ROW_S, COL_H) + TM
                                    end do
                                end do
                                TM4 = (PR / PR1) * COSL(1, J) * DN_LOC(ID)
                                ASIG_MAT(ISG0 + 4, COL_H) = ASIG_MAT(ISG0 + 4, COL_H) + TM4
                            end if
                        end do
                    end do

                    ! 1b. Axisymmetric hoop strain displacement sensitivity (eps_tt = u_r / r)
                    if (RP_NODE > AXIS_TOL) then
                        COL_H_R = 2 * NO_GLOBAL - 1
                        if (FIRST_G_DOF(COL_H_R) == 0) then
                            HOOP_COEF = 1.0 / RP_NODE
                            MP = 0
                            do M = 1, 2
                                do N_IDX = M, 2
                                    MP    = MP + 1
                                    ROW_S = INX(MP)
                                    TM    = (PR / PR1) * COSL(1, M) * COSL(1, N_IDX) * HOOP_COEF
                                    ASIG_MAT(ISG0 + ROW_S, COL_H_R) = ASIG_MAT(ISG0 + ROW_S, COL_H_R) + TM
                                end do
                            end do
                            ASIG_MAT(ISG0 + 4, COL_H_R) = ASIG_MAT(ISG0 + 4, COL_H_R) + (1.0 / PR1) * HOOP_COEF
                        end if
                    else if (abs(SR_TAN) > 1.0e-6) then
                        do ID = 1, 3
                            M_GLOB  = CONEC(EL, ID)
                            COL_H_R = 2 * M_GLOB - 1
                            if (FIRST_G_DOF(COL_H_R) == 0) then
                                HOOP_COEF = DN_LOC(ID) / SR_TAN
                                MP = 0
                                do M = 1, 2
                                    do N_IDX = M, 2
                                        MP    = MP + 1
                                        ROW_S = INX(MP)
                                        TM    = (PR / PR1) * COSL(1, M) * COSL(1, N_IDX) * HOOP_COEF
                                        ASIG_MAT(ISG0 + ROW_S, COL_H_R) = ASIG_MAT(ISG0 + ROW_S, COL_H_R) + TM
                                    end do
                                end do
                                ASIG_MAT(ISG0 + 4, COL_H_R) = ASIG_MAT(ISG0 + 4, COL_H_R) + (1.0 / PR1) * HOOP_COEF
                            end if
                        end do
                    end if

                    ! 2. Traction sensitivity coefficients (when unknown is t / GE)
                    do J = 1, 2
                        COL_G = 6 * EL - 6 + 2 * NO - 2 + J
                        COL_H = 2 * NO_GLOBAL - 2 + J
                        if (KODE(COL_G) <= 0) then
                            MP = 0
                            do M = 1, 2
                                do N_IDX = M, 2
                                    MP    = MP + 1
                                    ROW_S = INX(MP)
                                    TM    = 0.5 * ((COSL(2, M) * COSL(1, N_IDX) + &
                                                    COSL(1, M) * COSL(2, N_IDX)) * COSL(1, J) + &
                                                   (DLT(M, N_IDX) - (PR2 / PR1) * &
                                                    COSL(1, M) * COSL(1, N_IDX)) * COSL(2, J))
                                    ASIG_MAT(ISG0 + ROW_S, COL_H) = ASIG_MAT(ISG0 + ROW_S, COL_H) + TM
                                end do
                            end do
                            TM4 = 0.5 * (PR / PR1) * COSL(2, J)
                            ASIG_MAT(ISG0 + 4, COL_H) = ASIG_MAT(ISG0 + 4, COL_H) + TM4
                        end if
                    end do

                    ! 3. Initial plastic stress coefficients on boundary (PBSCOEF, Eqs. 9.19 & 9.20)
                    MP = 0
                    do M = 1, 2
                        do N_IDX = M, 2
                            MP    = MP + 1
                            ROW_S = INX(MP)
                            NTM3  = 0
                            do K_IDX = 1, 2
                                do L_IDX = K_IDX, 2
                                    NTM3  = NTM3 + 1
                                    COL_S = INX(NTM3)
                                    TRM   = COSL(1, M) * COSL(1, N_IDX) * &
                                            (DLT(K_IDX, L_IDX) - (1.0 / PR1) * COSL(2, K_IDX) * COSL(2, L_IDX))
                                    ESIG_MAT(ISG0 + ROW_S, ISG0 + COL_S) = &
                                        ESIG_MAT(ISG0 + ROW_S, ISG0 + COL_S) - TRM * (2.0 - DLT(K_IDX, L_IDX))
                                end do
                            end do
                        end do
                    end do
                    NTM3 = 0
                    do K_IDX = 1, 2
                        do L_IDX = K_IDX, 2
                            NTM3  = NTM3 + 1
                            COL_S = INX(NTM3)
                            ESIG_MAT(ISG0 + 4, ISG0 + COL_S) = &
                                ESIG_MAT(ISG0 + 4, ISG0 + COL_S) + &
                                (PR / PR1) * COSL(2, K_IDX) * COSL(2, L_IDX) * (2.0 - DLT(K_IDX, L_IDX))
                        end do
                    end do
                    ESIG_MAT(ISG0 + 4, ISG0 + 4) = ESIG_MAT(ISG0 + 4, ISG0 + 4) - 1.0
                end if
            end do
        end do

        ! Average across shared element end-nodes and evaluate von Mises equivalent stress
        do I = 1, N
            if (NODE_COUNT(I) > 0) then
                SBOU(I, 1:4) = SBOU(I, 1:4) / real(NODE_COUNT(I))
                if (NCELL > 0) then
                    ISG0 = NSIG * (I - 1)
                    ASIG_MAT(ISG0+1:ISG0+NSIG, 1:NN)   = ASIG_MAT(ISG0+1:ISG0+NSIG, 1:NN)   / real(NODE_COUNT(I))
                    ESIG_MAT(ISG0+1:ISG0+NSIG, 1:NTSF) = ESIG_MAT(ISG0+1:ISG0+NSIG, 1:NTSF) / real(NODE_COUNT(I))
                end if
            end if
            S_RR = SBOU(I, 1)
            S_ZZ = SBOU(I, 2)
            S_RZ = SBOU(I, 3)
            S_TT = SBOU(I, 4)
            SBOU(I, 5) = sqrt(0.5 * ((S_RR - S_ZZ)**2 + (S_ZZ - S_TT)**2 + (S_TT - S_RR)**2) + &
                              3.0 * S_RZ**2)
        end do

    end subroutine BOUND_STRESS

    !===================================================================
    ! STEP 4: AXISYMMETRIC INITIAL-STRESS DOMAIN CELL INTEGRATION
    !===================================================================

    !-------------------------------------------------------------------
    !> @brief Computes axisymmetric initial-stress influence matrices
    !>        EB_MAT, EU_MAT, and interior rows of ESIG_MAT over
    !>        quadratic internal cells (NODC = 6 triangles or 8 quads).
    !-------------------------------------------------------------------
    subroutine NL_COEFS()
        implicit none

        write(*, '(/10X, "Forming Axisymmetric PLASTIC Coefficient Matrices (NCELL=", I4, ", NODC=", I2, ")...")') &
            NCELL, NODC

        ! 1. Initial-stress coefficients E_ikl^axi for boundary & interior displacements (NTU = 4)
        call INT_CELL_AXI(4, 2, 1, NTP)

        ! 2. Initial-stress coefficients E_ijkl^axi for interior stresses (NTU = 5)
        if (L > 0) then
            call INT_CELL_AXI(5, NSIG, N + 1, NTP)
        end if
    end subroutine NL_COEFS

    !-------------------------------------------------------------------
    !> @brief Integrates axisymmetric initial-stress kernels E_ikl^axi
    !>        (NTU = 4) or E_ijkl^axi (NTU = 5) over all domain cells
    !>        in parallel using OpenMP, including toroidal CPV
    !>        singularity subtraction and convective free terms F_ijkl.
    !-------------------------------------------------------------------
    subroutine INT_CELL_AXI(NTU, NROW, NBEG, NEND)
        implicit none
        integer, intent(in) :: NTU, NROW, NBEG, NEND

        integer :: IPOIN, ICELL, ID, LND, NCS, I, J, K, L_IDX, NP, JP, MP, IP_COL, NGS_SING
        real    :: RLEVL, AXIS_TOL, CP(2), CK(2, NODC), PKERN(6, NSIG * NODC), ROW_COEF(NROW, NTSF), TERM

        RLEVL    = real(2 - 5 + NTU) ! RLEVL = 1 for NTU=4, 2 for NTU=5
        AXIS_TOL = 1.0e-12 * DMAX

        NGS_SING = 8
        if (NAUTO > 0) then
            NGS_SING = min(10, NAUTO)
        else if (NAUTO < 0) then
            NGS_SING = min(10, max(8, iabs(NAUTO)))
        end if

        !$omp parallel do default(shared) &
        !$omp private(IPOIN, ICELL, ID, LND, NCS, I, J, K, L_IDX, NP, JP, MP, IP_COL, &
        !$omp         CP, CK, PKERN, ROW_COEF, TERM) &
        !$omp schedule(dynamic)
        do IPOIN = NBEG, NEND
            CP(1:2)                  = CD(1:2, IPOIN)
            ROW_COEF(1:NROW, 1:NTSF) = 0.0

            do ICELL = 1, NCELL
                PKERN(1:NROW, 1:NSIG*NODC) = 0.0
                NCS = 0
                do ID = 1, NODC
                    LND = LNDC(ID, ICELL)
                    if (LND == IPOIN) NCS = ID
                    CK(1:2, ID) = CD(1:2, LND)
                end do

                if (NCS == 0) then
                    call ADAPTINT_CELL_AXI(NODC, CK, CP, NTU, RLEVL, NGS_SING, PKERN)
                else
                    call SIN_CELL_AXI(NODC, NCS, NTU, CK, CP, RLEVL, NGS_SING, PKERN)
                end if

                ! Assemble cell nodal contributions into ROW_COEF
                do ID = 1, NODC
                    NP = NSIG * (LNDC(ID, ICELL) - 1)
                    JP = NSIG * (ID - 1)
                    do I = 1, NROW
                        MP = I
                        if (NTU == 5) MP = INX(I)
                        do J = 1, NSIG
                            ROW_COEF(I, NP + J) = ROW_COEF(I, NP + J) + RE(J) * PKERN(MP, JP + INX(J))
                        end do
                    end do
                end do
            end do

            ! Enforce exact symmetry on r_p = 0 if collocation point lies on the z-axis
            if (CP(1) <= AXIS_TOL) then
                if (NTU == 4) then
                    ROW_COEF(1, 1:NTSF) = 0.0
                else if (NTU == 5) then
                    ROW_COEF(3, 1:NTSF) = 0.0
                    ROW_COEF(4, 1:NTSF) = ROW_COEF(1, 1:NTSF)
                end if
            end if

            ! Convective + initial-stress free terms F_ijkl^sigma for interior stresses (NTU == 5)
            ! matching the toroidal (meridian-circle) CPV exclusion neighborhood
            if (NTU == 5) then
                IP_COL = NSIG * (IPOIN - 1)
                NP     = 0
                do K = 1, 2
                    do L_IDX = K, 2
                        NP = NP + 1
                        MP = 0
                        do I = 1, 2
                            do J = I, 2
                                MP   = MP + 1
                                TERM = -1.0 / (8.0 * PR1) * (2.0 - DLT(K, L_IDX)) * &
                                       (0.5 * CJUP * (DLT(I, K) * DLT(J, L_IDX) + DLT(I, L_IDX) * DLT(J, K)) + &
                                        (1.0 - GAM * PR) * DLT(I, J) * DLT(K, L_IDX))
                                ROW_COEF(INX(MP), IP_COL + INX(NP)) = &
                                    ROW_COEF(INX(MP), IP_COL + INX(NP)) + TERM
                            end do
                        end do
                        ROW_COEF(4, IP_COL + INX(NP)) = &
                            ROW_COEF(4, IP_COL + INX(NP)) + (PR / (2.0 * PR1)) * DLT(K, L_IDX)
                    end do
                end do
                ROW_COEF(4, IP_COL + 4) = ROW_COEF(4, IP_COL + 4) - 1.0
            end if

            ! Store assembled rows in EB_MAT / EU_MAT (NTU == 4) or ESIG_MAT (NTU == 5)
            if (NTU == 4) then
                if (IPOIN <= N) then
                    EB_MAT(2*IPOIN - 1, 1:NTSF) = ROW_COEF(1, 1:NTSF)
                    EB_MAT(2*IPOIN,     1:NTSF) = ROW_COEF(2, 1:NTSF)
                else
                    EU_MAT(2*(IPOIN - N) - 1, 1:NTSF) = ROW_COEF(1, 1:NTSF)
                    EU_MAT(2*(IPOIN - N),     1:NTSF) = ROW_COEF(2, 1:NTSF)
                end if
            else if (NTU == 5) then
                ESIG_MAT(NSIG*(IPOIN - 1) + 1 : NSIG*IPOIN, 1:NTSF) = ROW_COEF(1:NSIG, 1:NTSF)
            end if
        end do
        !$omp end parallel do

    end subroutine INT_CELL_AXI

    !-------------------------------------------------------------------
    !> @brief Evaluates shape functions SHAP(1:NODC_IN) and relative
    !>        position vector RI = X(XI) - CP in the (r, z) plane for
    !>        NODC_IN = 6 (triangle), 8 (quadrilateral), or 4 (sub-quad).
    !-------------------------------------------------------------------
    pure subroutine SHAPEF_CELL_2D(NODC_IN, XI, CK, CP, SHAP, RI, R2)
        implicit none
        integer, intent(in) :: NODC_IN
        real, intent(in)    :: XI(2), CK(2, NODC_IN), CP(2)
        real, intent(out)   :: SHAP(NODC_IN), RI(2), R2

        integer :: I, ID
        real    :: L1, L2, L3, C1, C2, WL

        if (NODC_IN == 6) then
            L1      = XI(1)
            L2      = XI(2)
            L3      = 1.0 - L1 - L2
            SHAP(1) = L1 * (2.0 * L1 - 1.0)
            SHAP(2) = L2 * (2.0 * L2 - 1.0)
            SHAP(3) = L3 * (2.0 * L3 - 1.0)
            SHAP(4) = 4.0 * L1 * L2
            SHAP(5) = 4.0 * L2 * L3
            SHAP(6) = 4.0 * L3 * L1
        else
            do I = 1, 4
                C1      = CORDL_QUAD(1, I)
                C2      = CORDL_QUAD(2, I)
                SHAP(I) = 0.25 * (1.0 + C1 * XI(1)) * (1.0 + C2 * XI(2))
            end do
            if (NODC_IN == 8) then
                do I = 1, 4
                    C1        = CORDL_QUAD(1, I)
                    C2        = CORDL_QUAD(2, I)
                    SHAP(I)   = SHAP(I) * (C1 * XI(1) + C2 * XI(2) - 1.0)
                    C1        = CORDL_QUAD(1, I + 4)
                    C2        = CORDL_QUAD(2, I + 4)
                    WL        = C1 * XI(1) + C2 * XI(2)
                    SHAP(I+4) = 0.5 * (WL + 1.0) * (1.0 - (C1 * XI(2))**2 - (C2 * XI(1))**2)
                end do
            end if
        end if

        R2 = 0.0
        do I = 1, 2
            RI(I) = -CP(I)
            do ID = 1, NODC_IN
                RI(I) = RI(I) + SHAP(ID) * CK(I, ID)
            end do
            R2 = R2 + RI(I) * RI(I)
        end do
    end subroutine SHAPEF_CELL_2D

    !-------------------------------------------------------------------
    !> @brief Evaluates shape function derivatives DN(2, NODC_IN),
    !>        Jacobian matrix GD(2, 2), and area Jacobian FJCB in the
    !>        (r, z) meridian plane for NODC_IN = 6, 8, or 4.
    !-------------------------------------------------------------------
    pure subroutine DSHAPE_CELL_2D(NODC_IN, XI, CK, FJCB, DN, GD)
        implicit none
        integer, intent(in) :: NODC_IN
        real, intent(in)    :: XI(2), CK(2, NODC_IN)
        real, intent(out)   :: FJCB, DN(2, NODC_IN), GD(2, 2)

        integer :: I, J, ID
        real    :: L1, L2, L3, C1, C2, S, T

        if (NODC_IN == 6) then
            L1       = XI(1)
            L2       = XI(2)
            L3       = 1.0 - L1 - L2
            DN(1, 1) =  4.0 * L1 - 1.0;        DN(2, 1) =  0.0
            DN(1, 2) =  0.0;                   DN(2, 2) =  4.0 * L2 - 1.0
            DN(1, 3) = -(4.0 * L3 - 1.0);      DN(2, 3) = -(4.0 * L3 - 1.0)
            DN(1, 4) =  4.0 * L2;              DN(2, 4) =  4.0 * L1
            DN(1, 5) = -4.0 * L2;              DN(2, 5) =  4.0 * (L3 - L2)
            DN(1, 6) =  4.0 * (L3 - L1);       DN(2, 6) = -4.0 * L1
        else
            do I = 1, 4
                C1       = CORDL_QUAD(1, I)
                C2       = CORDL_QUAD(2, I)
                DN(1, I) = 0.25 * C1 * (1.0 + C2 * XI(2))
                DN(2, I) = 0.25 * C2 * (1.0 + C1 * XI(1))
            end do
            if (NODC_IN == 8) then
                do I = 1, 4
                    C1         = CORDL_QUAD(1, I)
                    C2         = CORDL_QUAD(2, I)
                    S          = C1 * XI(1) + C2 * XI(2) - 1.0
                    DN(1, I)   = DN(1, I) * S + 0.25 * (1.0 + C1 * XI(1)) * (1.0 + C2 * XI(2)) * C1
                    DN(2, I)   = DN(2, I) * S + 0.25 * (1.0 + C1 * XI(1)) * (1.0 + C2 * XI(2)) * C2
                    C1         = CORDL_QUAD(1, I + 4)
                    C2         = CORDL_QUAD(2, I + 4)
                    S          = 1.0 + C1 * XI(1) + C2 * XI(2)
                    T          = 1.0 - (C1 * XI(2))**2 - (C2 * XI(1))**2
                    DN(1, I+4) = 0.5 * C1 * T - C2 * C2 * XI(1) * S
                    DN(2, I+4) = 0.5 * C2 * T - C1 * C1 * XI(2) * S
                end do
            end if
        end if

        do I = 1, 2
            do J = 1, 2
                GD(I, J) = 0.0
                do ID = 1, NODC_IN
                    GD(I, J) = GD(I, J) + DN(J, ID) * CK(I, ID)
                end do
            end do
        end do

        FJCB = abs(GD(1, 1) * GD(2, 2) - GD(1, 2) * GD(2, 1))
    end subroutine DSHAPE_CELL_2D

    !-------------------------------------------------------------------
    !> @brief Evaluates 1D line shape functions and outward normal on a
    !>        3-node quadratic cell side [node1(-1), node2(+1), node3(0)].
    !-------------------------------------------------------------------
    pure subroutine SHAPEF_SIDE_2D(XI1, CSID, CP, SHAP_S, RI, R2, COSB, FJCB)
        implicit none
        real, intent(in)  :: XI1, CSID(2, 3), CP(2)
        real, intent(out) :: SHAP_S(3), RI(2), R2, COSB(2), FJCB

        real :: DN_S(3), GD_S(2)
        integer :: I, ID

        SHAP_S(1) = -0.5 * XI1 * (1.0 - XI1)
        SHAP_S(2) =  0.5 * XI1 * (1.0 + XI1)
        SHAP_S(3) =  1.0 - XI1 * XI1

        DN_S(1) = -0.5 * (1.0 - 2.0 * XI1)
        DN_S(2) =  0.5 * (1.0 + 2.0 * XI1)
        DN_S(3) = -2.0 * XI1

        R2 = 0.0
        do I = 1, 2
            RI(I)   = -CP(I)
            GD_S(I) = 0.0
            do ID = 1, 3
                RI(I)   = RI(I)   + SHAP_S(ID) * CSID(I, ID)
                GD_S(I) = GD_S(I) + DN_S(ID)   * CSID(I, ID)
            end do
            R2 = R2 + RI(I) * RI(I)
        end do

        FJCB    = sqrt(GD_S(1)**2 + GD_S(2)**2)
        COSB(1) =  GD_S(2) / FJCB
        COSB(2) = -GD_S(1) / FJCB
    end subroutine SHAPEF_SIDE_2D

    !-------------------------------------------------------------------
    !> @brief Adaptive Gauss quadrature with automatic sub-cell
    !>        subdivision over a non-singular axisymmetric cell
    !>        (NODC_IN = 6 triangle or NODC_IN = 8 quadrilateral).
    !-------------------------------------------------------------------
    subroutine ADAPTINT_CELL_AXI(NODC_IN, CK, CP, NTU, RLEVL, NGS_SING, PKERN)
        implicit none
        integer, intent(in)    :: NODC_IN, NTU, NGS_SING
        real,    intent(in)    :: CK(2, NODC_IN), CP(2), RLEVL
        real,    intent(inout) :: PKERN(6, NSIG * NODC_IN)

        integer, parameter :: MGAUS = 10
        integer :: ISID, IG, I, J, ISUB1, ISUB2, NGSP1, NGSP2, NSUB1, NSUB2, ID
        integer :: N1_S, N2_S, N3_S, DUMMY_SUB
        real    :: POSG1(MGAUS), WEIT1(MGAUS), POSG2(MGAUS), WEIT2(MGAUS)
        real    :: CSID(2, 3), SHAP_S(3), RI(2), COSB(2), SHAP(NODC_IN), DN(2, NODC_IN), GD(2, 2)
        real    :: SHAP4(4), DN4(2, 4), CSUB(2, 4), XIC(2), XI(2), ETA(2)
        real    :: AL(2), DGS(2), AVL, DISL, R2, FJCB, FJCBL, WJCB
        real    :: LA(2), LB(2), LC(2), CEN_L(2), H_STEP, RHO, S_PAR, AREA2

        call GAUSSV(NGS_SING, POSG1, WEIT1)

        if (NODC_IN == 6) then
            AVL = 0.0
            do ISID = 1, 3
                N1_S = NODEF_TRI(1, ISID)
                N2_S = NODEF_TRI(2, ISID)
                N3_S = NODEF_TRI(3, ISID)
                CSID(:, 1) = CK(:, N1_S)
                CSID(:, 2) = CK(:, N2_S)
                CSID(:, 3) = CK(:, N3_S)
                AL(1) = 0.0
                do IG = 1, NGS_SING
                    call SHAPEF_SIDE_2D(POSG1(IG), CSID, CP, SHAP_S, RI, R2, COSB, FJCB)
                    AL(1) = AL(1) + FJCB * WEIT1(IG)
                end do
                AVL = AVL + AL(1) / 3.0
            end do
            AL(1) = AVL; AL(2) = AVL

            call MINDIST_TRI_2D(CK, CP, AVL, XIC, DISL)
            call CHOSEGP_1D(RLEVL, AVL, DISL, 1, MGAUS, NGSP1, NSUB1)

            if (NSUB1 == 1) then
                call GAUSSV(NGSP1, POSG1, WEIT1)
                LA = [1.0, 0.0]; LB = [0.0, 1.0]; LC = [0.0, 0.0]
                do I = 1, NGSP1
                    RHO   = 0.5 * (1.0 + POSG1(I))
                    FJCBL = 0.25 * RHO
                    do J = 1, NGSP1
                        S_PAR = 0.5 * (1.0 + POSG1(J))
                        XI(1) = (1.0 - RHO) * LC(1) + RHO * ((1.0 - S_PAR) * LA(1) + S_PAR * LB(1))
                        XI(2) = (1.0 - RHO) * LC(2) + RHO * ((1.0 - S_PAR) * LA(2) + S_PAR * LB(2))
                        call SHAPEF_CELL_2D(6, XI, CK, CP, SHAP, RI, R2)
                        call DSHAPE_CELL_2D(6, XI, CK, FJCB, DN, GD)
                        WJCB = FJCB * FJCBL * WEIT1(I) * WEIT1(J)
                        call EVAL_KE_AXI(CP, RI, R2, WJCB, 6, NTU, 0, SHAP, PKERN)
                    end do
                end do
            else
                H_STEP = 1.0 / real(NSUB1)
                AREA2  = H_STEP * H_STEP
                do ISUB1 = 0, NSUB1 - 1
                    do ISUB2 = 0, NSUB1 - 1 - ISUB1
                        ! 1. Upward sub-triangle
                        LA = [real(ISUB1 + 1) * H_STEP, real(ISUB2)     * H_STEP]
                        LB = [real(ISUB1)     * H_STEP, real(ISUB2 + 1) * H_STEP]
                        LC = [real(ISUB1)     * H_STEP, real(ISUB2)     * H_STEP]
                        CEN_L = (LA + LB + LC) / 3.0
                        call SHAPEF_CELL_2D(6, CEN_L, CK, CP, SHAP, RI, R2)
                        call CHOSEGP_1D(RLEVL, AVL / real(NSUB1), sqrt(R2), 0, MGAUS, NGSP1, NSUB2)
                        call GAUSSV(NGSP1, POSG1, WEIT1)
                        do I = 1, NGSP1
                            RHO   = 0.5 * (1.0 + POSG1(I))
                            FJCBL = 0.25 * RHO * AREA2
                            do J = 1, NGSP1
                                S_PAR = 0.5 * (1.0 + POSG1(J))
                                XI(1) = (1.0 - RHO) * LC(1) + RHO * ((1.0 - S_PAR) * LA(1) + S_PAR * LB(1))
                                XI(2) = (1.0 - RHO) * LC(2) + RHO * ((1.0 - S_PAR) * LA(2) + S_PAR * LB(2))
                                call SHAPEF_CELL_2D(6, XI, CK, CP, SHAP, RI, R2)
                                call DSHAPE_CELL_2D(6, XI, CK, FJCB, DN, GD)
                                WJCB = FJCB * FJCBL * WEIT1(I) * WEIT1(J)
                                call EVAL_KE_AXI(CP, RI, R2, WJCB, 6, NTU, 0, SHAP, PKERN)
                            end do
                        end do

                        ! 2. Downward sub-triangle (if inside reference triangle)
                        if (ISUB1 + ISUB2 < NSUB1 - 1) then
                            LA = [real(ISUB1 + 1) * H_STEP, real(ISUB2)     * H_STEP]
                            LB = [real(ISUB1)     * H_STEP, real(ISUB2 + 1) * H_STEP]
                            LC = [real(ISUB1 + 1) * H_STEP, real(ISUB2 + 1) * H_STEP]
                            CEN_L = (LA + LB + LC) / 3.0
                            call SHAPEF_CELL_2D(6, CEN_L, CK, CP, SHAP, RI, R2)
                            call CHOSEGP_1D(RLEVL, AVL / real(NSUB1), sqrt(R2), 0, MGAUS, NGSP1, NSUB2)
                            call GAUSSV(NGSP1, POSG1, WEIT1)
                            do I = 1, NGSP1
                                RHO   = 0.5 * (1.0 + POSG1(I))
                                FJCBL = 0.25 * RHO * AREA2
                                do J = 1, NGSP1
                                    S_PAR = 0.5 * (1.0 + POSG1(J))
                                    XI(1) = (1.0 - RHO) * LC(1) + RHO * ((1.0 - S_PAR) * LA(1) + S_PAR * LB(1))
                                    XI(2) = (1.0 - RHO) * LC(2) + RHO * ((1.0 - S_PAR) * LA(2) + S_PAR * LB(2))
                                    call SHAPEF_CELL_2D(6, XI, CK, CP, SHAP, RI, R2)
                                    call DSHAPE_CELL_2D(6, XI, CK, FJCB, DN, GD)
                                    WJCB = FJCB * FJCBL * WEIT1(I) * WEIT1(J)
                                    call EVAL_KE_AXI(CP, RI, R2, WJCB, 6, NTU, 0, SHAP, PKERN)
                                end do
                            end do
                        end if
                    end do
                end do
            end if

        else
            ! 8-node quadrilateral cell
            AVL = 0.0
            do ISID = 1, 2
                AL(ISID) = 0.0
                XI       = 0.0
                do IG = 1, NGS_SING
                    XI(ISID) = POSG1(IG)
                    call DSHAPE_CELL_2D(8, XI, CK, FJCB, DN, GD)
                    FJCB     = sqrt(GD(1, ISID)**2 + GD(2, ISID)**2)
                    AL(ISID) = AL(ISID) + FJCB * WEIT1(IG)
                end do
                AVL = AVL + 0.5 * AL(ISID)
            end do

            call MINDIST_QUAD_2D(8, CK, CP, AVL, XIC, DISL)
            call CHOSEGP_1D(RLEVL, AL(1), DISL, 1, MGAUS, NGSP1, NSUB1)
            call CHOSEGP_1D(RLEVL, AL(2), DISL, 1, MGAUS, NGSP2, NSUB2)

            if (NSUB1 + NSUB2 == 2) then
                call GAUSSV(NGSP1, POSG1, WEIT1)
                call GAUSSV(NGSP2, POSG2, WEIT2)
                do J = 1, NGSP2
                    do I = 1, NGSP1
                        XI = [POSG1(I), POSG2(J)]
                        call SHAPEF_CELL_2D(8, XI, CK, CP, SHAP, RI, R2)
                        call DSHAPE_CELL_2D(8, XI, CK, FJCB, DN, GD)
                        WJCB = FJCB * WEIT1(I) * WEIT2(J)
                        call EVAL_KE_AXI(CP, RI, R2, WJCB, 8, NTU, 0, SHAP, PKERN)
                    end do
                end do
            else
                DGS(1) = 2.0 / real(NSUB1)
                DGS(2) = 2.0 / real(NSUB2)
                AL(1)  = AL(1) / real(NSUB1)
                AL(2)  = AL(2) / real(NSUB2)
                do ID = 1, 4
                    CSUB(2, ID) = -1.0 + (CORDL_QUAD(2, ID) + 1.0) / real(NSUB2)
                end do
                do ISUB2 = 1, NSUB2
                    do ID = 1, 4
                        CSUB(1, ID) = -1.0 + (CORDL_QUAD(1, ID) + 1.0) / real(NSUB1)
                    end do
                    do ISUB1 = 1, NSUB1
                        call MINDIST_QUAD_2D(4, CSUB, XIC, 1.0, XI, DISL)
                        call SHAPEF_CELL_2D(4, XI, CSUB, [0.0, 0.0], SHAP4, RI, R2)
                        call SHAPEF_CELL_2D(8, RI, CK, CP, SHAP, XI, R2)
                        call CHOSEGP_1D(RLEVL, AL(1), sqrt(R2), 0, MGAUS, NGSP1, DUMMY_SUB)
                        call CHOSEGP_1D(RLEVL, AL(2), sqrt(R2), 0, MGAUS, NGSP2, DUMMY_SUB)
                        call GAUSSV(NGSP1, POSG1, WEIT1)
                        call GAUSSV(NGSP2, POSG2, WEIT2)
                        do J = 1, NGSP2
                            do I = 1, NGSP1
                                ETA = [POSG1(I), POSG2(J)]
                                call SHAPEF_CELL_2D(4, ETA, CSUB, [0.0, 0.0], SHAP4, XI, R2)
                                call DSHAPE_CELL_2D(4, ETA, CSUB, FJCBL, DN4, GD)
                                call SHAPEF_CELL_2D(8, XI, CK, CP, SHAP, RI, R2)
                                call DSHAPE_CELL_2D(8, XI, CK, FJCB, DN, GD)
                                WJCB = FJCB * FJCBL * WEIT1(I) * WEIT2(J)
                                call EVAL_KE_AXI(CP, RI, R2, WJCB, 8, NTU, 0, SHAP, PKERN)
                            end do
                        end do
                        CSUB(1, 1:4) = CSUB(1, 1:4) + DGS(1)
                    end do
                    CSUB(2, 1:4) = CSUB(2, 1:4) + DGS(2)
                end do
            end if
        end if

    end subroutine ADAPTINT_CELL_AXI

    !-------------------------------------------------------------------
    !> @brief Singular cell integration (NCS > 0) for axisymmetric cells
    !>        (NODC_IN = 6 triangles or NODC_IN = 8 quadrilaterals)
    !>        combining polar/degenerate sub-triangle regularization of
    !>        (2*pi*r_q * E_ijkl^axi * N_a - delta_{a,NCS} * E_ijkl^2D)
    !>        with the non-adjacent boundary integral CELL_BOUND_2D.
    !-------------------------------------------------------------------
    subroutine SIN_CELL_AXI(NODC_IN, NCS, NTU, CK, CP, RLEVL, NGS_SING, PKERN)
        implicit none
        integer, intent(in)    :: NODC_IN, NCS, NTU, NGS_SING
        real,    intent(in)    :: CK(2, NODC_IN), CP(2), RLEVL
        real,    intent(inout) :: PKERN(6, NSIG * NODC_IN)

        integer :: MSUB, ISN, ISUB, ID, I, J, N1_S, N2_S, N3_S
        integer :: NSB(4)
        real    :: POSG(10), WEIT(10), CSID(2, 3), CSUB(2, 4), XIS(2), LA(2), LB(2), LC(2)
        real    :: ETA(2), XI(2), RI(2), SHAP4(4), DN4(2, 4), SHAP(NODC_IN), DN(2, NODC_IN), GD(2, 2)
        real    :: R2, FJCB, FJCBL, WJCB, RHO, S_PAR, AREA2, AXIS_TOL

        ISN      = NCS
        if (NTU == 4) ISN = 0
        AXIS_TOL = 1.0e-12 * DMAX

        call GAUSSV(NGS_SING, POSG, WEIT)

        if (NODC_IN == 6) then
            MSUB = 3
            LC   = CORDL_TRI(1:2, NCS)
            do ISUB = 1, MSUB
                NSB(ISUB) = 1
                do ID = 1, 3
                    if (NODEF_TRI(ID, ISUB) == NCS) NSB(ISUB) = 0
                end do
                if (NSB(ISUB) == 0) cycle

                N1_S = NODEF_TRI(1, ISUB)
                N2_S = NODEF_TRI(2, ISUB)
                N3_S = NODEF_TRI(3, ISUB)

                ! Line integral of leading 2D CPV part over non-adjacent cell side
                if (NTU == 5 .and. CP(1) > AXIS_TOL) then
                    CSID(1:2, 1) = CK(1:2, N1_S)
                    CSID(1:2, 2) = CK(1:2, N2_S)
                    CSID(1:2, 3) = CK(1:2, N3_S)
                    call CELL_BOUND_2D(NODC_IN, NTU, ISN, CP, CSID, RLEVL, NGS_SING, PKERN)
                end if

                ! Polar/Duffy degenerate sub-triangle collapsing at singular node LC
                LA    = CORDL_TRI(1:2, N1_S)
                LB    = CORDL_TRI(1:2, N2_S)
                AREA2 = abs((LA(1) - LC(1)) * (LB(2) - LC(2)) - (LA(2) - LC(2)) * (LB(1) - LC(1)))

                do I = 1, NGS_SING
                    RHO   = 0.5 * (1.0 + POSG(I))
                    FJCBL = 0.25 * RHO * AREA2
                    do J = 1, NGS_SING
                        S_PAR = 0.5 * (1.0 + POSG(J))
                        XI(1) = (1.0 - RHO) * LC(1) + RHO * ((1.0 - S_PAR) * LA(1) + S_PAR * LB(1))
                        XI(2) = (1.0 - RHO) * LC(2) + RHO * ((1.0 - S_PAR) * LA(2) + S_PAR * LB(2))
                        call SHAPEF_CELL_2D(6, XI, CK, CP, SHAP, RI, R2)
                        call DSHAPE_CELL_2D(6, XI, CK, FJCB, DN, GD)
                        WJCB = FJCB * FJCBL * WEIT(I) * WEIT(J)
                        call EVAL_KE_AXI(CP, RI, R2, WJCB, 6, NTU, ISN, SHAP, PKERN)
                    end do
                end do
            end do

        else
            ! 8-node quadrilateral cell
            MSUB = 4
            XIS  = CORDL_QUAD(1:2, NCS)
            do ISUB = 1, MSUB
                NSB(ISUB) = 1
                do ID = 1, 3
                    if (NODEF_QUAD(ID, ISUB) == NCS) NSB(ISUB) = 0
                end do
                if (NSB(ISUB) == 0) cycle

                N1_S = NODEF_QUAD(1, ISUB)
                N2_S = NODEF_QUAD(2, ISUB)
                N3_S = NODEF_QUAD(3, ISUB)

                if (NTU == 5 .and. CP(1) > AXIS_TOL) then
                    CSID(1:2, 1) = CK(1:2, N1_S)
                    CSID(1:2, 2) = CK(1:2, N2_S)
                    CSID(1:2, 3) = CK(1:2, N3_S)
                    call CELL_BOUND_2D(NODC_IN, NTU, ISN, CP, CSID, RLEVL, NGS_SING, PKERN)
                end if

                ! Collapse quad vertices not on side ISUB onto singular node XIS
                do ID = 1, 4
                    if (ID == N1_S .or. ID == N2_S) then
                        CSUB(1:2, ID) = CORDL_QUAD(1:2, ID)
                    else
                        CSUB(1:2, ID) = XIS(1:2)
                    end if
                end do

                do J = 1, NGS_SING
                    do I = 1, NGS_SING
                        ETA = [POSG(I), POSG(J)]
                        call SHAPEF_CELL_2D(4, ETA, CSUB, [0.0, 0.0], SHAP4, XI, R2)
                        call DSHAPE_CELL_2D(4, ETA, CSUB, FJCBL, DN4, GD)
                        call SHAPEF_CELL_2D(8, XI, CK, CP, SHAP, RI, R2)
                        call DSHAPE_CELL_2D(8, XI, CK, FJCB, DN, GD)
                        WJCB = FJCB * FJCBL * WEIT(I) * WEIT(J)
                        call EVAL_KE_AXI(CP, RI, R2, WJCB, 8, NTU, ISN, SHAP, PKERN)
                    end do
                end do
            end do
        end if

    end subroutine SIN_CELL_AXI

    !-------------------------------------------------------------------
    !> @brief Evaluates the 1D boundary line integral of E_ijkl^2D *
    !>        (r . n) * ln(rho) over a non-adjacent 3-node side CSID of
    !>        a singular cell when NTU == 5 (Gao & Davies Eq. 9.10).
    !-------------------------------------------------------------------
    subroutine CELL_BOUND_2D(NODC_IN, NTU, NCS, CP, CSID, RLEVL, NGS_SING, PKERN)
        implicit none
        integer, intent(in)    :: NODC_IN, NTU, NCS, NGS_SING
        real,    intent(in)    :: CP(2), CSID(2, 3), RLEVL
        real,    intent(inout) :: PKERN(6, NSIG * NODC_IN)

        integer, parameter :: MGAUS = 10
        integer :: IG, NGSP1, NSUB1, ISUB1, DUMMY_SUB
        real    :: POSG(MGAUS), WEIT(MGAUS), SHAP_S(3), RI(2), COSB(2), DUMMY_SHAP(1)
        real    :: AL_SIDE, DISL, R2, FJCB, RN, WJCB, XI1, DGS, X_START, X_MID

        DUMMY_SHAP(1) = 1.0

        call GAUSSV(NGS_SING, POSG, WEIT)
        AL_SIDE = 0.0
        DISL    = 1.0e20
        do IG = 1, NGS_SING
            call SHAPEF_SIDE_2D(POSG(IG), CSID, CP, SHAP_S, RI, R2, COSB, FJCB)
            AL_SIDE = AL_SIDE + FJCB * WEIT(IG)
            if (sqrt(R2) < DISL) DISL = sqrt(R2)
        end do

        call CHOSEGP_1D(RLEVL, AL_SIDE, DISL, 1, MGAUS, NGSP1, NSUB1)

        if (NSUB1 == 1) then
            call GAUSSV(NGSP1, POSG, WEIT)
            do IG = 1, NGSP1
                call SHAPEF_SIDE_2D(POSG(IG), CSID, CP, SHAP_S, RI, R2, COSB, FJCB)
                RN   = RI(1) * COSB(1) + RI(2) * COSB(2)
                WJCB = FJCB * WEIT(IG) * RN
                if (NTU == 5) WJCB = WJCB * log(sqrt(R2))
                call EVAL_KE_2D(RI, R2, WJCB, 1, NTU, NCS, DUMMY_SHAP, PKERN)
            end do
        else
            DGS     = 2.0 / real(NSUB1)
            X_START = -1.0
            do ISUB1 = 1, NSUB1
                X_MID = X_START + 0.5 * DGS
                call SHAPEF_SIDE_2D(X_MID, CSID, CP, SHAP_S, RI, R2, COSB, FJCB)
                call CHOSEGP_1D(RLEVL, AL_SIDE / real(NSUB1), sqrt(R2), 0, MGAUS, NGSP1, DUMMY_SUB)
                call GAUSSV(NGSP1, POSG, WEIT)
                do IG = 1, NGSP1
                    XI1 = X_MID + 0.5 * DGS * POSG(IG)
                    call SHAPEF_SIDE_2D(XI1, CSID, CP, SHAP_S, RI, R2, COSB, FJCB)
                    RN   = RI(1) * COSB(1) + RI(2) * COSB(2)
                    WJCB = 0.5 * DGS * FJCB * WEIT(IG) * RN
                    if (NTU == 5) WJCB = WJCB * log(sqrt(R2))
                    call EVAL_KE_2D(RI, R2, WJCB, 1, NTU, NCS, DUMMY_SHAP, PKERN)
                end do
                X_START = X_START + DGS
            end do
        end if

    end subroutine CELL_BOUND_2D

    !-------------------------------------------------------------------
    !> @brief Evaluates the exact axisymmetric initial-stress kernels
    !>        (multiplied by 2*pi*r_q * WJCB) for displacements (NTU = 4)
    !>        and interior stresses (NTU = 5), subtracting the 2D strong
    !>        O(1/rho^2) singularity at node NCS when NTU == 5 and NCS > 0.
    !-------------------------------------------------------------------
    subroutine EVAL_KE_AXI(CP, RI, R2, WJCB, NODD, NTU, NCS, SHAP, PKERN)
        implicit none
        integer, intent(in)    :: NODD, NTU, NCS
        real,    intent(in)    :: CP(2), RI(2), R2, WJCB, SHAP(*)
        real,    intent(inout) :: PKERN(6, NSIG * NODC)

        integer :: ID, IP, NP, MP, KK, LL, II, JJ
        real    :: RP, ZP, RQ, ZQ, W_VOL, AXIS_TOL, RP_EFF, XN1_LOC
        real    :: UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY
        real    :: UK(4), UE(4), TK(8), TE(8), AM, ELLIPK, ELLIPE
        real    :: DUXXDR, DUXXDZ, DUXYDR, DUXYDZ, DUYXDR, DUYXDZ, DUYYDR, DUYYDZ
        real    :: DTXXDR, DTXXDZ, DTXYDR, DTXYDZ, DTYXDR, DTYXDZ, DTYYDR, DTYYDZ
        real    :: DT_DR(8), DT_DZ(8), T_VEC(8)
        real    :: UR_RQ, UZ_RQ, DUR_DR_RQ, DUR_DZ_RQ, DUZ_DR_RQ, DUZ_DZ_RQ
        real    :: E_AXI(2, 4), DE_DR(2, 4), DE_DZ(2, 4), S_AXI(4, 4), S_2D(4, 4)
        real    :: E_RR, E_ZZ, E_RZ, E_TT, E_VOL, SHP_VOL
        real    :: DZ_AX, ZZ_AX, XB_AX, XA_AX, XX_AX, P1_AX, P2_AX, P3_AX
        real    :: R1, CONP, Z_DIR(2), TM1, TM2, VKE_2D(2, 2, 2, 2)

        RP = CP(1)
        ZP = CP(2)
        RQ = CP(1) + RI(1)
        ZQ = CP(2) + RI(2)

        if (RQ <= 1.0e-30 .or. R2 <= 1.0e-30) return

        W_VOL    = 2.0 * PI * RQ * WJCB
        AXIS_TOL = 1.0e-12 * DMAX

        ! Exact analytical limit for displacement kernel (NTU == 4) on symmetry axis r_p = 0
        if (NTU == 4 .and. RP <= AXIS_TOL) then
            DZ_AX = ZP - ZQ
            ZZ_AX = DZ_AX * DZ_AX
            XB_AX = sqrt(RQ * RQ + ZZ_AX)
            if (XB_AX <= 1.0e-30) return

            XA_AX = 1.0 / (8.0 * PI * PI * PR1)
            XX_AX = PI * XA_AX / (XB_AX**3)
            UZ_RQ = -XX_AX * DZ_AX
            P1_AX =  XX_AX * DZ_AX * (2.0 + 2.0 * PR - 3.0 * ZZ_AX / (XB_AX * XB_AX))
            P2_AX = -XX_AX * RQ    * (PR2 + 3.0 * ZZ_AX / (XB_AX * XB_AX))
            P3_AX =  XX_AX * DZ_AX * (PR2 + 3.0 * ZZ_AX / (XB_AX * XB_AX))

            E_AXI(1, 1:4) = 0.0
            E_AXI(2, 1)   = PR1 * P1_AX - PR * P3_AX - PR * UZ_RQ
            E_AXI(2, 2)   = P2_AX
            E_AXI(2, 3)   = PR1 * P3_AX - PR * P1_AX - PR * UZ_RQ
            E_AXI(2, 4)   = UZ_RQ

            do ID = 1, NODD
                IP      = NSIG * (ID - 1)
                SHP_VOL = W_VOL * SHAP(ID)
                do NP = 1, 4
                    PKERN(1, IP + NP) = PKERN(1, IP + NP) + E_AXI(1, NP) * SHP_VOL
                    PKERN(2, IP + NP) = PKERN(2, IP + NP) + E_AXI(2, NP) * SHP_VOL
                end do
            end do
            return
        end if

        RP_EFF  = max(RP, 1.0e-6 * DMAX)
        XN1_LOC = PR / PR2

        ! Evaluate ring-load kernels with XMU = 0.5 so 2*XMU = 1 (normalized by 2*GE)
        call KERAXI_AXI(0.5, PR, RP_EFF, ZP, RQ, ZQ, 1.0, 0.0, 0, 0, 0.0, &
                        UXX, UXY, UYX, UYY, TXX, TXY, TYX, TYY, &
                        UK, UE, TK, TE, AM, ELLIPK, ELLIPE)

        T_VEC = TK * ELLIPK + TE * ELLIPE
        UR_RQ = UXX / RQ
        UZ_RQ = UYX / RQ

        ! Ordering of NP = 1..4: 1 -> rr, 2 -> rz, 3 -> zz, 4 -> tt
        E_AXI(1, 1) = PR1 * T_VEC(1) - PR * T_VEC(3) - PR * UR_RQ
        E_AXI(1, 2) = T_VEC(2)
        E_AXI(1, 3) = PR1 * T_VEC(3) - PR * T_VEC(1) - PR * UR_RQ
        E_AXI(1, 4) = UR_RQ

        E_AXI(2, 1) = PR1 * T_VEC(5) - PR * T_VEC(7) - PR * UZ_RQ
        E_AXI(2, 2) = T_VEC(6)
        E_AXI(2, 3) = PR1 * T_VEC(7) - PR * T_VEC(5) - PR * UZ_RQ
        E_AXI(2, 4) = UZ_RQ

        if (NTU == 4) then
            do ID = 1, NODD
                IP      = NSIG * (ID - 1)
                SHP_VOL = W_VOL * SHAP(ID)
                do NP = 1, 4
                    PKERN(1, IP + NP) = PKERN(1, IP + NP) + E_AXI(1, NP) * SHP_VOL
                    PKERN(2, IP + NP) = PKERN(2, IP + NP) + E_AXI(2, NP) * SHP_VOL
                end do
            end do
            return
        end if

        ! NTU == 5: Differentiate w.r.t. source (RP_EFF, ZP) and apply 3D Hooke's law at p
        call DIFFAX_AXI(0.5, PR, RP_EFF, ZP, RQ, ZQ, 1.0, 0.0, &
                        UK, UE, TK, TE, AM, ELLIPK, ELLIPE, &
                        DUXXDR, DUXXDZ, DUXYDR, DUXYDZ, DUYXDR, DUYXDZ, DUYYDR, DUYYDZ, &
                        DTXXDR, DTXXDZ, DTXYDR, DTXYDZ, DTYXDR, DTYXDZ, DTYYDR, DTYYDZ, &
                        DT_DR, DT_DZ)

        DUR_DR_RQ = DUXXDR / RQ
        DUR_DZ_RQ = DUXXDZ / RQ
        DUZ_DR_RQ = DUYXDR / RQ
        DUZ_DZ_RQ = DUYXDZ / RQ

        DE_DR(1, 1) = PR1 * DT_DR(1) - PR * DT_DR(3) - PR * DUR_DR_RQ
        DE_DR(1, 2) = DT_DR(2)
        DE_DR(1, 3) = PR1 * DT_DR(3) - PR * DT_DR(1) - PR * DUR_DR_RQ
        DE_DR(1, 4) = DUR_DR_RQ

        DE_DZ(1, 1) = PR1 * DT_DZ(1) - PR * DT_DZ(3) - PR * DUR_DZ_RQ
        DE_DZ(1, 2) = DT_DZ(2)
        DE_DZ(1, 3) = PR1 * DT_DZ(3) - PR * DT_DZ(1) - PR * DUR_DZ_RQ
        DE_DZ(1, 4) = DUR_DZ_RQ

        DE_DR(2, 1) = PR1 * DT_DR(5) - PR * DT_DR(7) - PR * DUZ_DR_RQ
        DE_DR(2, 2) = DT_DR(6)
        DE_DR(2, 3) = PR1 * DT_DR(7) - PR * DT_DR(5) - PR * DUZ_DR_RQ
        DE_DR(2, 4) = DUZ_DR_RQ

        DE_DZ(2, 1) = PR1 * DT_DZ(5) - PR * DT_DZ(7) - PR * DUZ_DZ_RQ
        DE_DZ(2, 2) = DT_DZ(6)
        DE_DZ(2, 3) = PR1 * DT_DZ(7) - PR * DT_DZ(5) - PR * DUZ_DZ_RQ
        DE_DZ(2, 4) = DUZ_DZ_RQ

        do NP = 1, 4
            E_RR  = DE_DR(1, NP)
            E_ZZ  = DE_DZ(2, NP)
            E_RZ  = 0.5 * (DE_DZ(1, NP) + DE_DR(2, NP))
            E_TT  = E_AXI(1, NP) / RP_EFF
            E_VOL = E_RR + E_ZZ + E_TT

            S_AXI(1, NP) = E_RR + XN1_LOC * E_VOL ! rr
            S_AXI(2, NP) = E_RZ                   ! rz
            S_AXI(3, NP) = E_ZZ + XN1_LOC * E_VOL ! zz
            S_AXI(4, NP) = E_TT + XN1_LOC * E_VOL ! tt
        end do

        if (NCS == 0 .or. RP <= AXIS_TOL) then
            do ID = 1, NODD
                IP      = NSIG * (ID - 1)
                SHP_VOL = W_VOL * SHAP(ID)
                do NP = 1, 4
                    do MP = 1, 4
                        PKERN(MP, IP + NP) = PKERN(MP, IP + NP) + S_AXI(MP, NP) * SHP_VOL
                    end do
                end do
            end do
        else
            ! Singular cell (NCS > 0, RP > 0): subtract leading 2D O(1/rho^2) kernel at node NCS
            S_2D  = 0.0
            R1    = sqrt(R2)
            CONP  = CON * WJCB / R1
            Z_DIR = RI / R1

            NP = 0
            do KK = 1, 2
                do LL = KK, 2
                    NP = NP + 1
                    MP = 0
                    do II = 1, 2
                        do JJ = II, 2
                            MP  = MP + 1
                            TM1 = PR2 * (DLT(II, KK) * DLT(JJ, LL) + DLT(II, LL) * DLT(JJ, KK) - &
                                         DLT(II, JJ) * DLT(KK, LL) + 2.0 * DLT(II, JJ) * Z_DIR(KK) * Z_DIR(LL)) + &
                                  2.0 * DLT(KK, LL) * Z_DIR(II) * Z_DIR(JJ)
                            TM2 = 2.0 * PR * (DLT(II, KK) * Z_DIR(JJ) * Z_DIR(LL) + &
                                              DLT(JJ, KK) * Z_DIR(II) * Z_DIR(LL) + &
                                              DLT(II, LL) * Z_DIR(JJ) * Z_DIR(KK) + &
                                              DLT(JJ, LL) * Z_DIR(II) * Z_DIR(KK)) - &
                                  2.0 * GAM * Z_DIR(II) * Z_DIR(JJ) * Z_DIR(KK) * Z_DIR(LL)
                            VKE_2D(II, JJ, KK, LL) = -(CONP / R1) * (TM1 + TM2)
                            S_2D(MP, NP)           = VKE_2D(II, JJ, KK, LL)
                        end do
                    end do
                    S_2D(4, NP) = PR * (VKE_2D(1, 1, KK, LL) + VKE_2D(2, 2, KK, LL))
                end do
            end do

            do ID = 1, NODD
                IP      = NSIG * (ID - 1)
                SHP_VOL = W_VOL * SHAP(ID)
                if (ID == NCS) then
                    do NP = 1, 4
                        do MP = 1, 4
                            PKERN(MP, IP + NP) = PKERN(MP, IP + NP) + (S_AXI(MP, NP) * SHP_VOL - S_2D(MP, NP))
                        end do
                    end do
                else
                    do NP = 1, 4
                        do MP = 1, 4
                            PKERN(MP, IP + NP) = PKERN(MP, IP + NP) + S_AXI(MP, NP) * SHP_VOL
                        end do
                    end do
                end if
            end do
        end if

    end subroutine EVAL_KE_AXI

    !-------------------------------------------------------------------
    !> @brief Evaluates the 2D reference strong-singularity kernel
    !>        E_ijkl^2D for CELL_BOUND_2D (singular cell side CPV term).
    !-------------------------------------------------------------------
    subroutine EVAL_KE_2D(RI, R2, WJCB, NODD, NTU, NCS, SHAP, PKERN)
        implicit none
        integer, intent(in)    :: NODD, NTU, NCS
        real,    intent(in)    :: RI(2), R2, WJCB, SHAP(*)
        real,    intent(inout) :: PKERN(6, NSIG * NODC)

        integer :: K, L_IDX, I, J, ID, IP, NP, MP
        real    :: R1, CONP, Z(2), VKE(2, 2, 2, 2), TM1, TM2, SHP

        R1   = sqrt(R2)
        CONP = CON * WJCB / R1
        Z    = RI / R1
        VKE  = 0.0

        do K = 1, 2
            do L_IDX = K, 2
                do I = 1, 2
                    do J = I, 2
                        if (NTU == 4) then
                            TM1 = PR2 * (DLT(I, K) * Z(L_IDX) + DLT(I, L_IDX) * Z(K)) - DLT(K, L_IDX) * Z(I)
                            VKE(I, I, K, L_IDX) = CONP * (TM1 + 2.0 * Z(I) * Z(K) * Z(L_IDX))
                            exit
                        else
                            TM1 = PR2 * (DLT(I, K) * DLT(J, L_IDX) + DLT(I, L_IDX) * DLT(J, K) - &
                                         DLT(I, J) * DLT(K, L_IDX) + 2.0 * DLT(I, J) * Z(K) * Z(L_IDX)) + &
                                  2.0 * DLT(K, L_IDX) * Z(I) * Z(J)
                            TM2 = 2.0 * PR * (DLT(I, K) * Z(J) * Z(L_IDX) + DLT(J, K) * Z(I) * Z(L_IDX) + &
                                              DLT(I, L_IDX) * Z(J) * Z(K) + DLT(J, L_IDX) * Z(I) * Z(K)) - &
                                  2.0 * GAM * Z(I) * Z(J) * Z(K) * Z(L_IDX)
                            VKE(I, J, K, L_IDX) = -(CONP / R1) * (TM1 + TM2)
                        end if
                    end do
                end do
            end do
        end do

        do ID = 1, NODD
            if (NODD == 1) then
                IP  = NSIG * (NCS - 1)
                SHP = 1.0
            else
                IP  = NSIG * (ID - 1)
                SHP = SHAP(ID)
                if (ID == NCS) SHP = SHAP(ID) - 1.0
            end if

            NP = 0
            do K = 1, 2
                do L_IDX = K, 2
                    NP = NP + 1
                    MP = 0
                    do I = 1, 2
                        do J = I, 2
                            MP = MP + 1
                            PKERN(MP, IP + NP) = PKERN(MP, IP + NP) + VKE(I, J, K, L_IDX) * SHP
                            if (NTU == 4) exit
                        end do
                    end do
                    if (NSIG == 4 .and. NTU == 5) then
                        PKERN(4, IP + NP) = PKERN(4, IP + NP) + &
                                            PR * (VKE(1, 1, K, L_IDX) + VKE(2, 2, K, L_IDX)) * SHP
                    end if
                end do
            end do
        end do

    end subroutine EVAL_KE_2D

    !-------------------------------------------------------------------
    !> @brief Determines Gauss integration order NGSP and number of
    !>        sub-elements NSUB using Eqs. (4.28)-(4.32) of Gao & Davies.
    !-------------------------------------------------------------------
    pure subroutine CHOSEGP_1D(RLEVL, AL_IN, DISL_IN, NFLAG, MGAUS, NGSP, NSUB)
        implicit none
        real,    intent(in)  :: RLEVL, AL_IN, DISL_IN
        integer, intent(in)  :: NFLAG, MGAUS
        integer, intent(out) :: NGSP, NSUB

        real :: PB, WFA, ALM, DISL, ALI

        NSUB = 1
        if (NAUTO > 0) then
            NGSP = min(MGAUS, NAUTO)
            return
        end if

        DISL = max(DISL_IN, 1.0e-12)
        PB   = sqrt(RLEVL * 2.0 / 3.0 + 0.4)
        WFA  = PB * log(abs(TOLGP) / 2.0)

        if (TOLGP >= 0.0) then
            ALM = AL_IN
            if (ALM > 3.9 * DISL) ALM = 3.9 * DISL
            NGSP = int(0.5 * WFA / log(ALM / DISL / 4.0))
        else
            NGSP = int(-WFA / 10.0 * ((8.0 / 3.0 * AL_IN / DISL)**(3.0 / 4.0) + 1.0))
        end if

        if (NGSP < 2) NGSP = 2

        if (NFLAG == 1 .and. NAUTO < 0) then
            if (NGSP > MGAUS) then
                NGSP = MGAUS
                ALI  = AL_IN
                if (TOLGP < 0.0) ALI = 3.0 / 8.0 * DISL * (-10.0 * real(NGSP) / WFA - 1.0)**(4.0 / 3.0)
                if (TOLGP > 0.0) ALI = 4.0 * DISL * (TOLGP / 2.0)**(0.5 * PB / real(NGSP))
                NSUB = int(AL_IN / ALI + 0.95)
                if (NSUB < 1) NSUB = 1
                if (NSUB > 12) NSUB = 12
            end if
        else
            if (NGSP > MGAUS) NGSP = MGAUS
        end if
    end subroutine CHOSEGP_1D

    !-------------------------------------------------------------------
    !> @brief Estimates minimum distance DISL from point CP to a 6-node
    !>        quadratic triangle CK(2, 6).
    !-------------------------------------------------------------------
    pure subroutine MINDIST_TRI_2D(CK, CP, AVL, XIC, DISL)
        implicit none
        real, intent(in)  :: CK(2, 6), CP(2), AVL
        real, intent(out) :: XIC(2), DISL

        integer :: I, J, NGRID
        real    :: L1, L2, SHAP(6), RI(2), R2, RM

        NGRID = 6
        DISL  = AVL * 1000.0
        XIC   = [1.0 / 3.0, 1.0 / 3.0]

        do I = 0, NGRID
            L1 = real(I) / real(NGRID)
            do J = 0, NGRID - I
                L2 = real(J) / real(NGRID)
                call SHAPEF_CELL_2D(6, [L1, L2], CK, CP, SHAP, RI, R2)
                RM = sqrt(R2)
                if (RM < DISL) then
                    DISL = RM
                    XIC  = [L1, L2]
                end if
            end do
        end do
    end subroutine MINDIST_TRI_2D

    !-------------------------------------------------------------------
    !> @brief Estimates minimum distance DISL from point CP to a 4- or
    !>        8-node quadrilateral CF(2, NODE_IN) via Newton projection.
    !-------------------------------------------------------------------
    pure subroutine MINDIST_QUAD_2D(NODE_IN, CF, CP, AVL, XIC, DISL)
        implicit none
        integer, intent(in) :: NODE_IN
        real, intent(in)    :: CF(2, NODE_IN), CP(2), AVL
        real, intent(out)   :: XIC(2), DISL

        integer :: ITER, I
        real    :: TOLE, XI(2), RI(2), SHAP(NODE_IN), DN(2, NODE_IN), GD(2, 2), GDT(2, 2)
        real    :: RQ2, RM, FJCB

        TOLE = 1.0e-6
        XI   = 0.0
        DISL = AVL * 1000.0
        XIC  = 0.0

        do ITER = 1, 20
            call SHAPEF_CELL_2D(NODE_IN, XI, CF, CP, SHAP, RI, RQ2)
            RM = sqrt(RQ2)
            if (abs(RM - DISL) / AVL < TOLE) return
            if (RM < DISL) then
                DISL = RM
                XIC  = XI
            else
                return
            end if

            call DSHAPE_CELL_2D(NODE_IN, XI, CF, FJCB, DN, GD)
            FJCB = GD(1, 1) * GD(2, 2) - GD(1, 2) * GD(2, 1)
            if (abs(FJCB) < 1.0e-12) return
            GDT(1, 1) =  GD(2, 2) / FJCB
            GDT(2, 2) =  GD(1, 1) / FJCB
            GDT(1, 2) = -GD(1, 2) / FJCB
            GDT(2, 1) = -GD(2, 1) / FJCB

            do I = 1, 2
                XI(I) = XI(I) - (GDT(I, 1) * RI(1) + GDT(I, 2) * RI(2))
                if (abs(XI(I)) > 1.0) XI(I) = sign(1.0, XI(I))
            end do
        end do
    end subroutine MINDIST_QUAD_2D

    !-------------------------------------------------------------------
    !> @brief Returns 1D Gauss-Legendre points GP and weights GW for
    !>        orders NGAUS = 2 to 10 (Gao & Davies BEMECH GAUSSV).
    !-------------------------------------------------------------------
    pure subroutine GAUSSV(NGAUS, GP, GW)
        implicit none
        integer, intent(in) :: NGAUS
        real, intent(out)   :: GP(NGAUS), GW(NGAUS)
        integer :: KGAUS, IGASH, JGASH

        GP = 0.0
        GW = 0.0

        select case (NGAUS)
        case (2)
            GP(1) = -0.5773502691896258; GW(1) = 1.0000000000000000
        case (3)
            GP(1) = -0.7745966692414834; GP(2) = 0.0000000000000000
            GW(1) =  0.5555555555555556; GW(2) = 0.8888888888888889
        case (4)
            GP(1) = -0.8611363115940526; GP(2) = -0.3399810435848563
            GW(1) =  0.3478548451374539; GW(2) =  0.6521451548625461
        case (5)
            GP(1) = -0.9061798459386640; GP(2) = -0.5384693101056831; GP(3) = 0.0
            GW(1) =  0.2369268850561891; GW(2) =  0.4786286704993665; GW(3) = 0.5688888888888889
        case (6)
            GP(1) = -0.9324695142031520; GP(2) = -0.6612093864662645; GP(3) = -0.2386191860831969
            GW(1) =  0.1713244923791703; GW(2) =  0.3607615730481386; GW(3) =  0.4679139345726910
        case (7)
            GP(1) = -0.9491079123427585; GP(2) = -0.7415311855993944
            GP(3) = -0.4058451513773972; GP(4) =  0.0000000000000000
            GW(1) =  0.1294849661688697; GW(2) =  0.2797053914892767
            GW(3) =  0.3818300505051189; GW(4) =  0.4179591836734694
        case (8)
            GP(1) = -0.9602898564975362; GP(2) = -0.7966664774136267
            GP(3) = -0.5255324099163290; GP(4) = -0.1834346424956498
            GW(1) =  0.1012285362903763; GW(2) =  0.2223810344533745
            GW(3) =  0.3137066458778873; GW(4) =  0.3626837833783620
        case (9)
            GP(1) = -0.9681602395076261; GP(2) = -0.8360311073266358
            GP(3) = -0.6133714327005904; GP(4) = -0.3242534234038089; GP(5) = 0.0
            GW(1) =  0.0812743883615744; GW(2) =  0.1806481606948574
            GW(3) =  0.2606106964029355; GW(4) =  0.3123470770400028; GW(5) = 0.3302393550012598
        case (10)
            GP(1) = -0.9739065285171717; GP(2) = -0.8650633666889845
            GP(3) = -0.6794095682990244; GP(4) = -0.4333953941292472; GP(5) = -0.1488743389816312
            GW(1) =  0.0666713443086881; GW(2) =  0.1494513491505806
            GW(3) =  0.2190863625159820; GW(4) =  0.2692667193099963; GW(5) =  0.2955242247147529
        end select

        KGAUS = NGAUS / 2
        do IGASH = 1, KGAUS
            JGASH     = NGAUS + 1 - IGASH
            GP(JGASH) = -GP(IGASH)
            GW(JGASH) =  GW(IGASH)
        end do
    end subroutine GAUSSV

    !===================================================================
    ! STEP 5: AXISYMMETRIC INCREMENTAL-ITERATIVE ELASTOPLASTIC SOLVER
    !===================================================================

    !-------------------------------------------------------------------
    !> @brief Solves the axisymmetric non-linear elastoplastic system of
    !>        equations by incremental plastic-multiplier iteration
    !>        (Gao & Davies BEMECH Ch. 10, NL_SOLVE).
    !-------------------------------------------------------------------
    subroutine NL_SOLVE()
        implicit none
        integer :: IP, I, INCRD, EL, NODE_LOC, NO_GLOB, DIR, J, COL_G, COL_H, K
        integer :: FIRST_DOF_LOC(NN)
        real    :: EFSIG, YIELD, DUMMY_DF(NSIG), TOL, FMULT, FSUM, FSCAL, WOVER, CH
        real    :: STRES_TOT(NSIG), EQSTR
        real, allocatable :: YC_B(:), YC_U(:), YE_0(:,:), DFI_ORIG(:)

        write(*, '(/10X, "Solving Axisymmetric Non-Linear Elastoplastic System Equations...")')

        ! Save original prescribed boundary condition vector DFI_ORIG before plastic updates
        allocate(DFI_ORIG(NCOL_G))
        DFI_ORIG = 0.0
        do EL = 1, NE
            do NODE_LOC = 1, 3
                NO_GLOB = CONEC(EL, NODE_LOC)
                do DIR = 1, 2
                    J     = 2 * NODE_LOC - 2 + DIR
                    COL_G = 6 * EL - 6 + J
                    COL_H = 2 * NO_GLOB - 2 + DIR
                    if (KODE(COL_G) <= 0) then
                        DFI_ORIG(COL_G) = FI(COL_H)
                    else
                        DFI_ORIG(COL_G) = DFI(COL_G)
                    end if
                end do
            end do
        end do

        ! 1. Find maximum equivalent elastic stress across all NTP nodes
        EFSIG = 0.0
        do IP = 1, NTP
            call PL_FLOW(ESTRS(:, IP), YIELD, DUMMY_DF, 0)
            if (EFSIG < YIELD) EFSIG = YIELD
        end do

        write(IPR, 10) 2.0 * GE * UNIAX, 2.0 * GE * EFSIG
        write(*,   10) 2.0 * GE * UNIAX, 2.0 * GE * EFSIG
10      format(/2X, 'STRESS LIMIT == ', 1PE13.6, 5X, 'MAXIMUM EQU. STRESS == ', 1PE13.6)

        if (EFSIG <= UNIAX) then
            write(*,   '(/10X, "All nodes are in elastic state (EFSIG <= UNIAX).")')
            write(IPR, '(/2X, "ALL NODES ARE IN ELASTIC STATE.")')
            deallocate(DFI_ORIG)
            return
        end if

        ! 2. Determine number of load increments
        INCRD = 6 * int(sqrt(40.0 * (EFSIG / UNIAX - 1.0) + 1.0))
        write(IPR, '(/7X, "DEFAULT INCREMENT == ", I5)') INCRD
        if (NINCS == 0) NINCS = INCRD
        write(IPR, '(7X, "ACTUAL INCREMENTS == ", I5)') NINCS

        TOL   = 0.001 * UNIAX
        FMULT = 1.0
        FSUM  = 1.0
        FSCAL = UNIAX / EFSIG

        do I = 1, iabs(NINCS) - 1
            FMULT = FMULT * FINCR
            FSUM  = FSUM + FMULT
        end do
        WOVER = (1.0 - FSCAL) / FSUM

        ! Store first post-yield load increment elastic response
        allocate(YC_B(NN), YC_U(max(1, 2 * L)), YE_0(NSIG, NTP))
        YC_B = X_B * WOVER
        YC_U = 0.0
        if (L > 0) YC_U(1:2*L) = DSOL(1:2*L) * WOVER
        YE_0 = ESTRS * WOVER

        ! Scale state to initial yield load factor FSCAL
        X_B = X_B * FSCAL
        if (L > 0) DSOL(1:2*L) = DSOL(1:2*L) * FSCAL
        ESTRS = ESTRS * FSCAL

        ! 3. Form coupled plastic influence matrices AC_MAT, EUI_MAT, E_MAT
        call FORM_PLASTIC_MATRICES()

        ! 4. Incremental-iterative plastic multiplier loop
        call P_M_ITER(TOL, FSCAL, WOVER, YC_B, YC_U, YE_0)

        ! 5. Reconstruct final boundary displacements FI and tractions DFI from X_B
        FI(1:NN)      = X_B(1:NN)
        DFI(1:NCOL_G) = DFI_ORIG(1:NCOL_G)
        FIRST_DOF_LOC = 0
        do EL = 1, NE
            do NODE_LOC = 1, 3
                NO_GLOB = CONEC(EL, NODE_LOC)
                do DIR = 1, 2
                    J     = 2 * NODE_LOC - 2 + DIR
                    COL_G = 6 * EL - 6 + J
                    COL_H = 2 * NO_GLOB - 2 + DIR
                    if (KODE(COL_G) <= 0) then
                        if (FIRST_DOF_LOC(COL_H) == 0) then
                            FIRST_DOF_LOC(COL_H) = COL_G
                            CH         = FI(COL_H) * GE
                            FI(COL_H)  = DFI(COL_G)
                            DFI(COL_G) = CH
                        else
                            DFI(COL_G) = DFI(FIRST_DOF_LOC(COL_H))
                        end if
                    end if
                end do
            end do
        end do

        ! 6. Store final physical stresses [sigma_rr, sigma_zz, sigma_rz, sigma_tt] & sigma_vm
        do I = 1, N
            STRES_TOT    = (ESTRS(:, I) + BACKS(:, I)) * (2.0 * GE)
            SBOU(I, 1:4) = STRES_TOT(1:4)
            call PL_FLOW(ESTRS(:, I) + BACKS(:, I), EQSTR, DUMMY_DF, 0)
            SBOU(I, 5)   = EQSTR * (2.0 * GE)
        end do

        do K = 1, L
            IP            = N + K
            STRES_TOT     = (ESTRS(:, IP) + BACKS(:, IP)) * (2.0 * GE)
            SSOL(4*K - 3) = STRES_TOT(1)
            SSOL(4*K - 2) = STRES_TOT(2)
            SSOL(4*K - 1) = STRES_TOT(3)
            SSOL(4*K)     = STRES_TOT(4)
            call PL_FLOW(ESTRS(:, IP) + BACKS(:, IP), EQSTR, DUMMY_DF, 0)
            SVM_INT(K)    = EQSTR * (2.0 * GE)
        end do

        deallocate(YC_B, YC_U, YE_0, DFI_ORIG)
    end subroutine NL_SOLVE

    !-------------------------------------------------------------------
    !> @brief Forms AC_MAT = AB_MAT^-1 * EB_MAT,
    !>        EUI_MAT = EU_MAT + AU_MAT * AC_MAT, and
    !>        E_MAT   = ESIG_MAT + ASIG_MAT * AC_MAT.
    !-------------------------------------------------------------------
    subroutine FORM_PLASTIC_MATRICES()
        implicit none

        AC_MAT = EB_MAT
        call SLNPD_MULTI(AB_MAT, AC_MAT, NN, NTSF, IPR)

        if (L > 0) then
            EUI_MAT = EU_MAT + matmul(AU_MAT, AC_MAT)
        end if

        E_MAT = ESIG_MAT + matmul(ASIG_MAT, AC_MAT)
    end subroutine FORM_PLASTIC_MATRICES

    !-------------------------------------------------------------------
    !> @brief Incremental-iterative plastic multiplier solver (P_M_ITER).
    !-------------------------------------------------------------------
    subroutine P_M_ITER(TOL, FSCAL, WOVER, YC_B, YC_U, YE_0)
        implicit none
        real, intent(in)    :: TOL, WOVER, YC_B(NN), YC_U(*), YE_0(NSIG, NTP)
        real, intent(inout) :: FSCAL

        integer :: INCRS, IP, JP, I, J, ITER, NLAMD, IL, JL, J0
        real    :: FMULT, YIELD, PRER, PSI, HEPSI, CLAMD, RNORM, RERR, D_DET
        real    :: EQUP2, DPLAS, CBACK, SS
        real, allocatable :: YE(:,:), DLAMD(:), A_LAMD(:,:), DF_ALL(:,:), PSI_ALL(:), HEPSI_ALL(:)

        allocate(YE(NSIG, NTP), DLAMD(NTP), DF_ALL(NSIG, NTP), PSI_ALL(NTP), HEPSI_ALL(NTP))
        FMULT = 1.0

        do INCRS = 1, iabs(NINCS)
            FSCAL = FSCAL + WOVER * FMULT

            ! Scale trial stress to yield surface and identify yielding nodes
            call SIG_SCALE(TOL, FMULT, YC_B, YC_U, YE_0, YE, NLAMD)

            if (NLAMD > 0) then
                allocate(A_LAMD(NLAMD, NLAMD + 1))
                DLAMD(1:NLAMD) = 0.0

                do IP = 1, NTP
                    call PL_FLOW(ESTRS(:, IP), YIELD, DFDS(:, IP), 1)
                    ESTRS(:, IP) = ESTRS(:, IP) + YE(:, IP)
                end do

                PRER = 1.0e20
                do ITER = 1, iabs(MITER)
                    A_LAMD = 0.0

                    ! Precompute [D_e]{df/dsigma}, PSI, and HEPSI for all yielded nodes
                    do JP = 1, NTP
                        if (NNOD(JP) == 0) cycle
                        call DF_MATRX(DFDS(:, JP), DF_ALL(:, JP), PSI_ALL(JP), HEPSI_ALL(JP))
                    end do

                    do IP = 1, NTP
                        IL = NNOD(IP)
                        if (IL == 0) cycle

                        PSI   = PSI_ALL(IP)
                        HEPSI = HEPSI_ALL(IP)
                        CLAMD = 1.0 - HARDS * HEPSI / PSI

                        do I = 1, NSIG
                            A_LAMD(IL, NLAMD + 1) = A_LAMD(IL, NLAMD + 1) + &
                                                    RE(I) * DFDS(I, IP) * YE(I, IP) / PSI
                        end do

                        do JP = 1, NTP
                            JL = NNOD(JP)
                            if (JL == 0) cycle
                            J0 = NSIG * (JP - 1)
                            do I = 1, NSIG
                                do J = 1, NSIG
                                    A_LAMD(IL, JL) = A_LAMD(IL, JL) - &
                                        (RE(I) * DFDS(I, IP) / PSI) * E_MAT(NSIG*(IP-1)+I, J0+J) * DF_ALL(J, JP)
                                end do
                            end do
                        end do

                        A_LAMD(IL, IL) = 1.0 - CLAMD + A_LAMD(IL, IL)
                    end do

                    ! Check residual norm convergence
                    RNORM = 0.0
                    do IP = 1, NLAMD
                        SS = A_LAMD(IP, NLAMD + 1)
                        do JP = 1, NLAMD
                            SS = SS - A_LAMD(IP, JP) * DLAMD(JP)
                        end do
                        A_LAMD(IP, NLAMD + 1) = SS
                        RNORM = RNORM + SS * SS
                    end do

                    RERR = sqrt(RNORM) / UNIAX
                    write(*,   95) RERR, NLAMD, ITER, INCRS
                    write(IPR, 95) RERR, NLAMD, ITER, INCRS
                    if (RERR < TOLER) exit
                    if (RERR > 10.0 * PRER .and. RERR > 1.0) then
                        write(*,   65)
                        write(IPR, 65)
                        exit
                    end if
                    PRER = RERR

                    ! Solve A_LAMD(1:NLAMD, 1:NLAMD) * DELTA_LAMD = A_LAMD(1:NLAMD, NLAMD+1)
                    call SLNPD(A_LAMD(1:NLAMD, 1:NLAMD), A_LAMD(1:NLAMD, NLAMD + 1), &
                               D_DET, NLAMD, NLAMD, IPR)

                    ! Update plastic multipliers, boundary unknowns, internal displacements, and stresses
                    DLAMD(1:NLAMD) = DLAMD(1:NLAMD) + A_LAMD(1:NLAMD, NLAMD + 1)
                    call UPDATEV(NLAMD, A_LAMD(1:NLAMD, NLAMD + 1))

                    do IP = 1, NTP
                        call PL_FLOW(ESTRS(:, IP), YIELD, DFDS(:, IP), 1)
                    end do
                end do

                ! Update equivalent plastic strain, kinematic back-stress, and effective stress
                do IP = 1, NTP
                    if (NNOD(IP) == 0) cycle
                    if (DLAMD(NNOD(IP)) <= 0.0) cycle
                    EQUP2 = 0.0
                    do I = 1, NSIG
                        EQUP2 = EQUP2 + RE(I) * DFDS(I, IP) * DFDS(I, IP)
                    end do
                    DPLAS        = CEQP * sqrt(EQUP2) * DLAMD(NNOD(IP))
                    EPSTN(IP)    = EPSTN(IP) + DPLAS
                    CBACK        = DPLAS * HARDK / (UNIAX + HARDI * EPSTN(IP))
                    BACKS(:, IP) = BACKS(:, IP) + CBACK * ESTRS(:, IP)
                    ESTRS(:, IP) = ESTRS(:, IP) - CBACK * ESTRS(:, IP)
                end do

                deallocate(A_LAMD)
            end if

            FMULT = FMULT * FINCR
        end do

        deallocate(YE, DLAMD, DF_ALL, PSI_ALL, HEPSI_ALL)
65      format(//, ' ** WARNING: CURRENT INCREMENT VARIATION IS LARGE **', /)
95      format(5X, 'RERR ==', 1PE14.6, ',  NYIELD ==', I4, ',  ITER ==', I3, ',  INCREM == ', I3)
    end subroutine P_M_ITER

    !-------------------------------------------------------------------
    !> @brief Scales trial elastic stress to yield surface and determines
    !>        excess plastic stress load YE (SIG_SCALE).
    !-------------------------------------------------------------------
    subroutine SIG_SCALE(TOL, FMULT, YC_B, YC_U, YE_0, YE, NLAMD)
        implicit none
        real,    intent(in)  :: TOL, FMULT, YC_B(NN), YC_U(*), YE_0(NSIG, NTP)
        real,    intent(out) :: YE(NSIG, NTP)
        integer, intent(out) :: NLAMD

        integer :: IP
        real    :: ROVER, SIGY, YILD0, YIELD, SIGMT(NSIG), FGRAD(NSIG)

        NLAMD = 0
        X_B   = X_B + YC_B * FMULT
        if (L > 0) DSOL(1:2*L) = DSOL(1:2*L) + YC_U(1:2*L) * FMULT

        do IP = 1, NTP
            NNOD(IP) = 0
            ROVER    = 1.0
            SIGMT    = ESTRS(:, IP) + YE_0(:, IP) * FMULT
            SIGY     = UNIAX + HARDI * EPSTN(IP)

            call PL_FLOW(ESTRS(:, IP), YILD0, FGRAD, 0)
            call PL_FLOW(SIGMT,        YIELD, FGRAD, 0)

            if (YIELD <= SIGY) then
                ROVER = 0.0
            else
                if (YILD0 < SIGY - TOL) then
                    call SIGCROSS(ESTRS(:, IP), SIGMT, SIGY, YILD0, YIELD, ROVER)
                end if
                NLAMD    = NLAMD + 1
                NNOD(IP) = NLAMD
            end if

            ESTRS(:, IP) = ESTRS(:, IP) + YE_0(:, IP) * FMULT * (1.0 - ROVER)
            YE(:, IP)    = YE_0(:, IP)  * FMULT * ROVER
        end do
    end subroutine SIG_SCALE

    !-------------------------------------------------------------------
    !> @brief Finds yield surface crossing factor ALFA and overload
    !>        factor ROVER = 1 - ALFA via Newton iteration (SIGCROSS).
    !-------------------------------------------------------------------
    subroutine SIGCROSS(SIGMN, SIGMT, SIGY, YILD0, YIELD_IN, ROVER)
        implicit none
        real, intent(in)  :: SIGMN(NSIG), SIGMT(NSIG), SIGY, YILD0, YIELD_IN
        real, intent(out) :: ROVER

        integer :: ITER, I
        real    :: TOLE, ALFAP, ALFAC, RESF, RESFC, YIELD, EQ
        real    :: SIGMA(NSIG), FGRAD(NSIG)

        TOLE  = 1.0e-5 * SIGY
        YIELD = YIELD_IN
        ALFAP = (SIGY - YILD0) / (YIELD - YILD0)
        ALFAC = ALFAP
        RESF  = abs(YIELD - SIGY)

        do ITER = 1, 10
            SIGMA = SIGMN + ALFAC * (SIGMT - SIGMN)
            call PL_FLOW(SIGMA, YIELD, FGRAD, 1)
            RESFC = YIELD - SIGY
            if (abs(RESFC) < TOLE) then
                ROVER = 1.0 - ALFAC
                return
            end if
            if (abs(RESFC) < RESF) then
                ALFAP = ALFAC
                RESF  = abs(RESFC)
            end if
            EQ = 0.0
            do I = 1, NSIG
                EQ = EQ + RE(I) * FGRAD(I) * (SIGMT(I) - SIGMN(I))
            end do
            if (abs(EQ) > 1.0e-30) ALFAC = ALFAC - RESFC / EQ
        end do

        ALFAC = ALFAP
        ROVER = 1.0 - ALFAC
    end subroutine SIGCROSS

    !-------------------------------------------------------------------
    !> @brief Evaluates equivalent stress YIELD and yield function
    !>        derivatives DFDS_OUT for 3D axisymmetric stress states
    !>        [sigma_rr, sigma_zz, sigma_rz, sigma_tt] (PL_FLOW).
    !-------------------------------------------------------------------
    subroutine PL_FLOW(SIGMA, YIELD, DFDS_OUT, NFL)
        implicit none
        real,    intent(in)  :: SIGMA(NSIG)
        real,    intent(out) :: YIELD, DFDS_OUT(NSIG)
        integer, intent(in)  :: NFL

        integer :: I, J, K, IDX
        real    :: SMEAN, DEVIA(3, 3), VARJ2, VARJ3, SQUJ2, SINT3, THETA, SNPHI

        DEVIA    = 0.0
        DFDS_OUT = 0.0
        YIELD    = 0.0

        SMEAN = (SIGMA(1) + SIGMA(2) + SIGMA(4)) / 3.0

        IDX = 0
        do I = 1, 2
            do J = 1, 2
                IDX = IDX + 1
                DEVIA(I, J) = SIGMA(INY(IDX)) - SMEAN * DLT(I, J)
            end do
        end do
        DEVIA(3, 3) = SIGMA(4) - SMEAN

        VARJ2 = 0.0
        VARJ3 = 0.0
        do I = 1, 2
            do J = 1, 2
                VARJ2 = VARJ2 + 0.5 * DEVIA(I, J) * DEVIA(I, J)
                do K = 1, 2
                    VARJ3 = VARJ3 + DEVIA(I, J) * DEVIA(J, K) * DEVIA(K, I) / 3.0
                end do
            end do
        end do
        VARJ2 = VARJ2 + 0.5 * DEVIA(3, 3) * DEVIA(3, 3)
        VARJ3 = VARJ3 + (DEVIA(3, 3)**3) / 3.0

        SQUJ2 = sqrt(VARJ2)
        if (SQUJ2 < 1.0e-12 * UNIAX) then
            SINT3 = 0.0
        else
            SINT3 = -3.0 * ROOT3 * VARJ3 / (2.0 * VARJ2 * SQUJ2)
            if (abs(SINT3) > 1.0) SINT3 = sign(1.0, SINT3)
        end if
        THETA = asin(SINT3) / 3.0

        select case (NCRIT)
        case (1) ! Tresca
            YIELD = 2.0 * cos(THETA) * SQUJ2
        case (2) ! von Mises
            YIELD = ROOT3 * SQUJ2
        case (3) ! Mohr-Coulomb
            SNPHI = sin(FRICT)
            YIELD = (SMEAN * SNPHI + SQUJ2 * (cos(THETA) - sin(THETA) * SNPHI / ROOT3)) / CEQS
        case (4) ! Drucker-Prager
            YIELD = (ALFA * 3.0 * SMEAN + SQUJ2) / CEQS
        end select

        if (NFL == 0) return
        call DF_DSIG(SQUJ2, THETA, VARJ2, DEVIA, DFDS_OUT)
    end subroutine PL_FLOW

    !-------------------------------------------------------------------
    !> @brief Evaluates derivatives of the yield function df/d(sigma_ij)
    !>        for Tresca, von Mises, Mohr-Coulomb, and Drucker-Prager
    !>        criteria (DF_DSIG, with deviatoric dJ3/dsigma trace fixed).
    !-------------------------------------------------------------------
    subroutine DF_DSIG(SQUJ2, THETA, VARJ2, DEVIA, DFDS_OUT)
        implicit none
        real, intent(in)  :: SQUJ2, THETA, VARJ2, DEVIA(3, 3)
        real, intent(out) :: DFDS_OUT(NSIG)

        integer :: I, J, K, L_IDX, M
        real    :: CONS1, CONS2, CONS3, TANTH, TANT3, SINTH, COSTH, COST3, ABTHE
        real    :: VECA1(4), VECA2(4), VECA3(4)

        CONS1 = 0.0
        if (NCRIT == 3) CONS1 = sin(FRICT) / 3.0
        if (NCRIT == 4) CONS1 = ALFA

        VECA1(1) = 1.0
        VECA1(2) = 1.0
        VECA1(3) = 0.0
        VECA1(4) = 1.0

        if (SQUJ2 < 1.0e-12 * UNIAX) then
            DFDS_OUT(1:NSIG) = (CONS1 / CEQS) * VECA1(1:NSIG)
            return
        end if

        TANTH = tan(THETA)
        TANT3 = tan(3.0 * THETA)
        SINTH = sin(THETA)
        COSTH = cos(THETA)
        COST3 = cos(3.0 * THETA)

        L_IDX = 0
        do I = 1, 2
            do J = I, 2
                L_IDX    = L_IDX + 1
                M        = INX(L_IDX)
                VECA2(M) = DEVIA(I, J) / (2.0 * SQUJ2)
                VECA3(M) = -VARJ2 * DLT(I, J) * (2.0 / 3.0)
                do K = 1, 2
                    VECA3(M) = VECA3(M) + DEVIA(I, K) * DEVIA(K, J)
                end do
            end do
        end do
        VECA2(4) = DEVIA(3, 3) / (2.0 * SQUJ2)
        VECA3(4) = DEVIA(3, 3) * DEVIA(3, 3) - VARJ2 * (2.0 / 3.0)

        CONS2 = 0.0
        CONS3 = 0.0
        ABTHE = abs(THETA * (180.0 / PI))

        select case (NCRIT)
        case (1) ! Tresca
            if (ABTHE < 29.0) then
                CONS2 = 2.0 * (COSTH + SINTH * TANT3)
                CONS3 = ROOT3 * SINTH / (VARJ2 * COST3)
            else
                CONS2 = ROOT3
            end if
        case (2) ! von Mises
            CONS2 = ROOT3
        case (3) ! Mohr-Coulomb
            if (ABTHE < 29.0) then
                CONS2 = COSTH * (1.0 + TANTH * TANT3 + CONS1 * (TANT3 - TANTH) * ROOT3)
                CONS3 = (ROOT3 * SINTH + 3.0 * CONS1 * COSTH) / (2.0 * VARJ2 * COST3)
            else
                CONS2 = 0.5 * ROOT3 * (1.0 - sign(1.0, THETA) * CONS1)
            end if
        case (4) ! Drucker-Prager
            CONS2 = 1.0
        end select

        if (NCRIT > 2) then
            CONS1 = CONS1 / CEQS
            CONS2 = CONS2 / CEQS
            CONS3 = CONS3 / CEQS
        end if

        do I = 1, NSIG
            DFDS_OUT(I) = CONS1 * VECA1(I) + CONS2 * VECA2(I) + CONS3 * VECA3(I)
        end do
    end subroutine DF_DSIG

    !-------------------------------------------------------------------
    !> @brief Computes normalized elastic-plastic operator [D_e]{df/dsigma}
    !>        stored in DF_OUT, PSI, and HEPSI (DF_MATRX, Eqs. 10.6 & 7.68).
    !-------------------------------------------------------------------
    subroutine DF_MATRX(DFDS_IN, DF_OUT, PSI, HEPSI)
        implicit none
        real, intent(in)  :: DFDS_IN(NSIG)
        real, intent(out) :: DF_OUT(NSIG), PSI, HEPSI

        integer :: I, J, L_IDX
        real    :: AVKK, EQUP2

        AVKK = DFDS_IN(1) + DFDS_IN(2) + DFDS_IN(4)

        L_IDX = 0
        do I = 1, 2
            do J = I, 2
                L_IDX = L_IDX + 1
                DF_OUT(INX(L_IDX)) = CLAME * DLT(I, J) * AVKK + DFDS_IN(INX(L_IDX))
            end do
        end do
        DF_OUT(4) = CLAME * AVKK + DFDS_IN(4)

        PSI   = 0.0
        EQUP2 = 0.0
        do I = 1, NSIG
            EQUP2 = EQUP2 + RE(I) * DFDS_IN(I) * DFDS_IN(I)
            PSI   = PSI   + RE(I) * DFDS_IN(I) * DF_OUT(I)
        end do
        HEPSI = CEQP * sqrt(EQUP2)
        PSI   = PSI + HARDS * HEPSI
    end subroutine DF_MATRX

    !-------------------------------------------------------------------
    !> @brief Updates boundary unknowns X_B, interior displacements DSOL,
    !>        and normalized stresses ESTRS using plastic multiplier
    !>        increments DELTA_LAMD (UPDATEV).
    !-------------------------------------------------------------------
    subroutine UPDATEV(NLAMD, DELTA_LAMD)
        implicit none
        integer, intent(in) :: NLAMD
        real,    intent(in) :: DELTA_LAMD(NLAMD)

        integer :: I, J, IP, JP, J0
        real    :: PSI, HEPSI, DF_JP(NSIG), S_VEC(NSIG), SS
        real    :: D_SIGP(NTSF)

        ! 1. Assemble normalized plastic stress increment vector D_SIGP(1:NTSF)
        D_SIGP = 0.0
        do JP = 1, NTP
            if (NNOD(JP) == 0) cycle
            call DF_MATRX(DFDS(:, JP), DF_JP, PSI, HEPSI)
            J0 = NSIG * (JP - 1)
            do J = 1, NSIG
                D_SIGP(J0 + J) = DF_JP(J) * DELTA_LAMD(NNOD(JP))
            end do
        end do

        ! 2. Update boundary unknowns X_B = X_B + AC_MAT * D_SIGP
        do I = 1, NN
            SS = X_B(I)
            do J = 1, NTSF
                SS = SS + AC_MAT(I, J) * D_SIGP(J)
            end do
            X_B(I) = SS
        end do

        ! 3. Update interior displacements DSOL = DSOL + EUI_MAT * D_SIGP
        if (L > 0) then
            do I = 1, 2 * L
                SS = DSOL(I)
                do J = 1, NTSF
                    SS = SS + EUI_MAT(I, J) * D_SIGP(J)
                end do
                DSOL(I) = SS
            end do
        end if

        ! 4. Update normalized total/effective stresses ESTRS = ESTRS + E_MAT * D_SIGP
        do IP = 1, NTP
            S_VEC = ESTRS(:, IP)
            do I = 1, NSIG
                do J = 1, NTSF
                    S_VEC(I) = S_VEC(I) + E_MAT(NSIG * (IP - 1) + I, J) * D_SIGP(J)
                end do
            end do
            ESTRS(:, IP) = S_VEC
        end do
    end subroutine UPDATEV

end module assembly_mod
