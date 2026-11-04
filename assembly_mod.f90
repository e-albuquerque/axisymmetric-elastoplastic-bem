!-----------------------------------------------------------------------
! MODULE: assembly_mod
!> @brief Axisymmetric Elastostatic Boundary Element integration,
!>        diagonal H-matrix evaluation (axial rigid-body + radial
!>        inflation state), boundary & internal stress recovery, and
!>        coupling matrices AB_MAT, AU_MAT, ASIG_MAT, and boundary rows
!>        of ESIG_MAT (PBSCOEF).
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

end module assembly_mod
