!-----------------------------------------------------------------------
! MODULE: io_mod
!> @brief Input and Output routines for the Axisymmetric Elastoplastic
!>        BEM solver (INPUTEQ and OUTPTEQ).
!-----------------------------------------------------------------------
module io_mod
    use data_mod
    implicit none

    real, parameter :: PI_IO = 4.0 * atan(1.0)

contains

    !-------------------------------------------------------------------
    !> @brief Reads axisymmetric mesh in cylindrical coordinates (r, z),
    !>        3-node quadratic boundary connectivity, material properties,
    !>        element-wise boundary conditions, internal points, quadratic
    !>        internal cells (6-node triangles or 8-node quadrilaterals),
    !>        and plasticity parameters.
    !-------------------------------------------------------------------
    subroutine INPUTEQ()
        implicit none
        character(len=256) :: LINE_BUF
        character(len=80)  :: TITLE
        integer :: I, J, ICELL, IOS, TMP_ND, I_TOK
        real    :: TOK5(5), DIST, SINF, R1, Z1, R2, Z2, R3, Z3, CROSS

        write(IPR, 100)
100     format(' ', 79('*'))

        ! 1. Read job title
        read(INP, '(A)') TITLE
        write(IPR, '(A)') TITLE

        ! 2. Read header line: supports either 4 values (NE, L, GE, XNU -> N = 2*NE)
        !    or 5 values (N, NE, L, GE, XNU -> explicit N for open contours on r=0)
        read(INP, '(A)') LINE_BUF
        do I_TOK = 1, len(LINE_BUF)
            if (LINE_BUF(I_TOK:I_TOK) == ',') LINE_BUF(I_TOK:I_TOK) = ' '
        end do
        TOK5 = 0.0
        read(LINE_BUF, *, iostat=IOS) TOK5(1), TOK5(2), TOK5(3), TOK5(4), TOK5(5)
        if (IOS == 0) then
            N   = nint(TOK5(1))
            NE  = nint(TOK5(2))
            L   = nint(TOK5(3))
            GE  = TOK5(4)
            XNU = TOK5(5)
        else
            read(LINE_BUF, *) NE, L, GE, XNU
            N = 2 * NE
        end if

        write(IPR, 210) N, NE, L, GE, XNU
210     format(//2X, 'AXISYMMETRIC BEM DATA'/ &
               2X, 'NUMBER OF BOUNDARY NODES    =', I5/ &
               2X, 'NUMBER OF BOUNDARY ELEMENTS =', I5/ &
               2X, 'NUMBER OF INTERNAL POINTS   =', I5/ &
               2X, 'SHEAR MODULUS (G)           =', 1PE14.7/ &
               2X, 'POISSON RATIO (NU)          =', 1PE14.7)

        ! Dynamically allocate elastic arrays based on N, NE, and L
        call allocate_arrays()

        ! 3. Read boundary nodal cylindrical coordinates: X(I) = r, Y(I) = z
        write(IPR, 500)
        read(INP, *) (X(I), Y(I), I = 1, N)
        do I = 1, N
            CD(1, I) = X(I)
            CD(2, I) = Y(I)
            write(IPR, 240) I, X(I), Y(I)
        end do
500     format(//2X, 'BOUNDARY NODES COORDINATES (R, Z)'///4X, &
               'NODE', 10X, 'R', 18X, 'Z'/)
240     format(4X, I4, 2(5X, 1PE14.7))

        ! Compute maximum domain dimension DMAX for scaling / axis tolerance
        DMAX = 0.0
        do I = 1, N
            do J = I + 1, N
                DIST = sqrt((X(I) - X(J))**2 + (Y(I) - Y(J))**2)
                if (DIST > DMAX) DMAX = DIST
            end do
        end do
        if (DMAX <= 0.0) DMAX = 1.0

        ! 4. Read 3-node quadratic boundary element connectivity CONEC(NE, 3)
        write(IPR, 600)
600     format(//2X, 'ELEMENT CONNECTIVITY'//4X, &
               'ELE', 6X, 'NODE 1', 6X, 'NODE 2', 6X, 'NODE 3'/)
        do I = 1, NE
            read(INP, *) (CONEC(I, J), J = 1, 3)
            write(IPR, 650) I, (CONEC(I, J), J = 1, 3)
        end do
650     format(3X, I4, 3(6X, I6))

        ! 5. Read element-wise boundary conditions in KODE(1:6*NE) and DFI(1:6*NE):
        !    KODE == 0 -> DFI is prescribed displacement (u_r or u_z)
        !    KODE == 1 -> DFI is prescribed traction     (t_r or t_z)
        write(IPR, 800)
800     format(//2X, 'BOUNDARY CONDITIONS'//35X, 'PRESCRIBED VALUES' / &
               7X, '-----FIRST NODE------', 3X, '-----SECOND NODE-----', 3X, &
               '-----THIRD NODE------'/ &
               1X, 'ELE', 3X, 'R DIR.', 2X, 'C', 3X, 'Z DIR.', 2X, 'C', 3X, &
               'R DIR.', 2X, 'C', 3X, 'Z DIR.', 2X, 'C', 3X, 'R DIR.', &
               2X, 'C', 3X, 'Z DIR.', 2X, 'C'/)
        do I = 1, NE
            read(INP, *) (KODE(6*I-6+J), DFI(6*I-6+J), J = 1, 6)
            write(IPR, 950) I, (DFI(6*I-6+J), KODE(6*I-6+J), J = 1, 6)
        end do
950     format(1X, I3, 6(F9.3, 2X, I1))

        ! 6. Read internal points coordinates (r, z)
        if (L > 0) then
            read(INP, *) (CX(I), CY(I), I = 1, L)
            do I = 1, L
                CD(1, N + I) = CX(I)
                CD(2, N + I) = CY(I)
            end do
        end if

        ! 7. Read optional internal cell control parameters (for elastoplasticity)
        NCELL = 0
        NODC  = 6
        NSIG  = 4
        TOLGP = 1.0e-5
        NAUTO = -6
        read(INP, *, iostat=IOS) NCELL, NODC, NSIG, TOLGP, NAUTO
        if (IOS /= 0) then
            NCELL = 0
        end if

        ! Axisymmetry always carries 4 stress components: [sigma_rr, sigma_zz, sigma_rz, sigma_tt]
        NSIG  = 4
        PR    = XNU
        PR1   = 1.0 - PR
        PR2   = 1.0 - 2.0 * PR
        PR3   = 3.0 - 3.0 * PR
        PR4   = 1.0 - 4.0 * PR
        PR5   = 3.0 - 4.0 * PR
        GAM   = 4.0
        CON   = -1.0 / (4.0 * PI_IO * PR1)
        ROOT3 = sqrt(3.0)
        CLAME = PR / PR2
        CJUP  = 2.0

        ! Allocate plasticity arrays
        call allocate_plastic_arrays()

        if (NCELL > 0) then
            write(IPR, 1000) NCELL, NODC, NSIG, TOLGP, NAUTO
1000        format(///2X, 'AXISYMMETRIC ELASTOPLASTIC PART (INTERNAL CELLS)'// &
                   2X, 'NUMBER OF INTERNAL CELLS (NCELL) =', I5/ &
                   2X, 'NODES PER INTERNAL CELL  (NODC)  =', I5/ &
                   2X, 'STRESS COMPONENTS        (NSIG)  =', I5/ &
                   2X, 'GAUSS TOLERANCE          (TOLGP) =', 1PE13.6/ &
                   2X, 'GAUSS CONTROL            (NAUTO) =', I5// &
                   4X, 'CELL', 15X, 'CONNECTIVITY NODES')

            ! 8. Read internal cells connectivity LNDC(NODC, NCELL)
            do ICELL = 1, NCELL
                read(INP, *) (LNDC(J, ICELL), J = 1, NODC)

                ! Ensure counter-clockwise orientation in the (r, z) meridian plane
                R1 = CD(1, LNDC(1, ICELL)); Z1 = CD(2, LNDC(1, ICELL))
                R2 = CD(1, LNDC(2, ICELL)); Z2 = CD(2, LNDC(2, ICELL))
                R3 = CD(1, LNDC(3, ICELL)); Z3 = CD(2, LNDC(3, ICELL))
                CROSS = (R2 - R1) * (Z3 - Z1) - (Z2 - Z1) * (R3 - R1)
                if (CROSS < 0.0) then
                    if (NODC == 6) then
                        TMP_ND = LNDC(2, ICELL); LNDC(2, ICELL) = LNDC(3, ICELL); LNDC(3, ICELL) = TMP_ND
                        TMP_ND = LNDC(4, ICELL); LNDC(4, ICELL) = LNDC(6, ICELL); LNDC(6, ICELL) = TMP_ND
                    else if (NODC == 8) then
                        TMP_ND = LNDC(2, ICELL); LNDC(2, ICELL) = LNDC(4, ICELL); LNDC(4, ICELL) = TMP_ND
                        TMP_ND = LNDC(5, ICELL); LNDC(5, ICELL) = LNDC(8, ICELL); LNDC(8, ICELL) = TMP_ND
                        TMP_ND = LNDC(6, ICELL); LNDC(6, ICELL) = LNDC(7, ICELL); LNDC(7, ICELL) = TMP_ND
                    end if
                end if

                write(IPR, '(2X, I5, 2X, 8I6)') ICELL, (LNDC(J, ICELL), J = 1, NODC)
            end do

            ! 9. Read material plasticity properties
            read(INP, *) NCRIT, UNIAX, FRICT, HARDI, HARDK, EM
            write(IPR, 1020) NCRIT, UNIAX, FRICT, HARDI, HARDK, EM
1020        format(/2X, 'NCRIT', 6X, 'UNIAX', 8X, 'FRICT', 8X, 'HARDI', 8X, 'HARDK', &
                   9X, 'EM'/2X, I3, 3X, 1P5E13.5)

            ! 10. Read incremental-iterative parameters
            read(INP, *) NINCS, FINCR, MITER, TOLER
            write(IPR, 1030) NINCS, FINCR, MITER, TOLER
1030        format(/2X, 'NINCS     FINCR    MITER     TOLER'/ &
                   2X, I4, 4X, F8.6, I7, 1PE14.4)

            ! Normalize plasticity parameters by 2*GE (as in Gao & Davies BEMECH)
            FRICT = FRICT * (PI_IO / 180.0)
            SINF  = sin(FRICT)
            ALFA  = 0.0
            CEQS  = 1.0
            if (NCRIT == 4) ALFA = 2.0 * SINF / (ROOT3 * (3.0 - SINF))
            if (NCRIT == 3) CEQS = 0.5 * (1.0 - SINF)
            if (NCRIT == 4) CEQS = 1.0 / ROOT3 - ALFA
            if (NCRIT == 3) UNIAX = UNIAX * cos(FRICT) / CEQS
            if (NCRIT == 4) UNIAX = (6.0 * UNIAX * cos(FRICT) / (ROOT3 * (3.0 - SINF))) / CEQS
            CEQP = sqrt(2.0 / 3.0)
            if (NCRIT == 3) CEQP = sqrt(2.0) * (1.0 - SINF) / sqrt(3.0 - 2.0 * SINF + 3.0 * SINF**2)
            if (NCRIT == 4) CEQP = (1.0 / ROOT3 - ALFA) / sqrt(3.0 * ALFA * ALFA + 0.5)

            UNIAX = UNIAX / (2.0 * GE)
            HARDI = EM * HARDI / (2.0 * GE)
            HARDK = (1.0 - EM) * HARDK / (2.0 * GE)
            HARDS = HARDI + HARDK
        end if

    end subroutine INPUTEQ

    !-------------------------------------------------------------------
    !> @brief Prints axisymmetric displacements, tractions, stresses
    !>        [sigma_rr, sigma_zz, sigma_rz, sigma_tt, sigma_vm], and
    !>        equivalent plastic strains at boundary nodes & internal points.
    !-------------------------------------------------------------------
    subroutine OUTPTEQ()
        implicit none
        integer :: I, K, EL
        real :: TR_BEF, TZ_BEF, TR_AFT, TZ_AFT

        write(IPR, 100)
100     format(' ', 79('*')//1X, 'RESULTS'//2X, 'BOUNDARY NODES'///10X, &
               'R', 17X, 'Z', 11X, 'DISPLACEMENT R', 4X, 'DISPLACEMENT Z'/)
        do I = 1, N
            write(IP1, '(3(1X, 1PE16.8))') FI(2*I-1), FI(2*I), sqrt(FI(2*I-1)**2 + FI(2*I)**2)
            write(IPR, 200) X(I), Y(I), FI(2*I-1), FI(2*I)
        end do
200     format(4(4X, 1PE14.7))

        write(IPR, 150)
150     format(///28X, 'TRACTION R', 3X, 'TRACTION Z', 3X, 'TRACTION R', &
               3X, 'TRACTION Z'/7X, 'R', 12X, 'Z', 7X, 'BEFORE NODE', 2X, 'BEFORE NODE', &
               2X, 'AFTER NODE', 3X, 'AFTER NODE'/)

        do I = 1, N
            TR_BEF = 0.0; TZ_BEF = 0.0
            TR_AFT = 0.0; TZ_AFT = 0.0
            do EL = 1, NE
                if (CONEC(EL, 2) == I) then
                    TR_BEF = DFI(6*EL - 3)
                    TZ_BEF = DFI(6*EL - 2)
                    TR_AFT = DFI(6*EL - 3)
                    TZ_AFT = DFI(6*EL - 2)
                else
                    if (CONEC(EL, 3) == I) then
                        TR_BEF = DFI(6*EL - 1)
                        TZ_BEF = DFI(6*EL)
                    end if
                    if (CONEC(EL, 1) == I) then
                        TR_AFT = DFI(6*EL - 5)
                        TZ_AFT = DFI(6*EL - 4)
                    end if
                end if
            end do
            write(IPR, 250) X(I), Y(I), TR_BEF, TZ_BEF, TR_AFT, TZ_AFT
        end do
250     format(6(1X, 1PE12.5))

        ! Write boundary stresses [sigma_rr, sigma_zz, sigma_rz, sigma_tt, sigma_vm, epstn]
        write(IPR, 260)
260     format(///2X, 'BOUNDARY NODES STRESSES AND PLASTIC STRAINS'// &
               7X, 'R', 14X, 'Z', 10X, 'SIGMA RR', 7X, 'SIGMA ZZ', 7X, &
               'SIGMA RZ', 7X, 'SIGMA TT', 6X, 'VON MISES', 5X, 'EQ-P-STRAIN')
        do I = 1, N
            write(IP3, '(6(1X, 1PE16.8))') SBOU(I, 1), SBOU(I, 2), SBOU(I, 3), &
                                           SBOU(I, 4), SBOU(I, 5), EPSTN(I)
            write(IPR, 270) X(I), Y(I), SBOU(I, 1), SBOU(I, 2), SBOU(I, 3), &
                            SBOU(I, 4), SBOU(I, 5), EPSTN(I)
        end do
270     format(8(1X, 1PE14.6))

        if (L > 0) then
            write(IPR, 300)
300         format(///2X, 'INTERNAL POINTS DISPLACEMENTS'//8X, 'R', 15X, 'Z', 9X, &
                   'DISPLACEMENT R', 2X, 'DISPLACEMENT Z')
            do K = 1, L
                write(IPR, 400) CX(K), CY(K), DSOL(2*K-1), DSOL(2*K)
                write(IP2, '(3(1X, 1PE16.8))') DSOL(2*K-1), DSOL(2*K), &
                                               sqrt(DSOL(2*K-1)**2 + DSOL(2*K)**2)
            end do

            write(IPR, 350)
350         format(//2X, 'INTERNAL POINTS STRESSES AND PLASTIC STRAINS'// &
                   7X, 'R', 14X, 'Z', 10X, 'SIGMA RR', 7X, 'SIGMA ZZ', 7X, &
                   'SIGMA RZ', 7X, 'SIGMA TT', 6X, 'VON MISES', 5X, 'EQ-P-STRAIN')
            do K = 1, L
                write(IP4, '(6(1X, 1PE16.8))') SSOL(4*K-3), SSOL(4*K-2), SSOL(4*K-1), &
                                               SSOL(4*K), SVM_INT(K), EPSTN(N + K)
                write(IPR, 450) CX(K), CY(K), SSOL(4*K-3), SSOL(4*K-2), SSOL(4*K-1), &
                                SSOL(4*K), SVM_INT(K), EPSTN(N + K)
            end do
        end if
400     format(4(2X, 1PE14.7))
450     format(8(1X, 1PE14.6))

        write(IPR, 5000)
5000    format(' ', 79('*'))

    end subroutine OUTPTEQ

end module io_mod
