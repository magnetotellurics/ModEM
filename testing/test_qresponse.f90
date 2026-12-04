program test_qresponse
! ****************************************************************************
! Validates the Q- and C-responses returned by field1d.f90's qResponse1d (S1)
! and field1d_s2.f90's qResponse1d_s2 (S2). The two use algebraically
! independent routes (S1: logarithmic derivative s=aT'/T at the surface;
! S2: internal/external coefficient ratio beta), on top of independently
! written radial solvers.
!
!   1. Uniform sphere vs closed form. For a homogeneous sphere of radius a,
!      T_l = psi_l(ka) inside, s = z j_{l-1}(z)/j_l(z) - l, z=ka, giving
!         Q_l = -(l/(l+1)) j_{l+1}(z)/j_{l-1}(z),   C_l = a/s,
!      k = sqrt(i*omega*mu0*sigma) (native e^{-i*omega*t}). The spherical
!      Bessel ratios are computed here by a separate backward recurrence.
!      Swept from the inductively weak (|z|<<1, Q->0) to the strong-skin-
!      effect (|z|>>1, Q->l/(l+1)) regime, l=1..4.
!   2. Layered Earth (Earth radius, core included): S1 vs S2 for l=1..10
!      over 1 s .. 1e6 s.
!   3. The standard C(Q) relation C=a(l-(l+1)Q)/(l(l+1)(1+Q)) reproduces Cn.
!   4. Uniform Earth at short period: C_1 vs the flat-halfspace value
!      1/sqrt(-i*omega*mu0*sigma) (native), and its conjugate (classical
!      e^{+i*omega*t}) -- settles the sign of Im(C).
! ****************************************************************************

    use field1d, only: conf1d_t, qResponse1d
    use field1d_s2, only: qResponse1d_s2
    implicit none

    integer, parameter  :: lmaxS = 4, lmaxE = 10
    real(8), parameter  :: PI = 3.14159265358979323846d0
    real(8), parameter  :: MU0 = 1.256637d-6   ! same value as field1d.f90's sourcePotential
    type(conf1d_t)      :: earth
    complex(8)          :: Q1(lmaxE), C1(lmaxE), Q2(lmaxE), C2(lmaxE)
    complex(8)          :: Qa, Ca, z, s, Cq, Chs
    complex(8)          :: rr(0:200)
    real(8)             :: a, omega, period, err, errmax_s1, errmax_s2, errmax_12, errmax_cq
    real(8)             :: periods(7)
    integer             :: l, ip, n, nstart, istat, nfail
    logical             :: ok

    nfail = 0

    ! ------------------------------------------------------------------
    ! 1. Uniform sphere vs closed form
    ! ------------------------------------------------------------------
    write(*,*) '=== 1. uniform sphere (r0=1000 m, sigma=1 S/m) vs closed form ==='
    earth%r0 = 1000.0d0; earth%rmax = 2000.0d0; earth%tau = 0.0d0; earth%tol = 1.0d-9
    allocate(earth%layer(1), earth%sigma(1), STAT=istat)
    earth%layer(1) = 0.0d0; earth%sigma(1) = 1.0d0
    a = earth%r0 + 1.0d0      ! the solvers' own reference surface rl(1)

    errmax_s1 = 0; errmax_s2 = 0
    write(*,'(a)') '   omega(rad/s)   l    |z|        Q_analytic                 Q_S1                       relerr S1  relerr S2'
    do ip = -2, 6
        omega = 10.0d0**ip
        period = 2*PI/omega
        call qResponse1d(earth, lmaxS, period, Q1(1:lmaxS), C1(1:lmaxS))
        call qResponse1d_s2(earth, lmaxS, period, Q2(1:lmaxS), C2(1:lmaxS))
        z = sqrt(dcmplx(0.0d0,1.0d0)*omega*MU0*earth%sigma(1)) * a
        ! r_n = j_n/j_{n-1} by backward recurrence r_n = 1/((2n+1)/z - r_{n+1})
        nstart = min(200, lmaxS + 60 + 3*ceiling(abs(z)))
        rr = 0
        do n = nstart-1, 1, -1
            rr(n) = 1.0d0/(dble(2*n+1)/z - rr(n+1))
        end do
        do l = 1, lmaxS
            Qa = -(dble(l)/dble(l+1)) * rr(l+1)*rr(l)
            s  = z/rr(l) - dble(l)
            Ca = a/s
            err = max(abs(Q1(l)-Qa)/abs(Qa), abs(C1(l)-Ca)/abs(Ca))
            errmax_s1 = max(errmax_s1, err)
            err = max(abs(Q2(l)-Qa)/abs(Qa), abs(C2(l)-Ca)/abs(Ca))
            errmax_s2 = max(errmax_s2, err)
            write(*,'(es12.3,i5,es10.2,3(2es12.4,1x),2es11.2)') omega, l, abs(z), Qa, Q1(l), &
                abs(Q1(l)-Qa)/abs(Qa), abs(Q2(l)-Qa)/abs(Qa)
        end do
    end do
    write(*,'(a,es10.2,a,es10.2)') '   max rel. error (Q and C): S1 ', errmax_s1, '   S2 ', errmax_s2
    ok = errmax_s1 < 1.0d-6 .and. errmax_s2 < 1.0d-6
    call report('uniform sphere closed form', ok)
    deallocate(earth%layer, earth%sigma)

    ! ------------------------------------------------------------------
    ! 2./3. Layered Earth: S1 vs S2, and C(Q) relation
    ! ------------------------------------------------------------------
    write(*,*)
    write(*,*) '=== 2./3. layered Earth: S1 vs S2 (l=1..10), and C(Q) relation ==='
    earth%r0 = 6371.0d3; earth%rmax = earth%r0 + 1.0d6; earth%tau = 0.0d0
    allocate(earth%layer(6), earth%sigma(6), STAT=istat)
    earth%layer = (/ 0.0d0, 100.0d3, 410.0d3, 660.0d3, 1600.0d3, 2890.0d3 /)
    earth%sigma = (/ 1.0d-3, 1.0d-2, 1.0d-1, 1.0d0, 3.0d0, 1.0d5 /)
    a = earth%r0 + 1.0d0
    periods = (/ 1.0d0, 10.0d0, 1.0d2, 1.0d3, 1.0d4, 1.0d5, 1.0d6 /)
    errmax_12 = 0; errmax_cq = 0
    write(*,'(a)') '   period(s)  l          Q_S1                    C_S1 (km)'
    do ip = 1, size(periods)
        call qResponse1d(earth, lmaxE, periods(ip), Q1, C1)
        call qResponse1d_s2(earth, lmaxE, periods(ip), Q2, C2)
        do l = 1, lmaxE
            errmax_12 = max(errmax_12, abs(Q1(l)-Q2(l))/abs(Q1(l)), abs(C1(l)-C2(l))/abs(C1(l)))
            Cq = a*(dble(l) - dble(l+1)*Q1(l)) / (dble(l*(l+1))*(1.0d0 + Q1(l)))
            errmax_cq = max(errmax_cq, abs(Cq-C1(l))/abs(C1(l)))
            if (l == 1 .or. l == lmaxE) &
                write(*,'(es11.3,i4,2(2es12.4,1x))') periods(ip), l, Q1(l), C1(l)/1.0d3
        end do
    end do
    write(*,'(a,es10.2)') '   max rel. |S1-S2| (Q and C):      ', errmax_12
    write(*,'(a,es10.2)') '   max rel. |C(Q)-C| (S1):          ', errmax_cq
    call report('layered Earth S1 vs S2', errmax_12 < 1.0d-6)
    call report('C(Q) standard relation', errmax_cq < 1.0d-10)

    ! ------------------------------------------------------------------
    ! 4. Uniform Earth at short period: flat-halfspace limit, sign of Im C
    ! ------------------------------------------------------------------
    write(*,*)
    write(*,*) '=== 4. uniform Earth (sigma=0.01 S/m) vs flat halfspace C ==='
    deallocate(earth%layer, earth%sigma)
    allocate(earth%layer(1), earth%sigma(1))
    earth%layer(1) = 0.0d0; earth%sigma(1) = 1.0d-2
    ok = .true.
    write(*,'(a)') '   period(s)     C_1 native (km)          1/sqrt(-iwmu0 sigma) (km)   classical conj (km)'
    do ip = 1, 3
        period = 10.0d0**(ip-1)
        omega = 2*PI/period
        call qResponse1d(earth, 1, period, Q1(1:1), C1(1:1))
        Chs = 1.0d0/sqrt(dcmplx(0.0d0,-1.0d0)*omega*MU0*earth%sigma(1))
        write(*,'(es11.3,3(2f11.4,2x))') period, C1(1)/1.0d3, Chs/1.0d3, conjg(Chs)/1.0d3
        ! spherical correction is O(C/a) ~ 1e-3 here
        if (abs(C1(1)-Chs)/abs(Chs) > 1.0d-2) ok = .false.
        if (aimag(C1(1)) <= 0.0d0 .or. aimag(Q1(1)) >= 0.0d0) ok = .false.
    end do
    call report('flat-halfspace limit, native Im(C)>0, Im(Q)<0', ok)

    write(*,*)
    if (nfail == 0) then
        write(*,*) 'ALL Q-RESPONSE TESTS PASSED'
    else
        write(*,*) nfail, ' Q-RESPONSE TEST(S) FAILED'
    end if

contains

    subroutine report(name, pass)
        character(*), intent(in) :: name
        logical, intent(in)      :: pass
        if (pass) then
            write(*,*) '  PASS: ', name
        else
            write(*,*) '  FAIL: ', name
            nfail = nfail + 1
        end if
    end subroutine report

end program test_qresponse
