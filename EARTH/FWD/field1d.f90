! *****************************************************************************
module field1d
	! Implements 1D analytic forward modelling

  use utilities
  use polpak
  use griddef
  use sg_vector
  implicit none

  private

  ! ***************************************************************************
  ! * type conf1d_t contains the configuration for the 1d forward solver

  type, public :: conf1d_t

      real(8), dimension(:), pointer    :: layer ! tops of layers
      real(8), dimension(:), pointer    :: sigma ! layer conductivities
      real(8)                           :: tau ! near-surface conductance
      real(8)                           :: tol ! tolerance
      real(8)                           :: r0 ! Earth's radius in meters
      real(8)                           :: rmax ! boundary of the domain in meters
      logical                           :: allocated

  end type conf1d_t ! conf1d_t

  ! Legendre polynomials are computed once and saved for efficiency;
  ! this becomes very important in an inversion when this module is called repeatedly
  ! The dimensions are (Nt+1,lmax+1,lmax+1).
  ! Once these are computed, legendre_allocated values are set to .true.
  real(8), dimension(:,:,:), allocatable, private, save  :: node_P_lm
  real(8), dimension(:,:,:), allocatable, private, save  :: edge_P_lm
  logical, private, save                                 :: legendre_allocated_at_nodes=.false.
  logical, private, save                                 :: legendre_allocated_at_edges=.false.

  type (timer_t), public, save          :: fwd1d_timer

  public        :: legendre_deallocate_at_nodes
  public        :: legendre_deallocate_at_edges
  public        :: sourceField1d, sourcePotential, surfaceField1d, qResponse1d
  ! Widened for reuse by the independent field1d_s2 module (Sun & Egbert,
  ! 2012, Section 2 solver): these Legendre/VSH routines are pure angular
  ! math, already independently verified against sympy, and are shared
  ! rather than re-derived to avoid re-introducing the kind of subtle
  ! phase/sign bug that took a long time to isolate here.
  public        :: legendre_norm, legendre_sch, vsharm


Contains

subroutine legendre_deallocate_at_nodes()
! For efficiency in an inversion, we save the Legendre polynomials once these
! have been computed. We reuse these whenever this module is invoked again.
! Use this subroutine to explicitly deallocate these arrays.

    integer     :: istat

    deallocate(node_P_lm, STAT=istat)
    legendre_allocated_at_nodes=.false.

end subroutine

subroutine legendre_deallocate_at_edges()
! For efficiency in an inversion, we save the Legendre polynomials once these
! have been computed. We reuse these whenever this module is invoked again.
! Use this subroutine to explicitly deallocate these arrays.

    integer     :: istat

    deallocate(edge_P_lm, STAT=istat)
    legendre_allocated_at_edges=.false.

end subroutine

subroutine legendre_norm(lmax,cost,P_lm)
! usage: compute fully normalised Legendre polynomials. To match the Matlab code,
! need to divide by 2*pi. This is part of the vsharm subroutine;
! however, we have taken the computation of Pnm out of the subroutine to improve
! on efficiency, and call it only when cost is updated.

    integer, intent(in)                                         :: lmax
    real(8), intent(in)                                         :: cost
    real(8),    dimension(lmax+1,lmax+1), intent(inout)         :: P_lm
    ! local
    integer     :: l,m

    P_lm(:,:) = 0.0d0
    do m = 0,lmax
        call legendre_associated_normalized(lmax,m,cost,P_lm(:,m+1))
    end do
    !weird... no division by 2*pi needed to match the Matlab code
    !P_lm(:,:) = P_lm(:,:) / (2.0d0 * PI)

end subroutine

subroutine legendre_sch(lmax,cost,P_lm)
! usage: compute a version of Schmidt semi-normalised Legendre polynomials
! for all degrees and orders at one node. This is part of the vsharm subroutine;
! however, we have taken the computation of Pnm out of the subroutine to improve
! on efficiency, and call it only when cost is updated.

    integer, intent(in)                                         :: lmax
    real(8), intent(in)                                         :: cost
    real(8),    dimension(lmax+1,lmax+1), intent(inout)         :: P_lm
    ! local
    real(8)     :: rone
    integer     :: l,m

    rone = 1.0d0

    !compute Schmidt Seminormalized Associated Legendre Functions, defined as:
    !Q_n^m(x) = P_n(x) for m=0
    !Q_n^m(x) = (-1)^m sqrt ( 2 * (n-m)! / (n+m)! ) P_n^m for m>0
    P_lm(:,:) = 0.0d0
    do m = 0,lmax
        call legendre_associated(lmax,m,cost,P_lm(:,m+1))
    end do
    do l = 1,lmax
        do m = 1,l
            P_lm(l+1,m+1) = P_lm(l+1,m+1) * ( (-1)**m ) * &
                sqrt ( 2.*rone * ( d_factorial(l - m) ) / ( d_factorial(l + m) ) )
            ! an additional factor to make this scaling correct
            P_lm(l+1,m+1) = ( (-1)**(m) / sqrt(2.*rone) ) * P_lm(l+1,m+1)
        end do
    end do

end subroutine

subroutine vsharm(lmax,cost,phi,P_lm,Y,Yt,Yp)
! usage: compute vector spherical harmonics for all degrees and orders at one node
! vector spherical harmonic components (l,m+1), l = 1,..,lmax; m = 0,..,lmax
! Ynm=sqrt((2n+1)/4pi*(n-m)!/(n+m)!)*Pnm(cost)(exp(imphi))
!
! for extra efficiency, we have taken the computation of Pnm out of the subroutine
! and call it only when cost is updated.
!
! Output Arguments
!
!       Y:     (n+1) by lt array, spherical harmonics of orders 0,...,n
!       Yt:    (n+1) by lt array, Yt=\partial{Y}/\partial{theta}
!       Yp:    (n+1) by lt array, Yp=(\partial{Y}/\partial{phi})/sin(theta)

	integer, intent(in)		                                    :: lmax
	real(8), intent(in)		                                    :: cost,phi
	real(8),    dimension(lmax+1,lmax+1), intent(in)            :: P_lm
	complex(8), dimension(lmax,lmax+1), intent(inout)		    :: Y
	complex(8), dimension(lmax,lmax+1), intent(inout), optional :: Yt,Yp
	! local
    real(8), dimension(lmax  ,lmax+1)     :: P
	real(8)     :: tiny,rone
	integer     :: l,m
	complex(8)  :: ep,ep0,cone

	if (lmax <= 0) then
	    write(0,*) 'Error in vsharm: this only works for lmax >= 1'
	end if
	rone = 1.0d0
    cone = dcmplx(0.0d0,1.0d0)
    ep = exp(cone*phi)

    !compute Schmidt Seminormalized Associated Legendre Functions, defined as:
    !Q_n^m(x) = P_n(x) for m=0
    !Q_n^m(x) = (-1)^m sqrt ( 2 * (n-m)! / (n+m)! ) P_n^m for m>0
    !then scale further by (-1)^m / sqrt(2) to get the correct scaling
    !note that these are computed from n=0 ... so ignore P_1 in this function
    !call legendre(lmax,cost,P_lm)

    !make the logic simpler by removing degree zero at this point
    P(1:lmax,:) = P_lm(2:lmax+1,:)

    !now convert this to vector spherical harmonics
    Y = P
    do l = 1,lmax
        ep0 = cmplx(1.0d0,0.0d0)
        do m = 1,l
            ep0 = ep0 * ep
            Y(l,m+1) = ep0 * Y(l,m+1)
        end do
    end do

    if (.not. present(Yt)) then
        return
    end if

    Yt(:,:) = cmplx(0.0d0,0.0d0)
    do l = 1,lmax

        Yt(l,1)=sqrt((l)*(l+1.0d0))*P(l,2);
        do m=1,l-1
            Yt(l,m+1)=(sqrt((l-m)*(l+m+rone))*P(l,m+2) - sqrt((l+m)*(l-m+rone))*P(l,m))/2
        end do
        Yt(l,l+1)=-sqrt(l/(2.*rone))*P(l,l)

        ep0 = cmplx(1.0d0,0.0d0)
        do m=1,l
            ep0 = ep0 * ep
            Yt(l,m+1) = ep0 * Yt(l,m+1)
        end do

    end do

    if (.not. present(Yp)) then
        return
    end if

    Yp(:,:) = cmplx(0.0d0,0.0d0)
    tiny=1e-30
    do l = 1,lmax

        !Yp(:,1) = cmplx(0.0d0,0.0d0)
        do m = 1,l-1
            if (abs(abs(cost)-rone) < tiny) then ! at the poles
                Yp(l,m+1)=sqrt((l-m)*(l+m+rone))*(P(l,m+2) &
                  +sqrt((l+m)*(l-m+rone))*P(l,m))/(2.*cone*cost)
            else
                Yp(l,m+1)=cone*m*P(l,m+1)/sqrt(rone-cost**2)
            end if
        end do
        if (abs(abs(cost)-rone) < tiny) then ! at the poles
            Yp(l,l+1)=sqrt(2.*rone*l)*P(l,l)/(2.*cone*cost)
        else
            Yp(l,l+1)=cone*l*P(l,l+1)/sqrt(rone-cost**2)
        end if

        ep0 = cmplx(1.0d0,0.0d0)
        do m=1,l
            ep0 = ep0 * ep
            Yp(l,m+1) = ep0 * Yp(l,m+1)
        end do

    end do

end subroutine

subroutine airprop(lmax,r0,rn0,rnp0,r,rni,rnip,sumup)
!airprop propagates into the air(r0) 
!given the BC at the surface r0
!rn0,rnp0 have to have the dimension of number of sph. harm. degrees

	integer, intent(in)             		        :: lmax
    real(8), intent(in)                             :: r0,r
	complex(8), dimension(lmax), intent(in)         :: rn0,rnp0
	complex(8), dimension(lmax), intent(inout)	    :: rni,rnip
    logical, intent(in)                             :: sumup
    ! local
    complex(8), dimension(lmax)   :: rnr,rnrp
    complex(8)                      :: rr,rrn,rn1,rn1p,rn2,rn2p
    complex(8)                      :: A1,A2
    integer                         :: l,istat

    if (size(rn0) /= (lmax)) then
        write(0,*) 'Error in airprop: rn0 should have dimension of lmax'
    end if
    if (size(rnp0) /= (lmax)) then
        write(0,*) 'Error in airprop: rnp0 should have dimension of lmax'
    end if

    rni(:) = 0
    rnip(:) = 0
    rnr(:) = 0
    rnrp(:) = 0

    rr = r/r0; rrn=1

    do l=1,lmax

        rrn  = rrn*rr
        rn1  = rrn*rr
        rn1p = (l+1)*rn1/r
        rn2  = 1./(rrn)
        rn2p = -l*rn2/r

        A1 = (l*rn0(l)+r0*rnp0(l))/(2*l+1)

        A2 = ((l+1)*(rn0(l)-A1) - r0*(rnp0(l)-A1*(l+1)/r0))/(2*l+1)

        rni(l) = A1*rn1
        rnr(l) = A2*rn2
        rnip(l) = A1*rn1p
        rnrp(l) = A2*rn2p

    end do

    if (sumup) then
        rni=rni+rnr
        rnip=rnip+rnrp
    end if

end subroutine

subroutine rbsls0(lmax,z0,z,type,Rbl,Rblp)
!Computes the ricatti bessel function and
!the derivative scaled by exp(-+abs(imag(z0)))
!and by (2l+-1)!!^+-1
!and by z0^-+l
!to lessen possible overflow and underflow

	integer, intent(in)		                :: lmax
	complex(8), intent(in)		            :: z0,z
	integer, intent(in)		                :: type
	complex(8), dimension(:), intent(inout)	:: Rbl,Rblp
	! local
    complex(8), dimension(:), allocatable   :: Rl
	complex(8)                              :: Sl,Sl0
    complex(8)                              :: cone,ctwo
	integer                                 :: l,istat

	cone = cmplx(0.0d0,1.0d0)
	ctwo = cmplx(0.0d0,2.0d0)

    if ((size(Rbl) .ne. (lmax)) .or. (size(Rblp) .ne. (lmax))) then
        write(0,*) 'Error in rbsls0: output array sizes must be equal to the number of sph. harm. degrees'
    end if
    Rbl(:) = 0
    Rblp(:)= 0

    select case (type)

        case(1)

            allocate(Rl(lmax), STAT=istat)
            call rrbessel(lmax,z,Rl)
            !write(*,*) 'Rl=',Rl
            Sl = 1./ctwo*(exp(cone*z-dimag(z0))-exp(-cone*z-dimag(z0)))
            do l=1,lmax
                Sl0=(2*l+1)/z0*Sl
                Sl =Sl0*Rl(l)
                Rbl(l) =Sl
                Rblp(l)=Sl0-l*Sl/z
            end do
            deallocate(Rl, STAT=istat)

        case(2)

            allocate(Rl(1), STAT=istat)
            Sl=-cone*exp(cone*z+dimag(z0))
            Rl(1)=(1./z)-cone
            do l=1,lmax
                Sl0 = z0/(2*l+1)*Sl
                Sl = Sl0*Rl(1)
                Rbl(l) = Sl
                Rblp(l)= Sl0-l*Sl/z
                Rl(1)=((2*l+1)/z)-1./Rl(1)
            end do
            deallocate(Rl, STAT=istat)
    end select

end subroutine


subroutine rrbessel(lmax,z,Rl)
! ratio of riccati bessel functions 
! between adjascent orders rl=SH_(l)/SH_(l-1)

	integer, intent(in)		                :: lmax
	complex(8), intent(in)		            :: z
	complex(8), dimension(:), intent(inout)	:: Rl
	! local
	complex(8)  :: rl1
	integer     :: l

    if (size(Rl) .ne. (lmax)) then
        write(0,*) 'Error in rrbessel: output array size must be equal to the number of sph. harm. degrees'
    end if

    ! Very large |z| (e.g. the sigma=1e5 core at periods of seconds, |z|~1e6):
    ! the Lentz continued fraction needs ~4.4*sqrt(|z|) iterations and would hit
    ! contFrac's 10000-iteration cap near |z|~2e6. There, Im(z)=|z|/sqrt(2) is
    ! huge, so psi_l = z*j_l = z*(h_l^(1)+h_l^(2))/2 is h_l^(2)-dominated to
    ! relative accuracy e^{-2 Im z}, and the ratio is that of h^(2), which has
    ! the closed-form start R_1 = i + 1/z and is stable under upward recursion
    ! R_l = (2l-1)/z - 1/R_{l-1}. Verified against mpmath to ~1e-15 for
    ! |z|>=1e5, l<=300 (guard lmax <= |z|/100 keeps us in that regime).
    if (abs(z) >= 1.0d5 .and. aimag(z) > 40.0d0 .and. dble(lmax) <= abs(z)/100.0d0) then
        rl1 = dcmplx(0.0d0,1.0d0) + 1.0d0/z
        Rl(1) = rl1
        do l=2,lmax
            rl1 = (2*l-1)/z - 1.0d0/rl1
            Rl(l) = rl1
        end do
        return
    end if

    rl1=1./contFrac(a,lmax,z)
    do l=lmax,1,-1
        Rl(l)=rl1
        rl1=1./((2*l-1)/z-rl1)
    end do

end subroutine

function contFrac(a,lmax,z) result (f)
!continued fraction

    complex(8), external            	    :: a
    integer, intent(in)                     :: lmax
    complex(8), intent(in)                  :: z
    complex(8)                              :: f
    ! local
    complex(8)              :: g,h,r,ak
    real(8)                 :: tiny
    logical                 :: conv
    integer                 :: k

    tiny=1e-30;
    f = a(0,lmax,z)
    if (abs(f) < tiny) then
        f = tiny
    end if
    g = f
    h = 0
    r = 1
    conv=.false.
    k=1
    do
        ak=a(k,lmax,z)
        g=ak+1./g
        if (abs(g) < tiny) then
            g = tiny
        end if
        h=ak+1.*h
        if (abs(h) < tiny) then
            h = tiny
        end if
        h=1./h
        r=g*h
        f=f*r

        ! abs(r-1) is NaN when f has overflowed; the comparison always fails, causing infinite loop
        if (abs(r-1)<=1.e-14) then
            conv=.true.
            exit
        end if
        if (k > 10000) then
            write(0,*) 'WARNING contFrac: no convergence after 10000 iterations at z=',z
            exit
        end if
        k=k+1;
    end do

end function


complex(8) function a(n,lmax,z)

    integer, intent(in)           :: n,lmax
    complex(8), intent(in)        :: z

    a = ((-1)**n)*(2*lmax+1+2*n)/z

end function


subroutine rbslprop(lmax,z0,phn0,phnp0,z,phn,phnp)
!propagate ricatti bessel function from z0 to z
!given its value and derivative at z0

	integer, intent(in)		    :: lmax
	complex(8), intent(in)		:: z0,z
	complex(8), dimension(lmax), intent(in)    :: phn0,phnp0
	complex(8), dimension(lmax), intent(inout)	:: phn,phnp
    ! local
    complex(8), dimension(lmax) :: Sn,Snp,Cn,Cnp
    complex(8), dimension(lmax) :: Sn0,Snp0,Cn0,Cnp0
    complex(8), dimension(lmax) :: phn0h,phnp0h,An,Bn
    complex(8)  :: wr
    integer     :: l,istat

    call rbsls0(lmax,z0,z0,1,Sn0,Snp0)
    call rbsls0(lmax,z0,z0,2,Cn0,Cnp0)
    !write(*,*) 'Sn0 type 1:',Sn0
    !write(*,*) 'Cn0 type 2:',Cn0

    wr = -cmplx(0.,1.);

    do l = 1,lmax
        An(l) = (Cnp0(l)*phn0(l)-Cn0(l)*phnp0(l))*wr;

        phn0h(l)=phn0(l)-An(l)*Sn0(l);
        phnp0h(l)=phnp0(l)-An(l)*Snp0(l);

        Bn(l) = (Sn0(l)*(phnp0h(l))-Snp0(l)*(phn0h(l)))*wr;
    end do

    call rbsls0(lmax,z0,z,1,Sn,Snp)
    call rbsls0(lmax,z0,z,2,Cn,Cnp)
    
    do l = 1,lmax
        phn(l) = Sn(l)*An(l)+Cn(l)*Bn(l)
        phnp(l) = Snp(l)*An(l)+Cnp(l)*Bn(l)
    end do

end subroutine

subroutine sourcePotential(earth,lmax,period,Rr,Rs,Tnr,Tnsp,Tnrp,Tns,Qn,Cn)
!in Matlab, optionally shift to mid-faces

    type (conf1d_t), intent(in)         :: earth ! configuration structure
    integer, intent(in)                 :: lmax ! maximum sph. harm. degree
    real(8), intent(in)                 :: period ! period in seconds
    real(8), dimension(:), intent(in)   :: Rr,Rs ! radii for vertical and lateral potentials
    complex(8), dimension(:,:), intent(inout)           :: Tnr,Tnsp  ! potential coefficients
    complex(8), dimension(:,:), intent(inout), optional :: Tnrp,Tns  ! dual-grid potentials
    ! Optional Q- and C-responses per degree l=1..lmax (see qResponse1d for the
    ! definitions and conventions). Cn is in metres. Native e^{-i*omega*t}.
    complex(8), dimension(:), intent(out), optional     :: Qn,Cn
    !
    ! The four potential arrays form a 2x2 table by radial position and quantity:
    !
    !                  cell-centre radii (Rr)    face radii (Rs)
    !   T  (value):         Tnr                     Tns      (optional)
    !   T' (r-deriv):       Tnrp     (optional)     Tnsp
    !
    ! Tnr and Tnsp are always computed (primary staggering: H on EDGE, E on FACE).
    ! Tnrp and Tns are optional; pass them when the dual staggering is needed
    ! (H on FACE, E on EDGE).  In conducting layers T' = kl * d(T)/d(kl*r);
    ! in the air layer T' = d(T)/dr directly (no kl factor).  In both cases
    ! the stored value equals dT/dr after the kl cancellation.
    ! local
    integer, dimension(lmax)    :: Ns
    complex(8), dimension(:), allocatable      :: rn0,rnp0,phn0,phnp0
    complex(8), dimension(:), allocatable      :: tnr1,tnsp1,tn,tnp,tni,tmp
    complex(8), dimension(:), allocatable      :: Rl_core
    real(8), dimension(:), allocatable         :: rl
    complex(8), dimension(:), allocatable      :: kl
    real(8)             :: mu0,pi,omega,rmax
    real(8)             :: overflow_arg,dr_sub,r_sub_bot,r_sub_top
    integer             :: idr,idrmin,idrmax,ids,idsmin,idsmax
    integer             :: i,j,k,l,m,ll,Nl,Nrr,Nrs,istat,nsub,isub
    logical             :: sumup

    !Physical model
    mu0 = 1.256637e-6 !(H/m)
    pi = 3.14159265357898

    !No computations are performed for l=0
    if (lmax <= 0) then
        write(0,*) 'Error in sourcePotential: no potentials exist for degree 0 (no magnetic monopoles)'
        return
    end if

    Nl=size(earth%layer) ! number of layers
    if (size(earth%sigma) .ne. Nl) then
      write(0,*) 'Error in sourcePotential: Number of elements in arrays layer and sigma must be equal'
    end if
    if (earth%layer(1) > 0) then
      write(0,*) 'Error in sourcePotential: Depth of 1st layer must be zero'
    end if

    allocate(rl(Nl),kl(Nl),STAT=istat)
    omega = 2*pi/period
    do j = 1,Nl
        rl(j) = earth%r0 +1.0d0 - earth%layer(j) ! add one meter to r0 to make sure it's above the thinsheet
        kl(j) = sqrt(cmplx(0.,1.)*omega*mu0*earth%sigma(j))
    end do
    rmax = earth%rmax + 1.0d0 ! add one meter to rmax to make sure the whole domain is included

    ! Info: report layers that require sub-stepping (Im(kl)*thickness > 200).
    do j = 1, Nl-1
        overflow_arg = abs(aimag(kl(j))) * (rl(j) - rl(j+1))
        if (overflow_arg > 200.0d0) then
            write(*,'(a,i3,a,es10.3,a,i3,a,f10.3,a)') &
                ' INFO sourcePotential: layer ', j, &
                ' |Im(kl)|*thickness =', overflow_arg, &
                ', using ', max(1,ceiling(overflow_arg/200.0d0)), &
                ' sub-steps at T=', period, ' s'
        end if
    end do
    !-----------------------------------------------------------!

    !Radial response
    Nrs=size(Rs)
    Nrr=size(Rr)

    allocate(tnr1(lmax),tnsp1(lmax),tn(lmax),tnp(lmax),tni(lmax),tmp(lmax),STAT=istat)
    allocate(rn0(lmax),rnp0(lmax),phn0(lmax),phnp0(lmax),STAT=istat)

    !within the inner core
    call find_index(Rr,0.d0,rl(Nl),idrmin,idrmax)
    !write(*,*) 'Layer ',Nl,'(Core): ',idrmin,idrmax
    if ((idrmin > 0) .and. (idrmax > 0)) then
        do idr=idrmin,idrmax
            call rbsls0(lmax,kl(Nl)*rl(Nl),kl(Nl)*Rr(idr),1,tnr1,tmp)
            Tnr(idr,:)=tnr1(:)
            if (present(Tnrp)) Tnrp(idr,:) = kl(Nl)*tmp(:)
            !write(*,*) 'core,idr,tnr1: ',Nl,idr,tnr1
        end do
    end if

    call find_index(Rs,0.d0,rl(Nl),idsmin,idsmax)
    !write(*,*) 'Layer ',Nl,'(Core): ',idsmin,idsmax
    if ((idsmin > 0) .and. (idsmax > 0)) then
        do ids=idsmin,idsmax
            call rbsls0(lmax,kl(Nl)*rl(Nl),kl(Nl)*Rs(ids),1,tmp,tnsp1)
            Tnsp(ids,:)=kl(Nl)*tnsp1(:)
            if (present(Tns)) Tns(ids,:) = tmp(:)
            !write(*,*) 'core,ids,tnsp1: ',Nl,ids,tnsp1
        end do
    end if

    call rbsls0(lmax,kl(Nl)*rl(Nl),kl(Nl)*rl(Nl),1,tn,tnp)

    ! For l >> |kl_core * r_core| the type-1 Bessel function Sl(l) underflows to 0,
    ! making tnp/tn = 0/0 = NaN. Compute the normalized impedance kl*(1/Rl - l/z0)
    ! directly from Rl (which stays O(1) in the downward recurrence) to avoid 0/0.
    allocate(Rl_core(lmax), STAT=istat)
    call rrbessel(lmax, kl(Nl)*rl(Nl), Rl_core)
    do i = 1,lmax
        tnp(i) = kl(Nl)*(1.0d0/Rl_core(i) - cmplx(real(i,8),0.0d0)/(kl(Nl)*rl(Nl)))
    end do
    deallocate(Rl_core, STAT=istat)

    ! Guard against 0/0: when Sl(i) underflows, Tnr(core obs, i) also underflowed → 0 is correct.
    do i = 1,lmax
        if (abs(tn(i)) > 0.0d0) then
            Tnr(:,i)=Tnr(:,i)/tn(i)
            Tnsp(:,i)=Tnsp(:,i)/tn(i)
            if (present(Tnrp)) Tnrp(:,i) = Tnrp(:,i)/tn(i)
            if (present(Tns))  Tns(:,i)  = Tns(:,i) /tn(i)
        else
            Tnr(:,i) = cmplx(0.0d0,0.0d0)
            Tnsp(:,i) = cmplx(0.0d0,0.0d0)
            if (present(Tnrp)) Tnrp(:,i) = cmplx(0.0d0,0.0d0)
            if (present(Tns))  Tns(:,i)  = cmplx(0.0d0,0.0d0)
        end if
    end do

    !between layers — sub-stepped to keep Im(kl)*dr_sub <= 200 within each rbslprop call,
    !preventing exp() overflow in rbsls0 type 1 for thick conducting layers at short periods.
    !The normalisation Tnr /= tn at each sub-step top advances the reference level so that
    !all accumulated Tnr/Tnsp values remain O(1) regardless of layer thickness or period.
    do ll=Nl-1,1,-1

        overflow_arg = abs(aimag(kl(ll))) * (rl(ll) - rl(ll+1))
        nsub = max(1, ceiling(overflow_arg / 200.0d0))
        dr_sub = (rl(ll) - rl(ll+1)) / nsub

        do i = 1,lmax
            phn0(i) = cmplx(1.0d0,0.0d0)
            phnp0(i) = tnp(i)/kl(ll)
        end do
        r_sub_bot = rl(ll+1)

        do isub = 1,nsub
            r_sub_top = rl(ll+1) + isub*dr_sub

            call find_index(Rr,r_sub_bot,r_sub_top,idrmin,idrmax)
            if ((idrmin > 0) .and. (idrmax > 0)) then
                do idr=idrmin,idrmax
                    call rbslprop(lmax,kl(ll)*r_sub_bot,phn0,phnp0,kl(ll)*Rr(idr),tnr1,tmp)
                    Tnr(idr,:)=tnr1(:)
                    if (present(Tnrp)) Tnrp(idr,:) = kl(ll)*tmp(:)
                end do
            end if

            call find_index(Rs,r_sub_bot,r_sub_top,idsmin,idsmax)
            if ((idsmin > 0) .and. (idsmax > 0)) then
                do ids=idsmin,idsmax
                    call rbslprop(lmax,kl(ll)*r_sub_bot,phn0,phnp0,kl(ll)*Rs(ids),tmp,tnsp1)
                    Tnsp(ids,:)=kl(ll)*tnsp1(:)
                    if (present(Tns)) Tns(ids,:) = tmp(:)
                end do
            end if

            call rbslprop(lmax,kl(ll)*r_sub_bot,phn0,phnp0,kl(ll)*r_sub_top,tn,tnp)

            do i = 1,lmax
                tnp(i) = kl(ll)*tnp(i)/tn(i)
            end do
            do i = 1,lmax
                Tnr(:,i)  = Tnr(:,i)  / tn(i)
                Tnsp(:,i) = Tnsp(:,i) / tn(i)
                if (present(Tnrp)) Tnrp(:,i) = Tnrp(:,i) / tn(i)
                if (present(Tns))  Tns(:,i)  = Tns(:,i)  / tn(i)
            end do

            do i = 1,lmax
                phn0(i)  = cmplx(1.0d0,0.0d0)
                phnp0(i) = tnp(i)/kl(ll)
            end do
            r_sub_bot = r_sub_top

        end do ! isub

    end do

    !in the air
    do i = 1,lmax
        rn0(i) = cmplx(1.0d0,0.0d0)
        rnp0(i) = tnp(i)-cmplx(0.0d0,1.0d0)*omega*mu0*earth%tau
    end do

    ! Q- and C-responses from the air-side logarithmic derivative at the
    ! surface a=rl(1) (thin sheet already included in rnp0). With rn0=T=1 and
    ! s = a*T'/T:  Q_l = (l/(l+1)) (s-(l+1))/(s+l),  C_l = T/T' = a/s.
    ! (Equivalently Q_l = -(l/(l+1)) A2/A1 with A1, A2 airprop's external and
    ! internal coefficients -- see qResponse1d.)
    if (present(Qn) .or. present(Cn)) then
        do i = 1,lmax
            if (present(Qn)) Qn(i) = (dble(i)/dble(i+1)) * &
                (rl(1)*rnp0(i) - dble(i+1)*rn0(i)) / (rl(1)*rnp0(i) + dble(i)*rn0(i))
            if (present(Cn)) Cn(i) = rn0(i)/rnp0(i)
        end do
    end if

    !account for incidence and reflection at the surface
    !(replaces renormalization against outer boundary):

    !divide by the external (incident) potential tni
    sumup = .false.
    call airprop(lmax,rl(1),rn0,rnp0,rl(1),tni,tmp,sumup)
    do i = 1,lmax
        tn(i) = rn0(i)/tni(i)
    end do

    !now, divide the total potential derivative by the incident potential tni (here, tnp = tnip+tnrp)
    sumup = .true.
    call airprop(lmax,rl(1),rn0,rnp0,rl(1),tmp,tnp,sumup)
    do i = 1,lmax
        tnp(i)= tnp(i)/tni(i)
    end do

    !renormalize all but the air layers by the incident potential tni
    do i = 1,lmax
        Tnr(:,i)=Tnr(:,i)/tni(i)
        Tnsp(:,i)=Tnsp(:,i)/tni(i)
        if (present(Tnrp)) Tnrp(:,i) = Tnrp(:,i) / tni(i)
        if (present(Tns))  Tns(:,i)  = Tns(:,i)  / tni(i)
    end do

    !now use the renormalized tn & tnp to compute the potentials in the air layers
    call find_index(Rr,rl(1),rmax,idrmin,idrmax)
    !write(*,*) 'Layer 1 (Air): ',idrmin,idrmax
    if ((idrmin > 0) .and. (idrmax > 0)) then
        do idr=idrmin,idrmax
            sumup = .true.
            call airprop(lmax,rl(1),tn,tnp,Rr(idr),tnr1,tmp,sumup)
            Tnr(idr,:)=tnr1(:)
            if (present(Tnrp)) Tnrp(idr,:) = tmp(:)
            !write(*,*) 'air,idr,tnr1: ',1,idr,tnr1
        end do
    end if

    call find_index(Rs,rl(1),rmax,idsmin,idsmax)
    !write(*,*) 'Layer 1 (Air): ',idsmin,idsmax
    if ((idsmin > 0) .and. (idsmax > 0)) then
        do ids=idsmin,idsmax
            sumup = .true.
            call airprop(lmax,rl(1),tn,tnp,Rs(ids),tmp,tnsp1,sumup)
            Tnsp(ids,:)=tnsp1(:)
            if (present(Tns)) Tns(ids,:) = tmp(:)
            !write(*,*) 'air,ids,tnsp1: ',1,ids,tnsp1
        end do
    end if

    !-----------------------------------------------------------!
!    write(*,*) 'Tnr (',size(Tnr,1),'x',size(Tnr,2),'coeff ): '
!    do j = 1,Nrr
!        write(*,*) j, Tnr(j,:)
!    end do
!    write(*,*) 'Tnsp (',size(Tnsp,1),'x',size(Tnsp,2),'coeff ): '
!    do j = 1,Nrs
!        write(*,*) j, Tnsp(j,:)
!    end do
    !-----------------------------------------------------------!

    deallocate(tnr1,tnsp1,tn,tnp,tni,tmp,STAT=istat)
    deallocate(rn0,rnp0,phn0,phnp0,STAT=istat)
    deallocate(rl,kl,STAT=istat)

end subroutine

! ****************************************************************************
subroutine qResponse1d(earth,lmax,period,Qn,Cn)
! Q- and C-responses of the layered sphere for degrees l=1..lmax at one period.
!
! DEFINITION (standard geomagnetic Q-response; Schmucker 1985, Olsen 1999,
! Kuvshinov 2008). Above the conductor the magnetic field is H = -grad V,
!     V = a * sum_l [ eps_l (r/a)^l + iota_l (a/r)^(l+1) ] Y_l^m ,
! and Q_l = iota_l / eps_l (internal over external), independent of m and of
! the source coefficients. In this code H_r = l(l+1) T/r^2 Y and the air-layer
! toroidal potential is T_l = A1 (r/a)^(l+1) + A2 (r/a)^(-l) (airprop), so
! matching H_r term by term gives
!     Q_l = -(l/(l+1)) A2/A1 = (l/(l+1)) (s-(l+1))/(s+l),   s = a T'(a)/T(a).
! Limits: insulator s=l+1 -> Q_l=0; perfect conductor T(a)=0 -> Q_l=l/(l+1).
!
! The C-response follows from the standard relation
!     C_l = a (l - (l+1) Q_l) / (l (l+1) (1 + Q_l)),
! which, substituting Q_l(s), collapses exactly to C_l = a/s = T(a)/T'(a):
! the inductive scale length is the toroidal potential over its radial
! derivative at the surface. Units: metres.
!
! TIME CONVENTION: native e^{-i*omega*t}. Both Q_l and C_l are therefore the
! complex conjugates of the values tabulated in the e^{+i*omega*t} geomagnetic
! literature: here Im(C_l) > 0 and Im(Q_l) < 0, whereas the classical
! C = h - i*p (h,p > 0) has Im(C) < 0. Conjugate to compare.
!
! The surface radius a is the solver's own reference surface rl(1)=r0+1 m.
! The thin sheet earth%tau, if any, is included (Q, C seen from the air side).

    type (conf1d_t), intent(in)                     :: earth
    integer, intent(in)                             :: lmax
    real(8), intent(in)                             :: period
    complex(8), dimension(lmax), intent(out)        :: Qn
    complex(8), dimension(lmax), intent(out), optional :: Cn
    ! local: the radial solver needs at least one sample radius; one point in
    ! the air just above the surface is cheapest and its values are discarded
    real(8), dimension(1)          :: Rr,Rs
    complex(8), dimension(1,lmax)  :: Tnr,Tnsp
    complex(8), dimension(lmax)    :: Ctmp

    Rr(1) = earth%r0 + 2.0d0
    Rs(1) = earth%r0 + 2.0d0
    call sourcePotential(earth,lmax,period,Rr,Rs,Tnr,Tnsp,Qn=Qn,Cn=Ctmp)
    if (present(Cn)) Cn = Ctmp

end subroutine qResponse1d


subroutine sourceField1d(earth,lmax,coeff,period,grid,H,E)

	type (conf1d_t), intent(in)	        :: earth ! configuration structure
	integer, intent(in)		            :: lmax ! maximum sph. harm. degree
	complex(8), dimension(:), intent(in)   :: coeff ! vector of sph. harm. coeff.
	real(8), intent(in)                 :: period ! period in seconds
	type (grid_t), intent(in)           :: grid ! grid for the field mapping
	type (cvector), intent(inout)       :: H ! output magnetic field
	type (cvector), intent(inout), optional    :: E ! output electric field
	! local
	real(8), dimension(:), allocatable  :: Rr,Rs
    integer, dimension(lmax)                   :: Ns
    real(8), dimension(lmax+1,lmax+1)          :: P_lm
    complex(8), dimension(lmax,lmax+1)         :: Yp,Yt,Yr ! indices (l,m+1), m=0,..,lmax
	complex(8), dimension(:,:), allocatable    :: Tnr,Tnsp,Tnrp,Tns
    complex(8), dimension(:), allocatable      :: coefl
	real(8)				:: R0,dp,dt
    integer             :: idr,idrmin,idrmax,ids,idsmin,idsmax
    integer             :: Np,Nt,Nr,Nrr,Nrs,Nd
    integer             :: i,j,k,l,m,istat,ncoeff,icoeff
    integer             :: j1,j2
    real(8), parameter  :: pole_tol = 1.0d-8 ! radians; true global poles only, not regional-grid edges
    complex(8)          :: C
    real(8)             :: mu0,pi,omega
    complex(8)          :: iommu0
    character(80)       :: errMsg

    ! NOTE on reconstructing each field component from vsharm's m=0,1,...,lmax
    ! storage via the +m/-m conjugate-pairing scheme in the do-m loops below:
    ! Y_l^{-m} = (-1)^m * conjg(Y_l^{+m}) (standard, Condon-Shortley-phase
    ! identity -- verified against vsharm's own Y/Yt/Yp output by direct
    ! symbolic comparison for l<=3, all m). Each `C` below builds
    ! Y_l^{+m}*coefl(+m) + Y_l^{-m}*coefl(-m) directly from this identity and
    ! is added straight into the component, exactly like the m=0 (zonal) term
    ! just above it, which has no conjugate partner at all. No further
    ! conjugation of any kind is applied anywhere in this routine: once the
    ! (-1)^m identity is used correctly term-by-term, the reconstruction is
    ! already exact and complete -- an earlier version of this code applied an
    ! extra conjg() (first to the whole assembled component, later, briefly,
    ! to just the +m/-m paired sum) that turned out to be unnecessary
    ! left-over compensation for a since-fixed missing-(-1)^m bug, and caused
    ! the m=0 and +m/-m paths to treat the same (m-independent) radial
    ! potential Tnr/Tnsp inconsistently -- conjugated for paired terms,
    ! unconjugated for m=0 -- an internal inconsistency confirmed via
    ! testing/test_s1_vs_modem_1D.f90 (Mode2 vs Mode1 disagreeing on
    ! whether Zxy=-Zyx needs an extra conjugation). The code's native time
    ! convention is e^{-i*omega*t} throughout (see kl = sqrt(i*omega*mu0*sigma)
    ! in sourcePotential) and is unrelated to any of the above -- comparing
    ! against an e^{+i*omega*t}-convention solver needs its own, separate
    ! conjugation on one side or the other, not conflated with this note.
    !
    ! NOTE on the explicit sign of the three T(r)-valued components (H_r,
    ! E_theta, E_phi -- built from Tnr/Tns, the potential's VALUE) relative to
    ! the two T'(r)-valued components (H_theta, H_phi -- built from Tnsp/Tnrp,
    ! the potential's r-derivative): these three now carry the SAME explicit
    ! sign as Sun & Egbert (2012) eq (5)-(6) (module field1d_s2),
    ! confirmed via testing/test_s1_vs_s2_l1m0.f90 giving
    ! ratio=+1 for every component once this fix was applied. Before this fix
    ! (2026-07-26) these three had the OPPOSITE explicit sign from Sun & Egbert
    ! while H_theta/H_phi already agreed -- confirmed (via that same test) to
    ! be a pure formula-sign difference, NOT a difference in Tnr/Tnsp's own
    ! values (which were already identical between the two modules to begin
    ! with) -- i.e. this was a genuine, fixable discrepancy from the Kelbert
    ! (2006) lineage this file otherwise follows (best published reference:
    ! Sun, Kelbert & Egbert (2015), J. Geophys. Res. Solid Earth, 120(10),
    ! 6771-6796), not a documented, deliberate alternate convention worth
    ! preserving.

    !No computations are performed for l=0 (no magnetic monopoles) so zero coeff is never used
    ncoeff=0
    do l=0,lmax
      ncoeff = ncoeff + (2*l+1)
    end do
    if (size(coeff) .ne. ncoeff) then
        write(0,*) 'Error in sourceField1d: bad sph. harm. coeffs vector (size ',size(coeff),'); must be size ',ncoeff
    end if
    call reset_time(fwd1d_timer)

    !get grid dimensions (assumes a regular grid but this can be easily changed)
    Np = grid%nx
    Nt = grid%ny
    Nr = grid%nz

    !invert the order of r (now from bottom to top and in meters)
    !allocate(Rr(Nr),Rs(Nr+1), STAT=istat)
    !Rs(Nr+1) = 1.0e3 * grid%r(1)
    !do k = Nr,1,-1
    !    Rr(k) = Rs(k+1) - 1.0e3 * grid%dr(Nr-k+1)/2.
    !    Rs(k) = Rs(k+1) - 1.0e3 * grid%dr(Nr-k+1)
    !end do
    !the radius goes from top to bottom in meters
    R0 = earth%r0
    allocate(Rr(Nr),Rs(Nr+1), STAT=istat)
    Rs(1:Nr+1) = 1.0e3 * grid%r(1:Nr+1)
    Rr(1:Nr) = Rs(1:Nr) - 1.0e3 * grid%dr(1:Nr)/2.
    !write(*,*) 'Rr = ',size(Rr),Rr
    !write(*,*) 'Rs = ',size(Rs),Rs
    !write(*,*) 'th = ',size(grid%th),grid%th
    !write(*,*) 'ph = ',size(grid%ph),grid%ph
    !write(*,*) 'dt = ',size(grid%dt),grid%dt
    !write(*,*) 'dp = ',size(grid%dp),grid%dp

    !-----------------------------------------------------------!
    !compute source potentials
    Nrs=Nr + 1 ! radii for toroidal potentials
    Nrr=Nr  ! radii for poloidal potentials
    Nd=lmax ! total number of degrees in sph. harm. expansion

    allocate(Tnr(Nrr,Nd),Tnsp(Nrs,Nd),STAT=istat)

    if (H%gridType == FACE) then
        allocate(Tnrp(Nrr,Nd),Tns(Nrs,Nd),STAT=istat)
        call sourcePotential(earth,lmax,period,Rr,Rs,Tnr,Tnsp,Tnrp,Tns)
    else
        call sourcePotential(earth,lmax,period,Rr,Rs,Tnr,Tnsp)
    end if

    ! NaN in Tnr/Tnsp means Ricatti-Bessel overflow in a thick conducting layer at this period.
    ! sourcePotential will already have printed a per-layer WARNING above.
    if (any(Tnr /= Tnr) .or. any(Tnsp /= Tnsp)) then
        write(0,*) 'Warning: subdivide thick conducting layers in the Earth model to avoid overflow.'
        write(errMsg,'(a,f10.3,a)') ' sourceField1d: NaN in source potentials at T=', period, ' s'
        deallocate(Tnr, Tnsp, STAT=istat)
        if (H%gridType == FACE) deallocate(Tnrp, Tns, STAT=istat)
        deallocate(Rr, Rs, STAT=istat)
        call errStop(errMsg)
    end if

    write(*,*) node_info,'Done computing potentials: ',elapsed_time(fwd1d_timer),' secs'
    call reset_time(fwd1d_timer)

    mu0   = 1.256637e-6
    pi    = 3.14159265357898
    omega = 2*pi/period
    iommu0 = dcmplx(0.0d0,1.0d0) * omega * mu0

    !-----------------------------------------------------------!
    !compute field components
    call zero_cvector(H)
    if (present(E)) call zero_cvector(E)

    Yp(:,:) = cmplx(0.0d0,0.0d0)
    Yt(:,:) = cmplx(0.0d0,0.0d0)
    Yr(:,:) = cmplx(0.0d0,0.0d0)

    if (.not. legendre_allocated_at_nodes) then
        write(*,*) node_info,'Allocating Legendre polynomials at grid nodes'
        allocate(node_P_lm(Nt+1,lmax+1,lmax+1),STAT=istat)
        node_P_lm = 0.0d0
    else
        write(*,*) node_info,'Legendre polynomials pre-allocated at grid nodes'
    end if

    if (.not. legendre_allocated_at_edges) then
        write(*,*) node_info,'Allocating Legendre polynomials at grid edges'
        allocate(edge_P_lm(Nt+1,lmax+1,lmax+1),STAT=istat)
        edge_P_lm = 0.0d0
    else
        write(*,*) node_info,'Legendre polynomials pre-allocated at grid edges'
    end if

    if (H%gridType == EDGE) then

    ! EDGE H staggering: H on primary-grid edges, E on primary-grid faces
    !
    !   H%x (phi,   EDGE x): node_th × mid_ph  × Rs — Yp — Tnsp
    !   H%y (theta, EDGE y): mid_th  × node_ph × Rs — Yt — Tnsp
    !   H%z (r,     EDGE z): node_th × node_ph × Rr — Yr — Tnr
    !   E%y (theta, FACE y): node_th × mid_ph  × Rr — Yp — Tnr    (if present)
    !   E%x (phi,   FACE x): mid_th  × node_ph × Rr — Yt — Tnr    (if present)

    ! ph component of the field (H%x, H_phi): node theta. On edges,
    ! H%x is undefined at BOTH the North pole (j=1, theta=0) and the South
    ! pole (j=Nt+1, theta=pi) -- skip each endpoint ONLY if this grid
    ! actually reaches it. The below logic allows for global vs regional grids;
    ! it's good practice to define regional grids away from the poles - for
    ! polar regions, will need to rotate to fake pole (supported)
    j1 = 1
    j2 = Nt+1
    if (grid%th(1) < pole_tol) j1 = 2
    if (grid%th(Nt+1) > pi - pole_tol) j2 = Nt
    do j = j1,j2

        ! for efficiency, call this once for each theta and use in vsharm
        if (legendre_allocated_at_nodes) then
            P_lm = node_P_lm(j,:,:)
        else
            call legendre_norm(lmax,cos(grid%th(j)),P_lm)
            node_P_lm(j,:,:) = P_lm
        end if

        do i = 1,Np

            !Yp at longitudinal mid-edges
            call vsharm(lmax,cos(grid%th(j)),grid%ph(i)+grid%dp(i)/2,P_lm,Yr,Yt,Yp)

            !if (i<=2) then
            !    write(*,*) 'i,j,Yp=',i,j,Yp
            !end if

            do k = 1,Nrs

                !ignore l=0 (no magnetic monopoles)
                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)

                    !ordered m=0,1,-1,2,-2 etc (NOT like in Matlab)
                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    H%x(i,j,k) = H%x(i,j,k) + Yp(l,1)*coefl(1)*(Tnsp(k,l)*((R0**2)/Rs(k)))/(l*(l+1))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = (Yp(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yp(l,m+1))*coefl(2*m+1))/(l*(l+1))
                        H%x(i,j,k) = H%x(i,j,k) + C*(Tnsp(k,l)*((R0**2)/Rs(k)))
                    end do

                    icoeff = icoeff+2*l+1

                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th

    ! th component of the field
    do j = 1,Nt

        ! for efficiency, call this once for each theta and use in vsharm
        if (legendre_allocated_at_edges) then
            P_lm = edge_P_lm(j,:,:)
        else
            call legendre_norm(lmax,cos(grid%th(j)+grid%dt(j)/2),P_lm)
            edge_P_lm(j,:,:) = P_lm
        end if

        do i = 1,Np+1

            !Yt at latitudinal mid-edges
            call vsharm(lmax,cos(grid%th(j)+grid%dt(j)/2),grid%ph(i),P_lm,Yr,Yt)

            !if (i<=2) then
            !    write(*,*) 'i,j,Yt=',i,j,Yt
            !end if

            do k = 1,Nrs

                !ignore l=0 (no magnetic monopoles)
                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)

                    !ordered m=0,1,-1,2,-2 etc (NOT like in Matlab)
                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    H%y(i,j,k) = H%y(i,j,k) + Yt(l,1)*coefl(1)*(Tnsp(k,l)*((R0**2)/Rs(k)))/(l*(l+1))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = (Yt(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yt(l,m+1))*coefl(2*m+1))/(l*(l+1))
                        H%y(i,j,k) = H%y(i,j,k) + C*(Tnsp(k,l)*((R0**2)/Rs(k)))
                    end do

                    icoeff = icoeff+2*l+1

                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th

    ! vertical component of the field
    do j = 1,Nt+1

        ! for efficiency, call this once for each theta and use in vsharm
        ! by now, node_P_lm has been already computed for nodes 2:Nt
        ! but we recompute them here for the sake of code clarity
        if (legendre_allocated_at_nodes) then
            P_lm = node_P_lm(j,:,:)
        else
            call legendre_norm(lmax,cos(grid%th(j)),P_lm)
            node_P_lm(j,:,:) = P_lm
        end if

        do i = 1,Np+1

            !Yr at vertical mid-edges
            call vsharm(lmax,cos(grid%th(j)),grid%ph(i),P_lm,Yr)

            !if (i<=2) then
            !    write(*,*) 'i,j,Yr=',i,j,Yr
            !end if

            do k = 1,Nrr

                !ignore l=0 (no magnetic monopoles)
                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)

                    !ordered m=0,1,-1,2,-2 etc (NOT like in Matlab)
                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    H%z(i,j,k) = H%z(i,j,k) + Yr(l,1)*coefl(1)*(Tnr(k,l)*(R0**2/Rr(k)**2))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = (Yr(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yr(l,m+1))*coefl(2*m+1))
                        H%z(i,j,k) = H%z(i,j,k) + C*(Tnr(k,l)*(R0**2/Rr(k)**2))
                    end do

                    icoeff = icoeff+2*l+1

                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th

    legendre_allocated_at_nodes = .true.
    legendre_allocated_at_edges = .true.

    ! th component of the electric field (E%y, E_theta): node theta. When
    ! H%gridType==EDGE (so E%gridType==FACE), E%y is undefined at BOTH the
    ! North pole and the South pole -- j1/j2 computed above for H%x, same
    ! node-theta range, skip each endpoint only if this grid actually
    ! reaches it. The below logic allows for global vs regional grids;
    ! it's good practice to define regional grids away from the poles - for
    ! polar regions, will need to rotate to fake pole (supported)
    if (present(E)) then
    do j = j1,j2

        P_lm = node_P_lm(j,:,:)

        do i = 1,Np

            call vsharm(lmax,cos(grid%th(j)),grid%ph(i)+grid%dp(i)/2,P_lm,Yr,Yt,Yp)

            do k = 1,Nrr

                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)

                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    E%y(i,j,k) = E%y(i,j,k) + Yp(l,1)*coefl(1)*(iommu0*Tnr(k,l)*(R0**2/Rr(k)))/(l*(l+1))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = (Yp(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yp(l,m+1))*coefl(2*m+1))/(l*(l+1))
                        E%y(i,j,k) = E%y(i,j,k) + C*(iommu0*Tnr(k,l)*(R0**2/Rr(k)))
                    end do

                    icoeff = icoeff+2*l+1

                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th
    end if ! present(E)

    ! ph component of the electric field: E_phi = -i*omega*mu0 * Tnr/r/l(l+1) * Yt
    ! mid-edge theta (j=1..Nt) loops North to South pole;
    ! node phi (i=1..Np+1); k loops over cell-center radii Rr
    ! FIX (2026-07-26): loop previously stopped at i=Np, leaving E%x(Np+1,:,:)
    ! at its zero_cvector default -- harmless for a GLOBAL grid (that slot is
    ! a true 360deg wraparound duplicate of i=1, dropped by downstream
    ! plotting anyway) but a genuine missing boundary value for a REGIONAL
    ! grid (found via a real E_phi-plots-as-zero-at-the-last-column report on
    ! a primary_grid='H' run over USA.0.25x0.25.grd).
    if (present(E)) then
    do j = 1,Nt

        P_lm = edge_P_lm(j,:,:)

        do i = 1,Np+1

            call vsharm(lmax,cos(grid%th(j)+grid%dt(j)/2),grid%ph(i),P_lm,Yr,Yt)

            do k = 1,Nrr

                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)

                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    E%x(i,j,k) = E%x(i,j,k) - Yt(l,1)*coefl(1)*(iommu0*Tnr(k,l)*(R0**2/Rr(k)))/(l*(l+1))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = -(Yt(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yt(l,m+1))*coefl(2*m+1))/(l*(l+1))
                        E%x(i,j,k) = E%x(i,j,k) + C*(iommu0*Tnr(k,l)*(R0**2/Rr(k)))
                    end do

                    icoeff = icoeff+2*l+1

                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th
    end if ! present(E)

    else if (H%gridType == FACE) then

    ! FACE H staggering: H on primary-grid faces, E on primary-grid edges
    ! Angular positions and VSH mirror the EDGE staggering with x<->y swapped:
    !
    !   H%y (theta, FACE y): node_th × mid_ph  × Rr — Yt — Tnrp
    !   H%x (phi,   FACE x): mid_th  × node_ph × Rr — Yp — Tnrp
    !   H%z (r,     FACE z): mid_th  × mid_ph  × Rs — Yr — Tns
    !   E%x (phi,   EDGE x): node_th × mid_ph  × Rs — Yt — Tns   (if present)
    !   E%y (theta, EDGE y): mid_th  × node_ph × Rs — Yp — Tns   (if present)

    ! Node-theta components below (H%y on FACE, E%x on EDGE) are undefined
    ! at BOTH the North pole (j=1, theta=0) and the South pole (j=Nt+1,
    ! theta=pi) -- skip each endpoint ONLY if this grid actually reaches it.
    ! The below logic allows for global vs regional grids;
    ! it's good practice to define regional grids away from the poles - for
    ! polar regions, will need to rotate to fake pole (supported)
    j1 = 1
    j2 = Nt+1
    if (grid%th(1) < pole_tol) j1 = 2
    if (grid%th(Nt+1) > pi - pole_tol) j2 = Nt

    ! H%y — theta component: node theta (skip poles), mid phi, cell-centre r
    do j = j1,j2

        if (legendre_allocated_at_nodes) then
            P_lm = node_P_lm(j,:,:)
        else
            call legendre_norm(lmax,cos(grid%th(j)),P_lm)
            node_P_lm(j,:,:) = P_lm
        end if

        do i = 1,Np

            call vsharm(lmax,cos(grid%th(j)),grid%ph(i)+grid%dp(i)/2,P_lm,Yr,Yt)

            do k = 1,Nrr

                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)
                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    H%y(i,j,k) = H%y(i,j,k) + Yt(l,1)*coefl(1)*(Tnrp(k,l)*((R0**2)/Rr(k)))/(l*(l+1))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = (Yt(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yt(l,m+1))*coefl(2*m+1))/(l*(l+1))
                        H%y(i,j,k) = H%y(i,j,k) + C*(Tnrp(k,l)*((R0**2)/Rr(k)))
                    end do

                    icoeff = icoeff+2*l+1
                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th

    ! H%x — phi component: mid theta, node phi, cell-centre r
    do j = 1,Nt

        if (legendre_allocated_at_edges) then
            P_lm = edge_P_lm(j,:,:)
        else
            call legendre_norm(lmax,cos(grid%th(j)+grid%dt(j)/2),P_lm)
            edge_P_lm(j,:,:) = P_lm
        end if

        do i = 1,Np+1

            call vsharm(lmax,cos(grid%th(j)+grid%dt(j)/2),grid%ph(i),P_lm,Yr,Yt,Yp)

            do k = 1,Nrr

                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)
                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    H%x(i,j,k) = H%x(i,j,k) + Yp(l,1)*coefl(1)*(Tnrp(k,l)*((R0**2)/Rr(k)))/(l*(l+1))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = (Yp(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yp(l,m+1))*coefl(2*m+1))/(l*(l+1))
                        H%x(i,j,k) = H%x(i,j,k) + C*(Tnrp(k,l)*((R0**2)/Rr(k)))
                    end do

                    icoeff = icoeff+2*l+1
                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th

    ! H%z — radial component: mid theta, mid phi, face r
    do j = 1,Nt

        if (legendre_allocated_at_edges) then
            P_lm = edge_P_lm(j,:,:)
        else
            call legendre_norm(lmax,cos(grid%th(j)+grid%dt(j)/2),P_lm)
            edge_P_lm(j,:,:) = P_lm
        end if

        do i = 1,Np

            call vsharm(lmax,cos(grid%th(j)+grid%dt(j)/2),grid%ph(i)+grid%dp(i)/2,P_lm,Yr)

            do k = 1,Nrs

                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)
                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    H%z(i,j,k) = H%z(i,j,k) + Yr(l,1)*coefl(1)*(Tns(k,l)*(R0**2/Rs(k)**2))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = (Yr(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yr(l,m+1))*coefl(2*m+1))
                        H%z(i,j,k) = H%z(i,j,k) + C*(Tns(k,l)*(R0**2/Rs(k)**2))
                    end do

                    icoeff = icoeff+2*l+1
                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th

    legendre_allocated_at_nodes = .true.
    legendre_allocated_at_edges = .true.

    ! E%x — phi component: E_phi = -i*omega*mu0 * Tns/Rs/l(l+1) * Yt
    ! node theta (skip poles only if this grid reaches them -- j1/j2
    ! computed above, same node-theta range as H%y)
    ! The below logic allows for global vs regional grids;
    ! it's good practice to define regional grids away from the poles - for
    ! polar regions, will need to rotate to fake pole (supported)
    if (present(E)) then
    do j = j1,j2

        P_lm = node_P_lm(j,:,:)

        do i = 1,Np

            call vsharm(lmax,cos(grid%th(j)),grid%ph(i)+grid%dp(i)/2,P_lm,Yr,Yt)

            do k = 1,Nrs

                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)
                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    E%x(i,j,k) = E%x(i,j,k) - Yt(l,1)*coefl(1)*(iommu0*Tns(k,l)*(R0**2/Rs(k)))/(l*(l+1))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = -(Yt(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yt(l,m+1))*coefl(2*m+1))/(l*(l+1))
                        E%x(i,j,k) = E%x(i,j,k) + C*(iommu0*Tns(k,l)*(R0**2/Rs(k)))
                    end do

                    icoeff = icoeff+2*l+1
                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th
    end if ! present(E)

    ! E%y — theta component: E_theta = +i*omega*mu0 * Tns/Rs/l(l+1) * Yp
    ! mid theta, node phi, face r
    if (present(E)) then
    do j = 1,Nt

        P_lm = edge_P_lm(j,:,:)

        do i = 1,Np+1

            call vsharm(lmax,cos(grid%th(j)+grid%dt(j)/2),grid%ph(i),P_lm,Yr,Yt,Yp)

            do k = 1,Nrs

                icoeff = 1

                do l = 1,lmax

                    allocate(coefl(2*l+1), STAT=istat)
                    coefl = coeff(icoeff+1:icoeff+2*l+1)

                    !m=0: no conjugate partner, added directly
                    E%y(i,j,k) = E%y(i,j,k) + Yp(l,1)*coefl(1)*(iommu0*Tns(k,l)*(R0**2/Rs(k)))/(l*(l+1))

                    !+-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                    do m = 1,l
                        C = (Yp(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yp(l,m+1))*coefl(2*m+1))/(l*(l+1))
                        E%y(i,j,k) = E%y(i,j,k) + C*(iommu0*Tns(k,l)*(R0**2/Rs(k)))
                    end do

                    icoeff = icoeff+2*l+1
                    deallocate(coefl, STAT=istat)

                end do ! degrees

            end do ! r
        end do ! ph
    end do ! th
    end if ! present(E)

    else
        write(0,*) 'Error in sourceField1d: unknown H%gridType: ', trim(H%gridType)
    end if ! H%gridType

    write(*,*) node_info,'Done mapping to grid: ',elapsed_time(fwd1d_timer),' secs'

    deallocate(Tnr,Tnsp,STAT=istat)
    if (H%gridType == FACE) deallocate(Tnrp,Tns,STAT=istat)
    deallocate(Rr,Rs,STAT=istat)

end subroutine

!**********************************************************************
! surfaceField1d (S1): evaluate the full EM field at the Earth's SURFACE
! (r = earth%r0 = R_earth) at the LATERAL CELL CENTRES of the grid
! (theta = grid%th(j)+grid%dt(j)/2, phi = grid%ph(i)+grid%dp(i)/2),
! for validation and plotting.
!
! Unlike sourceField1d (which fills the full 3D staggered cvectors, with
! different components living at different lateral/radial positions),
! this returns all six field components CO-LOCATED at one common set of
! surface points. Same physics/formulas as sourceField1d's EDGE branch,
! specialized to the single radius r=R0 (so the radial factors R0^2/r^2,
! R0^2/r all collapse), in the solver's native e^{-i*omega*t} convention.
!
! Hsurf, Esurf are dimensioned (grid%nx, grid%ny, 3) = (Np, Nt, 3);
! component index 1 = radial (r), 2 = colatitude (theta), 3 = longitude
! (phi). E_r is identically zero (toroidal field). The caller passes the
! same (already convention-rescaled) coeff block it passes to
! sourceField1d, and applies any time-conjugation / modem normalization
! itself, so the surface output matches the volume output's convention.
subroutine surfaceField1d(earth,lmax,coeff,period,grid,Hsurf,Esurf)

    type (conf1d_t), intent(in)                 :: earth
    integer, intent(in)                         :: lmax
    complex(8), dimension(:), intent(in)        :: coeff
    real(8), intent(in)                         :: period
    type (grid_t), intent(in)                   :: grid
    complex(8), dimension(:,:,:), intent(out)   :: Hsurf, Esurf ! (Np,Nt,3)
    ! local
    real(8), dimension(1)                       :: Rr, Rs
    complex(8), dimension(1,lmax)               :: Tnr, Tnsp
    real(8), dimension(lmax+1,lmax+1)           :: P_lm
    complex(8), dimension(lmax,lmax+1)          :: Yp, Yt, Yr
    complex(8), dimension(:), allocatable       :: coefl
    real(8)     :: R0, th_mid, ph_mid, mu0, pi, omega
    complex(8)  :: iommu0, C
    integer     :: Np, Nt, i, j, l, m, icoeff, istat

    Np = grid%nx
    Nt = grid%ny
    R0 = earth%r0

    mu0    = 1.256637e-6
    pi     = 3.14159265357898
    omega  = 2*pi/period
    iommu0 = dcmplx(0.0d0,1.0d0) * omega * mu0

    ! source potentials at the single surface radius r = R_earth
    Rr(1) = R0
    Rs(1) = R0
    call sourcePotential(earth,lmax,period,Rr,Rs,Tnr,Tnsp)

    if (any(Tnr /= Tnr) .or. any(Tnsp /= Tnsp)) then
        call errStop('surfaceField1d: NaN in source potentials at the surface')
    end if

    Hsurf = dcmplx(0.0d0,0.0d0)
    Esurf = dcmplx(0.0d0,0.0d0)

    do j = 1,Nt
        th_mid = grid%th(j) + grid%dt(j)/2
        call legendre_norm(lmax,cos(th_mid),P_lm)
        do i = 1,Np
            ph_mid = grid%ph(i) + grid%dp(i)/2
            call vsharm(lmax,cos(th_mid),ph_mid,P_lm,Yr,Yt,Yp)

            icoeff = 1
            do l = 1,lmax
                allocate(coefl(2*l+1), STAT=istat)
                coefl = coeff(icoeff+1:icoeff+2*l+1) ! m=0,1,-1,2,-2,...

                ! m=0 (no conjugate partner), added directly -- at r=R0 the
                ! radial factors R0^2/Rr^2 (Hr) and R0^2/Rs, R0^2/Rr (tangential)
                ! reduce to 1 and R0 respectively.
                Hsurf(i,j,1) = Hsurf(i,j,1) + Yr(l,1)*coefl(1)*Tnr(1,l)
                Hsurf(i,j,2) = Hsurf(i,j,2) + Yt(l,1)*coefl(1)*Tnsp(1,l)*R0/(l*(l+1))
                Hsurf(i,j,3) = Hsurf(i,j,3) + Yp(l,1)*coefl(1)*Tnsp(1,l)*R0/(l*(l+1))
                Esurf(i,j,2) = Esurf(i,j,2) + Yp(l,1)*coefl(1)*iommu0*Tnr(1,l)*R0/(l*(l+1))
                Esurf(i,j,3) = Esurf(i,j,3) - Yt(l,1)*coefl(1)*iommu0*Tnr(1,l)*R0/(l*(l+1))

                ! +-m pairs, via Y_l^{-m}=(-1)^m*conjg(Y_l^{+m})
                do m = 1,l
                    ! Hr: no 1/(l(l+1)) factor (matches H%z above)
                    C = Yr(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yr(l,m+1))*coefl(2*m+1)
                    Hsurf(i,j,1) = Hsurf(i,j,1) + C*Tnr(1,l)
                    ! Htheta
                    C = (Yt(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yt(l,m+1))*coefl(2*m+1))/(l*(l+1))
                    Hsurf(i,j,2) = Hsurf(i,j,2) + C*Tnsp(1,l)*R0
                    ! Hphi
                    C = (Yp(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yp(l,m+1))*coefl(2*m+1))/(l*(l+1))
                    Hsurf(i,j,3) = Hsurf(i,j,3) + C*Tnsp(1,l)*R0
                    ! Etheta
                    C = (Yp(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yp(l,m+1))*coefl(2*m+1))/(l*(l+1))
                    Esurf(i,j,2) = Esurf(i,j,2) + C*iommu0*Tnr(1,l)*R0
                    ! Ephi (note the leading minus, matching E%x)
                    C = -(Yt(l,m+1)*coefl(2*m) + (-1)**m*conjg(Yt(l,m+1))*coefl(2*m+1))/(l*(l+1))
                    Esurf(i,j,3) = Esurf(i,j,3) + C*iommu0*Tnr(1,l)*R0
                end do

                icoeff = icoeff + 2*l+1
                deallocate(coefl, STAT=istat)
            end do ! degrees
        end do ! phi
    end do ! theta

end subroutine surfaceField1d

end module field1d
