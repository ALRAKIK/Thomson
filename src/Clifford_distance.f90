! ---------------------------------------------------------------------------------- !
!  General Clifford distance (GCD) of order K along one periodic axis of length L:     !
!                                                                                      !
!     D_K^2(u) = (2/a^2) sum_{m=1}^{K} c_m sin^2(m a u/2) ,   a = 2 pi / L             !
!     c_m = 4 (-1)^(m+1) / m^2  *  prod_{j=1}^{m} (K-j+1)/(K+j)                        !
!                                                                                      !
!  K = 1 is the chord distance of the Clifford torus (the original Thomson code).      !
!  D_K^2 = u^2 + O(u^(2K+2)); D_1 <= D_2 <= ... <= |u|.                               !
!  Keyword in the input file:   order  K      (default 1)                              !
! ---------------------------------------------------------------------------------- !
module gcd_distance

  implicit none

  integer                       :: gcd_order = 1
  double precision, allocatable :: gcd_c(:)
  double precision, parameter   :: gcd_pi = acos(-1.0d0)

contains

  subroutine gcd_set_order(K)
    integer, intent(in) :: K
    integer             :: m , j
    double precision    :: p
    gcd_order = K
    if (allocated(gcd_c)) deallocate(gcd_c)
    allocate(gcd_c(K))
    do m = 1, K
      p = 1.d0
      do j = 1, m
        p = p * dble(K-j+1) / dble(K+j)
      end do
      gcd_c(m) = 4.d0 * dble((-1)**(m+1)) / dble(m*m) * p
    end do
  end subroutine

  subroutine gcd_read_order(arg)
    ! ---- ! looks for a line "order K" in the input file ; default K = 1 ! ---- !
    character(len=*), intent(in) :: arg
    character(len=20)            :: key
    integer                      :: K , ios
    K = 1
    open (21, file = arg, status = 'old')
    do
      read (21, *, iostat = ios) key
      if (ios /= 0) exit
      if (trim(key) == "order") then
        backspace (21)
        read (21, *, iostat = ios) key , K
        if (ios /= 0 .or. K < 1) K = 1
        exit
      end if
    end do
    close (21)
    call gcd_set_order(K)
  end subroutine

  subroutine gcd_axis(u, L, f, fp, fpp)
    ! ---- ! f = D_K^2 along the axis, fp = df/du, fpp = d2f/du2 ! ---- !
    double precision, intent(in)  :: u , L
    double precision, intent(out) :: f , fp , fpp
    double precision              :: a , s , cm2 , sm , cmh , smh , c1 , s1 , t
    integer                       :: m
    if (.not. allocated(gcd_c)) call gcd_set_order(1)
    a   = 2.d0*gcd_pi/L
    f   = 0.d0 ; fp = 0.d0 ; fpp = 0.d0
    ! ---- ! sin(m a u/2), cos(m a u/2) by rotation, re-seeded every 32 steps ! ---- !
    c1  = cos(0.5d0*a*u) ; s1 = sin(0.5d0*a*u)
    cmh = 1.d0 ; smh = 0.d0
    do m = 1, gcd_order
      if (mod(m, 32) == 1) then
        cmh = cos(0.5d0*dble(m)*a*u) ; smh = sin(0.5d0*dble(m)*a*u)
      else
        t   = cmh*c1 - smh*s1
        smh = smh*c1 + cmh*s1
        cmh = t
      end if
      s   = smh*smh                      ! sin^2(m a u/2)
      sm  = 2.d0*smh*cmh                 ! sin(m a u)
      cm2 = 1.d0 - 2.d0*s                ! cos(m a u)
      f   = f   + gcd_c(m)*s
      fp  = fp  + dble(m)*gcd_c(m)*sm
      fpp = fpp + dble(m*m)*gcd_c(m)*cm2
    end do
    f  = 2.d0*f/(a*a)
    fp = fp/a
  end subroutine

  double precision function gcd_mean_inverse(D, Lx, Ly, Lz) result(vbar)
    ! ---- ! < 1/D_K > over the torus, by Gauss-Legendre after a Duffy transform ! ---- !
    ! ---- ! (pyramids/triangles with apex at the origin remove the 1/r singularity) ! ---- !
    integer, intent(in)          :: D
    double precision, intent(in) :: Lx , Ly , Lz
    integer, parameter           :: ng = 96
    double precision             :: x(ng) , w(ng) , L(3) , p(3) , S , f , fp , fpp , t , wt , Jac , tot
    integer                      :: i , j , k , face , d1 , d2 , d3
    call gauleg(ng, x, w)
    L = (/ Lx , Ly , Lz /)
    tot = 0.d0
    if (D == 2) then
      do face = 1, 2                       ! face normal to axis "face" ; factor 2 for +/- faces
        d1 = face ; d2 = 3 - face
        do i = 1, ng
          t = 0.5d0*(x(i)+1.d0) ; wt = 0.5d0*w(i)
          do j = 1, ng
            p(d1) = 0.5d0*t*L(d1) ; p(d2) = 0.5d0*t*x(j)*L(d2)
            S = 0.d0
            do k = 1, 2
              call gcd_axis(p(k), L(k), f, fp, fpp) ; S = S + f
            end do
            Jac = 0.25d0*t*L(1)*L(2)
            tot = tot + 2.d0*wt*w(j)*Jac/sqrt(S)
          end do
        end do
      end do
      vbar = tot/(Lx*Ly)
    else if (D == 3) then
      do face = 1, 3
        d1 = face ; d2 = mod(face,3)+1 ; d3 = mod(face+1,3)+1
        !$omp parallel do private(i,j,k,t,wt,p,S,f,fp,fpp,Jac) reduction(+:tot) schedule(static)
        do i = 1, ng
          t = 0.5d0*(x(i)+1.d0) ; wt = 0.5d0*w(i)
          do j = 1, ng
            do k = 1, ng
              p(d1) = 0.5d0*t*L(d1) ; p(d2) = 0.5d0*t*x(j)*L(d2) ; p(d3) = 0.5d0*t*x(k)*L(d3)
              S = 0.d0
              call gcd_axis(p(1), L(1), f, fp, fpp) ; S = S + f
              call gcd_axis(p(2), L(2), f, fp, fpp) ; S = S + f
              call gcd_axis(p(3), L(3), f, fp, fpp) ; S = S + f
              Jac = 0.125d0*t*t*L(1)*L(2)*L(3)
              tot = tot + 2.d0*wt*w(j)*w(k)*Jac/sqrt(S)
            end do
          end do
        end do
        !$omp end parallel do
      end do
      vbar = tot/(Lx*Ly*Lz)
    else
      vbar = huge(1.d0)                    ! diverges in 1D (log); no background energy there
    end if
  end function

  subroutine gauleg(n, x, w)
    integer, intent(in)           :: n
    double precision, intent(out) :: x(n) , w(n)
    integer                       :: i , j , it
    double precision              :: z , z1 , p1 , p2 , p3 , pp
    do i = 1, (n+1)/2
      z = cos(gcd_pi*(dble(i)-0.25d0)/(dble(n)+0.5d0))
      do it = 1, 100
        p1 = 1.d0 ; p2 = 0.d0
        do j = 1, n
          p3 = p2 ; p2 = p1
          p1 = ((2.d0*j-1.d0)*z*p2 - (j-1.d0)*p3)/j
        end do
        pp = n*(z*p1 - p2)/(z*z - 1.d0)
        z1 = z ; z = z1 - p1/pp
        if (abs(z-z1) < 1.d-15) exit
      end do
      x(i) = -z ; x(n+1-i) = z
      w(i) = 2.d0/((1.d0-z*z)*pp*pp) ; w(n+1-i) = w(i)
    end do
  end subroutine

end module gcd_distance
