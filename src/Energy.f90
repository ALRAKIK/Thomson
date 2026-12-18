! ---------------------------------------------------------------------------------- !
!  Coulomb energy, force, Hessian and Hessian-vector products of N electrons on a      !
!  D-dimensional Clifford torus, with the general Clifford distance of order K         !
!  (module gcd_distance):                                                              !
!                                                                                      !
!     E = sum_{i<j} q_i q_j S_ij^(-1/2) , S_ij = sum_d f_d(x_i,d - x_j,d), f_d = D_K^2  !
!     charges q_i: optional last column of the geometry (default -1, electrons)        !
!                                                                                      !
!  K = 1 reproduces the original expressions (f = (2-2cos(a u))/a^2).                  !
!  Layout as before: X(N,D), index i + (d-1) N ; "der"/F is the force -dE/dx.          !
!                                                                                      !
!  Speed-ups (results unchanged):                                                      !
!   * cos/sin(m a x/2) are tabulated once per electron (O(N K D) trig calls);          !
!     a pair then needs only multiply-adds:                                            !
!        sin(m a u/2) = s_i c_j - c_i s_j ,  cos(m a u/2) = c_i c_j + s_i s_j          !
!   * pair loops are parallel with OpenMP (array reductions or row ownership)          !
!   * hessian_vec gives H v without building the dense DN x DN Hessian                 !
! ---------------------------------------------------------------------------------- !
module thomson_energy

  use gcd_distance
  implicit none

  private
  public :: energy , diff , energy_force , hessian , hessian_vec , madelung_print , trig_tables , pair_axis
  public :: qch , set_charges , all_same_charge , site_potential , nearest_distance
  public :: qp , use_quad , site_potential_q , gcd_mean_inverse_q

  ! ---- ! quadruple precision where the compiler has it (gfortran: real(16)), else double ! ---- !
  integer, parameter :: qp = max(selected_real_kind(33, 4931), selected_real_kind(15, 307))
  logical            :: use_quad = .true.

  double precision, allocatable :: qch(:)        ! charge of every site (default -1)

contains

  subroutine set_charges(N, q)
    integer         , intent(in) :: N
    double precision, intent(in) :: q(N)
    if (allocated(qch)) deallocate(qch)
    allocate(qch(N))
    qch = q
  end subroutine

  logical function all_same_charge()
    all_same_charge = .true.
    if (allocated(qch)) all_same_charge = all(abs(qch - qch(1)) < 1.d-12)
  end function

  ! ---- ! tables ch(m,k,i) = cos(m a_k x_ik / 2) , sh(m,k,i) = sin(m a_k x_ik / 2) ! ---- !
  subroutine trig_tables(N, D, X, L, K, ch, sh, a)
    integer         , intent(in)  :: N , D , K
    double precision, intent(in)  :: X(N,D) , L(3)
    double precision, intent(out) :: ch(K,D,N) , sh(K,D,N) , a(3)
    integer                       :: i , k2 , m
    double precision              :: t
    a = 0.d0
    do k2 = 1, D
      a(k2) = 2.d0*gcd_pi/L(k2)
    end do
    !$omp parallel do private(i,k2,m,t) schedule(static)
    do i = 1, N
      do k2 = 1, D
        do m = 1, K
          t = 0.5d0*dble(m)*a(k2)*X(i,k2)
          ch(m,k2,i) = cos(t)
          sh(m,k2,i) = sin(t)
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine

  ! ---- ! one pair, one axis: f = D_K^2(u), fp = f', fpp = f'' with u = x_i - x_j ! ---- !
  pure subroutine pair_axis(K, ci, si, cj, sj, a, f, fp, fpp)
    integer         , intent(in)  :: K
    double precision, intent(in)  :: ci(K) , si(K) , cj(K) , sj(K) , a
    double precision, intent(out) :: f , fp , fpp
    integer                       :: m
    double precision              :: s , c , s2
    f = 0.d0 ; fp = 0.d0 ; fpp = 0.d0
    do m = 1, K
      s   = si(m)*cj(m) - ci(m)*sj(m)        ! sin(m a u/2)
      c   = ci(m)*cj(m) + si(m)*sj(m)        ! cos(m a u/2)
      s2  = s*s
      f   = f   + gcd_c(m)*s2
      fp  = fp  + dble(m)*gcd_c(m)*2.d0*s*c
      fpp = fpp + dble(m*m)*gcd_c(m)*(1.d0 - 2.d0*s2)
    end do
    f  = 2.d0*f/(a*a)
    fp = fp/a
  end subroutine

  ! ---- ! energy and force in one pass ! ---- !
  subroutine energy_force(N, D, X, Lx, Ly, Lz, E, F)
    integer         , intent(in)  :: N , D
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz
    double precision, intent(out) :: E , F(N,D)
    double precision, allocatable :: ch(:,:,:) , sh(:,:,:)
    double precision              :: Lb(3) , a(3) , S , r , g , fk(3) , fpk(3) , fpp , q2
    integer                       :: K , i , j , k2
    if (.not. allocated(gcd_c)) call gcd_set_order(1)
    call default_charges(N)
    K = gcd_order
    Lb = (/ Lx , Ly , Lz /)
    allocate(ch(K,D,N), sh(K,D,N))
    call trig_tables(N, D, X, Lb, K, ch, sh, a)
    E = 0.d0 ; F = 0.d0
    !$omp parallel do private(i,j,k2,S,r,g,fk,fpk,fpp,q2) reduction(+:E,F) schedule(dynamic,8)
    do i = 1, N-1
      do j = i+1, N
        S = 0.d0
        do k2 = 1, D
          call pair_axis(K, ch(:,k2,i), sh(:,k2,i), ch(:,k2,j), sh(:,k2,j), a(k2), fk(k2), fpk(k2), fpp)
          S = S + fk(k2)
        end do
        r = 1.d0/sqrt(S)
        q2 = qch(i)*qch(j)
        E = E + q2*r
        do k2 = 1, D
          g = 0.5d0*q2*r*r*r*fpk(k2)       ! force on i along k  ( = - dE/dx_i,k )
          F(i,k2) = F(i,k2) + g
          F(j,k2) = F(j,k2) - g
        end do
      end do
    end do
    !$omp end parallel do
    deallocate(ch, sh)
  end subroutine

  ! ---- ! Y(:,:,v) = H V(:,:,v) for nv vectors, without building H ! ---- !
  subroutine hessian_vec(N, D, X, Lx, Ly, Lz, nv, V, Y)
    integer         , intent(in)  :: N , D , nv
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz , V(N,D,nv)
    double precision, intent(out) :: Y(N,D,nv)
    double precision, allocatable :: ch(:,:,:) , sh(:,:,:)
    double precision              :: Lb(3) , a(3) , S , r , r3 , r5 , fk(3) , fpk(3) , fppk(3) , h(3,3) , dv(3) , t
    integer                       :: K , i , j , k2 , l , iv
    if (.not. allocated(gcd_c)) call gcd_set_order(1)
    call default_charges(N)
    K = gcd_order
    Lb = (/ Lx , Ly , Lz /)
    allocate(ch(K,D,N), sh(K,D,N))
    call trig_tables(N, D, X, Lb, K, ch, sh, a)
    Y = 0.d0
    !$omp parallel do private(i,j,k2,l,iv,S,r,r3,r5,fk,fpk,fppk,h,dv,t) reduction(+:Y) schedule(dynamic,8)
    do i = 1, N-1
      do j = i+1, N
        S = 0.d0
        do k2 = 1, D
          call pair_axis(K, ch(:,k2,i), sh(:,k2,i), ch(:,k2,j), sh(:,k2,j), a(k2), fk(k2), fpk(k2), fppk(k2))
          S = S + fk(k2)
        end do
        r = qch(i)*qch(j)/sqrt(S) ; r3 = r/S ; r5 = r3/S          ! q_i q_j S^(-1/2,-3/2,-5/2)
        do k2 = 1, D
          do l = 1, D
            h(k2,l) = 0.75d0*r5*fpk(k2)*fpk(l)
          end do
          h(k2,k2) = h(k2,k2) - 0.5d0*r3*fppk(k2)
        end do
        do iv = 1, nv
          do l = 1, D
            dv(l) = V(i,l,iv) - V(j,l,iv)
          end do
          do k2 = 1, D
            t = 0.d0
            do l = 1, D
              t = t + h(k2,l)*dv(l)
            end do
            Y(i,k2,iv) = Y(i,k2,iv) + t
            Y(j,k2,iv) = Y(j,k2,iv) - t
          end do
        end do
      end do
    end do
    !$omp end parallel do
    deallocate(ch, sh)
  end subroutine

  ! ---- ! energy only (kept for compatibility) ! ---- !
  subroutine energy(N, D, X, Lx, Ly, Lz, E)
    integer         , intent(in)  :: N , D
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz
    double precision, intent(out) :: E
    double precision, allocatable :: F(:,:)
    allocate(F(N,D))
    call energy_force(N, D, X, Lx, Ly, Lz, E, F)
    deallocate(F)
  end subroutine

  ! ---- ! force only, old layout der(D*N,1) (kept for compatibility) ! ---- !
  subroutine diff(N, D, X, Lx, Ly, Lz, der)
    integer         , intent(in)  :: N , D
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz
    double precision, intent(out) :: der(D*N,1)
    double precision              :: E
    double precision, allocatable :: F(:,:)
    allocate(F(N,D))
    call energy_force(N, D, X, Lx, Ly, Lz, E, F)
    der(:,1) = reshape(F, (/ D*N /))
    deallocate(F)
  end subroutine

  ! ---- ! dense Hessian (DN x DN); each thread owns the columns of its electrons ! ---- !
  subroutine hessian(N, D, X, Lx, Ly, Lz, H)
    integer         , intent(in)  :: N , D
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz
    double precision, intent(out) :: H(D*N,D*N)
    double precision, allocatable :: ch(:,:,:) , sh(:,:,:)
    double precision              :: Lb(3) , a(3) , S , r , r3 , r5 , fk(3) , fpk(3) , fppk(3) , hkl
    integer                       :: K , i , j , k2 , l , ik
    if (.not. allocated(gcd_c)) call gcd_set_order(1)
    call default_charges(N)
    K = gcd_order
    Lb = (/ Lx , Ly , Lz /)
    allocate(ch(K,D,N), sh(K,D,N))
    call trig_tables(N, D, X, Lb, K, ch, sh, a)
    !$omp parallel do private(i,j,k2,l,ik,S,r,r3,r5,fk,fpk,fppk,hkl) schedule(dynamic,4)
    do i = 1, N
      do k2 = 1, D
        H(:, i+(k2-1)*N) = 0.d0
      end do
      do j = 1, N
        if (j == i) cycle
        S = 0.d0
        do k2 = 1, D
          call pair_axis(K, ch(:,k2,i), sh(:,k2,i), ch(:,k2,j), sh(:,k2,j), a(k2), fk(k2), fpk(k2), fppk(k2))
          S = S + fk(k2)
        end do
        r = qch(i)*qch(j)/sqrt(S) ; r3 = r/S ; r5 = r3/S
        do k2 = 1, D
          ik = i+(k2-1)*N
          do l = 1, D
            hkl = 0.75d0*r5*fpk(k2)*fpk(l)
            if (k2 == l) hkl = hkl - 0.5d0*r3*fppk(k2)
            H(i+(l-1)*N, ik) = H(i+(l-1)*N, ik) + hkl
            H(j+(l-1)*N, ik) = - hkl
          end do
        end do
      end do
    end do
    !$omp end parallel do
    deallocate(ch, sh)
  end subroutine

  subroutine madelung_print(N,D,E,Lx,Ly,Lz,io)
  ! ---- ! energy per particle with a uniform neutralizing background:            ! ---- !
  ! ---- !   E_b = ( E - Q^2 <1/D_K>/2 ) / N ,  Q = total charge                  ! ---- !
  ! ---- ! (jellium: E/N - N <1/D_K>/2) and, if all charges are equal, (E_b/N) r_s ! ---- !
  ! ---- ! A neutral system needs no background: nothing more is printed.          ! ---- !
  integer               , intent(in)         :: N , D , io
  double precision      , intent(in)         :: E , Lx , Ly , Lz
  double precision                           :: vbar , Eb , rs , vol , Q

  call default_charges(N)
  Q = sum(qch)
  write(io,'(a)') "____________________________________________________________________________________________"
  write(io,'(a)') ""
  write(io,'(a,i4)') "General Clifford distance, order K = " , gcd_order
  write(io,'(a,f24.16)') "Energy per electron (no background)          = " , E/N
  if (abs(Q) < 1.d-10) then
    write(io,'(a)') "neutral system: no background energy"
    write(io,'(a)') ""
    return
  end if
  if (D == 1) then
    write(io,'(a)') "1D: the background energy diverges (logarithmically); no Madelung energy printed"
    return
  end if
  vbar = gcd_mean_inverse(D, Lx, Ly, Lz)
  Eb   = (E - 0.5d0*Q*Q*vbar)/N
  write(io,'(a,f24.16)') "<1/D_K> over the torus                       = " , vbar
  write(io,'(a,f24.16)') "Energy per electron with uniform background  = " , Eb
  if (all_same_charge()) then
    if (D == 2) then
      vol = Lx*Ly/N ; rs = sqrt(vol/gcd_pi)
    else
      vol = Lx*Ly*Lz/N ; rs = (3.d0*vol/(4.d0*gcd_pi))**(1.d0/3.d0)
    end if
    write(io,'(a,f24.16)') "Wigner-Seitz radius r_s                      = " , rs
    write(io,'(a,f24.16)') "Madelung coefficient  (E/N) * r_s            = " , Eb*rs
  end if
  write(io,'(a)') ""
  end subroutine

  subroutine default_charges(N)
    integer, intent(in) :: N
    if (.not. allocated(qch)) then
      allocate(qch(N))
      qch = -1.d0
    end if
  end subroutine

  ! ---- ! phi(s) = sum_{j /= site(s)} q_j / D_K(x_site - x_j) for a list of sites ! ---- !
  subroutine site_potential(N, D, X, Lx, Ly, Lz, ns, sites, phi)
    ! ---- ! compensated (Neumaier) summation: each thread keeps a sum and a correction ! ---- !
    !$ use omp_lib
    integer         , intent(in)  :: N , D , ns , sites(ns)
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz
    double precision, intent(out) :: phi(ns)
    double precision, allocatable :: ch(:,:,:) , sh(:,:,:) , ps(:) , pc(:)
    double precision              :: Lb(3) , a(3) , S , fk , fpk , fpp , sm , cm , term , tt
    integer                       :: K , is , i , j , k2 , nth , t
    if (.not. allocated(gcd_c)) call gcd_set_order(1)
    call default_charges(N)
    K  = gcd_order
    Lb = (/ Lx , Ly , Lz /)
    nth = 1
    !$ nth = omp_get_max_threads()
    allocate(ch(K,D,N), sh(K,D,N), ps(0:nth-1), pc(0:nth-1))
    call trig_tables(N, D, X, Lb, K, ch, sh, a)
    do is = 1, ns
      i = sites(is)
      ps = 0.d0 ; pc = 0.d0
      !$omp parallel private(t,j,k2,S,fk,fpk,fpp,sm,cm,term,tt)
      t = 0
      !$ t = omp_get_thread_num()
      sm = 0.d0 ; cm = 0.d0
      !$omp do schedule(static)
      do j = 1, N
        if (j == i) cycle
        S = 0.d0
        do k2 = 1, D
          call pair_axis(K, ch(:,k2,i), sh(:,k2,i), ch(:,k2,j), sh(:,k2,j), a(k2), fk, fpk, fpp)
          S = S + fk
        end do
        term = qch(j)/sqrt(S)
        tt = sm + term
        if (abs(sm) >= abs(term)) then
          cm = cm + ((sm - tt) + term)
        else
          cm = cm + ((term - tt) + sm)
        end if
        sm = tt
      end do
      !$omp end do
      ps(t) = sm ; pc(t) = cm
      !$omp end parallel
      sm = 0.d0 ; cm = sum(pc)
      do t = 0, nth-1
        tt = sm + ps(t)
        if (abs(sm) >= abs(ps(t))) then
          cm = cm + ((sm - tt) + ps(t))
        else
          cm = cm + ((ps(t) - tt) + sm)
        end if
        sm = tt
      end do
      phi(is) = sm + cm
    end do
    deallocate(ch, sh, ps, pc)
  end subroutine

  ! ---- ! the same sum entirely in quadruple precision (positions, box, coefficients, sums) ! ---- !
  subroutine site_potential_q(N, D, Xq, Lq, ns, sites, phiq)
    !$ use omp_lib
    integer         , intent(in)  :: N , D , ns , sites(ns)
    real(qp)        , intent(in)  :: Xq(N,D) , Lq(3)
    real(qp)        , intent(out) :: phiq(ns)
    real(qp)        , allocatable :: c(:) , ps(:)
    real(qp)                      :: piq , pr , S , f , t1 , c1 , s1 , cmh , smh , tmp , sm
    integer                       :: K , is , i , j , k2 , m , jj , nth , t
    call default_charges(N)
    K   = gcd_order
    piq = 4.0_qp*atan(1.0_qp)
    allocate(c(K))
    do m = 1, K                           ! c_m = 4 (-1)^(m+1)/m^2 prod_{j<=m} (K-j+1)/(K+j)
      pr = 1.0_qp
      do jj = 1, m
        pr = pr*real(K-jj+1, qp)/real(K+jj, qp)
      end do
      c(m) = 4.0_qp*real((-1)**(m+1), qp)/real(m*m, qp)*pr
    end do
    nth = 1
    !$ nth = omp_get_max_threads()
    allocate(ps(0:nth-1))
    do is = 1, ns
      i = sites(is)
      ps = 0.0_qp
      !$omp parallel private(t,j,k2,m,S,f,t1,c1,s1,cmh,smh,tmp,sm)
      t = 0
      !$ t = omp_get_thread_num()
      sm = 0.0_qp
      !$omp do schedule(static)
      do j = 1, N
        if (j == i) cycle
        S = 0.0_qp
        do k2 = 1, D
          t1  = piq*(Xq(j,k2) - Xq(i,k2))/Lq(k2)          ! = a u / 2 ,  a = 2 pi / L
          c1  = cos(t1) ; s1 = sin(t1)
          cmh = c1 ; smh = s1 ; f = c(1)*s1*s1
          do m = 2, K                                     ! sin, cos of m t1 by rotation
            tmp = cmh*c1 - smh*s1
            smh = smh*c1 + cmh*s1
            cmh = tmp
            f   = f + c(m)*smh*smh
          end do
          S = S + 2.0_qp*f*(Lq(k2)/(2.0_qp*piq))**2
        end do
        sm = sm + real(qch(j), qp)/sqrt(S)
      end do
      !$omp end do
      ps(t) = sm
      !$omp end parallel
      phiq(is) = sum(ps)
    end do
    deallocate(c, ps)
  end subroutine

  ! ---- ! nearest-neighbour distance (ordinary Euclidean, minimum image) from a list of sites ! ---- !
  double precision function nearest_distance(N, D, X, Lx, Ly, Lz, ns, sites) result(r0)
    integer         , intent(in)  :: N , D , ns , sites(ns)
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz
    double precision              :: Lb(3) , dx , d2 , dmin
    integer                       :: is , i , j , k2
    Lb = (/ Lx , Ly , Lz /)
    dmin = huge(1.d0)
    do is = 1, ns
      i = sites(is)
      !$omp parallel do private(j,k2,dx,d2) reduction(min:dmin) schedule(static)
      do j = 1, N
        if (j == i) cycle
        d2 = 0.d0
        do k2 = 1, D
          dx = X(i,k2) - X(j,k2)
          dx = dx - Lb(k2)*anint(dx/Lb(k2))
          d2 = d2 + dx*dx
        end do
        dmin = min(dmin, d2)
      end do
      !$omp end parallel do
    end do
    r0 = sqrt(dmin)
  end function

  ! ---- ! <1/D_K> over the torus in quad: Gauss-Legendre after a Duffy transform      ! ---- !
  ! ---- ! (as gcd_mean_inverse). D_K^2 is a sum over axes, and on each face the axis  ! ---- !
  ! ---- ! values depend on (t) or (t,x) only: they are tabulated, O(ng^2) trig calls. ! ---- !
  function gcd_mean_inverse_q(D, Lq, ng) result(vbar)
    integer , intent(in)  :: D , ng
    real(qp), intent(in)  :: Lq(3)
    real(qp)              :: vbar
    real(qp), allocatable :: x(:) , w(:) , c(:) , f1(:) , f2(:,:) , f3(:,:)
    real(qp)              :: piq , pr , tot , t , wt , fsum , part
    integer               :: K , m , jj , face , d1 , d2 , d3 , i , j , kk
    K   = gcd_order
    piq = 4.0_qp*atan(1.0_qp)
    allocate(c(K), x(ng), w(ng), f1(ng), f2(ng,ng), f3(ng,ng))
    do m = 1, K
      pr = 1.0_qp
      do jj = 1, m
        pr = pr*real(K-jj+1, qp)/real(K+jj, qp)
      end do
      c(m) = 4.0_qp*real((-1)**(m+1), qp)/real(m*m, qp)*pr
    end do
    call gauleg_q(ng, x, w)
    tot = 0.0_qp
    if (D == 2 .or. D == 3) then
      do face = 1, D
        if (D == 2) then
          d1 = face ; d2 = 3 - face ; d3 = 0
        else
          d1 = face ; d2 = mod(face,3)+1 ; d3 = mod(face+1,3)+1
        end if
        do i = 1, ng
          t = 0.5_qp*(x(i)+1.0_qp)
          f1(i) = axis_q(0.5_qp*t*Lq(d1), Lq(d1))
          do j = 1, ng
            f2(j,i) = axis_q(0.5_qp*t*x(j)*Lq(d2), Lq(d2))
            if (D == 3) f3(j,i) = axis_q(0.5_qp*t*x(j)*Lq(d3), Lq(d3))
          end do
        end do
        part = 0.0_qp
        !$omp parallel do private(i,j,kk,t,wt,fsum) reduction(+:part) schedule(static)
        do i = 1, ng
          t = 0.5_qp*(x(i)+1.0_qp) ; wt = 0.5_qp*w(i)
          do j = 1, ng
            if (D == 2) then
              part = part + 2.0_qp*wt*w(j)*0.25_qp*t*Lq(1)*Lq(2)/sqrt(f1(i) + f2(j,i))
            else
              fsum = 0.0_qp
              do kk = 1, ng
                fsum = fsum + w(kk)/sqrt(f1(i) + f2(j,i) + f3(kk,i))
              end do
              part = part + 2.0_qp*wt*w(j)*0.125_qp*t*t*Lq(1)*Lq(2)*Lq(3)*fsum
            end if
          end do
        end do
        !$omp end parallel do
        tot = tot + part
      end do
      if (D == 2) then
        vbar = tot/(Lq(1)*Lq(2))
      else
        vbar = tot/(Lq(1)*Lq(2)*Lq(3))
      end if
    else
      vbar = huge(1.0_qp)
    end if
    deallocate(c, x, w, f1, f2, f3)
  contains
    real(qp) function axis_q(u, L)              ! D_K^2(u) along one axis, in quad
      real(qp), intent(in) :: u , L
      real(qp)             :: t1 , c1 , s1 , cmh , smh , tmp , f
      integer              :: mm
      t1  = piq*u/L
      c1  = cos(t1) ; s1 = sin(t1)
      cmh = c1 ; smh = s1 ; f = c(1)*s1*s1
      do mm = 2, K
        tmp = cmh*c1 - smh*s1
        smh = smh*c1 + cmh*s1
        cmh = tmp
        f   = f + c(mm)*smh*smh
      end do
      axis_q = 2.0_qp*f*(L/(2.0_qp*piq))**2
    end function
  end function

  subroutine gauleg_q(n, x, w)
    integer , intent(in)  :: n
    real(qp), intent(out) :: x(n) , w(n)
    integer               :: i , j , it
    real(qp)              :: z , z1 , p1 , p2 , p3 , pp , piq
    piq = 4.0_qp*atan(1.0_qp)
    do i = 1, (n+1)/2
      z = cos(piq*(real(i,qp)-0.25_qp)/(real(n,qp)+0.5_qp))
      do it = 1, 100
        p1 = 1.0_qp ; p2 = 0.0_qp
        do j = 1, n
          p3 = p2 ; p2 = p1
          p1 = ((2.0_qp*j-1.0_qp)*z*p2 - (j-1.0_qp)*p3)/j
        end do
        pp = n*(z*p1 - p2)/(z*z - 1.0_qp)
        z1 = z ; z = z1 - p1/pp
        if (abs(z-z1) < 1.0e-32_qp) exit
      end do
      x(i) = -z ; x(n+1-i) = z
      w(i) = 2.0_qp/((1.0_qp - z*z)*pp*pp) ; w(n+1-i) = w(i)
    end do
  end subroutine

end module thomson_energy
