! ---------------------------------------------------------------------------------- !
!  Translation symmetry of the electron configuration on the torus.                    !
!  Keyword in the input file:   symmetry                                               !
!                                                                                      !
!  sym_detect finds the group T of translations that map the configuration onto        !
!  itself (|T| = nT) and the m = N/nT inequivalent sites (orbits).  Then:              !
!                                                                                      !
!   * energy  E = (nT/2) sum_a sum_{j /= rep(a)} 1/D(x_rep(a) - x_j)      O(m N)       !
!   * force on rep(a) = force on every site of its orbit                   O(m N)       !
!   * optimisation inside the symmetric subspace (only the m sites move)               !
!   * Hessian spectrum by Bloch's theorem: for every character k of T                  !
!        D_ab(k) = sum_u Phi_ab(u) exp(2 pi i k.p(u)/M) ,  (m D) x (m D) Hermitian      !
!     with the translations on a grid of M1 x M2 x M3 points.  The k-grid holds every   !
!     character of T exactly Kg/nT times, so the sorted list of all eigenvalues,       !
!     taking one value in Kg/nT, is the spectrum of the full DN x DN Hessian.          !
! ---------------------------------------------------------------------------------- !
module thomson_symmetry

  use gcd_distance
  use thomson_energy , only : trig_tables , pair_axis , qch
  implicit none

  logical                       :: sym_on = .false.
  integer                       :: nT = 1 , msym = 0 , Mg(3) = 1
  integer         , allocatable :: orb(:) , tix(:) , rep(:) , pg(:,:)
  double precision, allocatable :: tr(:,:)                  ! (3,nT) fractional translations
  double precision, parameter   :: stol = 1.d-6             ! tolerance on fractional coordinates

  integer                       :: G , nd
  integer         , allocatable :: head(:) , nxt(:)
  double precision, allocatable :: yf(:,:)                  ! (D,N) fractional positions in [0,1)

contains

  logical function sym_keyword(arg)
    character(len=*), intent(in) :: arg
    character(len=20)            :: key
    integer                      :: ios
    sym_keyword = .false.
    open (22, file = arg, status = 'old')
    do
      read (22, *, iostat = ios) key
      if (ios /= 0) exit
      if (trim(key) == "symmetry") then
        sym_keyword = .true.
        exit
      end if
    end do
    close (22)
  end function

  ! ---------------------------------------------------------------- !
  !  point lookup on a bucket grid (periodic, fractional coordinates) !
  ! ---------------------------------------------------------------- !
  integer function bucket_of(ib)
    integer, intent(in) :: ib(3)
    integer             :: d
    bucket_of = 0
    do d = nd, 1, -1
      bucket_of = bucket_of*G + modulo(ib(d), G)
    end do
    bucket_of = bucket_of + 1
  end function

  subroutine build_buckets(N)
    integer, intent(in) :: N
    integer             :: i , d , ib(3) , b
    G = max(1, int(dble(N)**(1.d0/dble(nd))))
    if (allocated(head)) deallocate(head, nxt)
    allocate(head(G**nd), nxt(N))
    head = 0
    do i = N, 1, -1
      ib = 0
      do d = 1, nd
        ib(d) = floor(yf(d,i)*G)
      end do
      b = bucket_of(ib)
      nxt(i) = head(b) ; head(b) = i
    end do
  end subroutine

  integer function find_point(y, qreq)
    ! ---- ! index of the site of charge qreq at fractional position y (mod 1), 0 if none ! ---- !
    double precision, intent(in) :: y(:) , qreq
    integer                      :: ib(3) , o(3) , d , i , o1 , o2 , o3 , hi(3)
    double precision             :: dy
    logical                      :: same
    find_point = 0
    ib = 0 ; hi = 0
    do d = 1, nd
      ib(d) = floor(y(d)*G) ; hi(d) = 1
    end do
    do o1 = -hi(1), hi(1)
      do o2 = -hi(2), hi(2)
        do o3 = -hi(3), hi(3)
          o = (/ o1 , o2 , o3 /)
          i = head(bucket_of(ib+o))
          do while (i /= 0)
            same = .true.
            do d = 1, nd
              dy = yf(d,i) - y(d)
              dy = dy - anint(dy)
              if (abs(dy) > stol) then
                same = .false.
                exit
              end if
            end do
            if (same .and. abs(qch(i) - qreq) < 1.d-12) then
              find_point = i
              return
            end if
            i = nxt(i)
          end do
        end do
      end do
    end do
  end function

  ! ---------------------------------------------------------------- !
  !  translation group, orbits, k-grid                                !
  ! ---------------------------------------------------------------- !
  subroutine sym_detect(N, D, X, Lx, Ly, Lz, io)
    integer         , intent(in) :: N , D , io
    double precision, intent(in) :: X(N,D) , Lx , Ly , Lz
    double precision             :: L(3) , t(3) , y(3)
    integer         , allocatable:: tlist(:) , prev(:) , cur(:)
    logical         , allocatable:: inT(:) , rej(:)
    logical                      :: ok
    integer                      :: i , j , k , q , id , np , M , Mmax

    nd = D
    L  = (/ Lx , Ly , Lz /)
    if (allocated(yf)) deallocate(yf)
    allocate(yf(D,N))
    do i = 1, N
      do id = 1, D
        yf(id,i) = X(i,id)/L(id)
        yf(id,i) = yf(id,i) - floor(yf(id,i))
      end do
    end do
    call build_buckets(N)

    allocate(tlist(N), prev(N), cur(N), inT(N), rej(N))
    inT = .false. ; rej = .false.
    nT = 1 ; tlist(1) = 1 ; inT(1) = .true.
    t = 0.d0 ; y = 0.d0

    do j = 2, N
      if (inT(j) .or. rej(j)) cycle
      t(1:D) = yf(:,j) - yf(:,1)
      ok = .true.
      do i = 1, N
        y(1:D) = yf(:,i) + t(1:D)
        if (find_point(y(1:D), qch(i)) == 0) then
          ok = .false.
          exit
        end if
      end do
      if (ok) then
        ! ---- ! T <- T + <t> : add the cosets T + t , T + 2t , ... ! ---- !
        np = nT ; prev(1:np) = tlist(1:nT)
        do
          do i = 1, np
            y(1:D) = yf(:,prev(i)) + t(1:D)
            cur(i) = find_point(y(1:D), qch(prev(i)))
          end do
          if (inT(cur(1))) exit
          do i = 1, np
            nT = nT + 1 ; tlist(nT) = cur(i) ; inT(cur(i)) = .true.
          end do
          prev(1:np) = cur(1:np)
        end do
      else
        ! ---- ! the whole coset t + T fails as well ! ---- !
        do k = 1, nT
          y(1:D) = yf(:,j) + yf(:,tlist(k)) - yf(:,1)
          q = find_point(y(1:D), qch(j))
          if (q /= 0) rej(q) = .true.
        end do
      end if
    end do

    if (allocated(tr)) deallocate(tr, orb, tix, rep, pg)
    allocate(tr(3,nT), orb(N), tix(N), rep(N/nT+1), pg(3,nT))
    tr = 0.d0
    do k = 1, nT
      do id = 1, D
        tr(id,k) = yf(id,tlist(k)) - yf(id,1)
        tr(id,k) = tr(id,k) - floor(tr(id,k))
        if (tr(id,k) > 1.d0 - stol) tr(id,k) = 0.d0
      end do
    end do

    ! ---- ! orbits ! ---- !
    orb = 0 ; msym = 0
    do i = 1, N
      if (orb(i) /= 0) cycle
      msym = msym + 1 ; rep(msym) = i
      do k = 1, nT
        y(1:D) = yf(:,i) + tr(1:D,k)
        q = find_point(y(1:D), qch(i))
        orb(q) = msym ; tix(q) = k
      end do
    end do

    ! ---- ! grid of the translations: tr(id,:) = p/M_d ! ---- !
    Mg = 1 ; pg = 0
    Mmax = 4*N
    do id = 1, D
      Mg(id) = 0
      do M = 1, Mmax
        if (all(abs(tr(id,:)*M - anint(tr(id,:)*M)) < 1.d-5)) then
          Mg(id) = M
          exit
        end if
      end do
      if (Mg(id) > 0) pg(id,:) = modulo(nint(tr(id,:)*Mg(id)), Mg(id))
    end do

    sym_on = (nT > 1)
    deallocate(tlist, prev, cur, inT, rej)

    write(io,'(a)') "____________________________________________________________________________________________"
    write(io,'(a)') ""
    if (sym_on) then
      write(io,'(a,i8)')      "Translation symmetry : number of translations |T| = " , nT
      write(io,'(a,i8)')      "                       inequivalent sites      m  = " , msym
      write(io,'(a,3i6)')     "                       translation grid M1 M2 M3  = " , Mg
    else
      write(io,'(a)') "symmetry: no translation symmetry found, the calculation runs without it"
    end if
    write(io,'(a)') ""
  end subroutine

  ! ---- ! full geometry from the inequivalent sites ! ---- !
  subroutine sym_expand(N, D, Xr, X, Lx, Ly, Lz)
    integer         , intent(in)  :: N , D
    double precision, intent(in)  :: Xr(msym,D) , Lx , Ly , Lz
    double precision, intent(out) :: X(N,D)
    double precision              :: L(3)
    integer                       :: j , id
    L = (/ Lx , Ly , Lz /)
    do id = 1, D
      do j = 1, N
        X(j,id) = Xr(orb(j),id) + tr(id,tix(j))*L(id)
      end do
    end do
  end subroutine

  subroutine sym_gather(N, D, X, Xr)
    integer         , intent(in)  :: N , D
    double precision, intent(in)  :: X(N,D)
    double precision, intent(out) :: Xr(msym,D)
    integer                       :: a
    do a = 1, msym
      Xr(a,:) = X(rep(a),:)
    end do
  end subroutine

  ! ---------------------------------------------------------------- !
  !  E, force on the inequivalent sites, and H v for symmetric v     !
  ! ---------------------------------------------------------------- !
  subroutine sym_eval(N, D, X, Lx, Ly, Lz, nv, Vr, E, Fr, Yr)
    integer         , intent(in)  :: N , D , nv
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz , Vr(msym,D,max(nv,1))
    double precision, intent(out) :: E , Fr(msym,D) , Yr(msym,D,max(nv,1))
    double precision, allocatable :: ch(:,:,:) , sh(:,:,:)
    double precision              :: Lb(3) , a3(3) , S , r , r3 , r5 , fk(3) , fpk(3) , fppk(3) , h(3,3) , dv(3) , t
    integer                       :: K , idx , a , b , i , j , k2 , l , iv

    K  = gcd_order
    Lb = (/ Lx , Ly , Lz /)
    allocate(ch(K,D,N), sh(K,D,N))
    call trig_tables(N, D, X, Lb, K, ch, sh, a3)
    E = 0.d0 ; Fr = 0.d0 ; Yr = 0.d0
    !$omp parallel do private(idx,a,b,i,j,k2,l,iv,S,r,r3,r5,fk,fpk,fppk,h,dv,t) &
    !$omp reduction(+:E,Fr,Yr) schedule(static)
    do idx = 1, msym*N
      a = (idx-1)/N + 1
      j = idx - (a-1)*N
      i = rep(a)
      if (j == i) cycle
      S = 0.d0
      do k2 = 1, D
        call pair_axis(K, ch(:,k2,i), sh(:,k2,i), ch(:,k2,j), sh(:,k2,j), a3(k2), fk(k2), fpk(k2), fppk(k2))
        S = S + fk(k2)
      end do
      r = qch(i)*qch(j)/sqrt(S) ; r3 = r/S                    ! q_i q_j S^(-1/2) , S^(-3/2)
      E = E + r
      do k2 = 1, D
        Fr(a,k2) = Fr(a,k2) + 0.5d0*r3*fpk(k2)
      end do
      if (nv > 0) then
        r5 = r3/S
        do k2 = 1, D
          do l = 1, D
            h(k2,l) = 0.75d0*r5*fpk(k2)*fpk(l)
          end do
          h(k2,k2) = h(k2,k2) - 0.5d0*r3*fppk(k2)
        end do
        b = orb(j)
        do iv = 1, nv
          do l = 1, D
            dv(l) = Vr(a,l,iv) - Vr(b,l,iv)
          end do
          do k2 = 1, D
            t = 0.d0
            do l = 1, D
              t = t + h(k2,l)*dv(l)
            end do
            Yr(a,k2,iv) = Yr(a,k2,iv) + t
          end do
        end do
      end if
    end do
    !$omp end parallel do
    E = 0.5d0*dble(nT)*E
    deallocate(ch, sh)
  end subroutine

  ! ---------------------------------------------------------------- !
  !  spectrum of the full Hessian by Bloch's theorem                  !
  ! ---------------------------------------------------------------- !
  subroutine sym_spectrum(N, D, X, Lx, Ly, Lz, io, done)
    integer         , intent(in)  :: N , D , io
    double precision, intent(in)  :: X(N,D) , Lx , Ly , Lz
    logical         , intent(out) :: done
    double precision, allocatable :: ch(:,:,:) , sh(:,:,:) , Phi(:,:,:,:,:) , ev(:,:) , all_e(:) , e(:) , rwork(:)
    complex(kind(1.d0)), allocatable :: Gc(:,:,:,:) , W(:,:) , line(:) , Dk(:,:) , work(:)
    double precision              :: Lb(3) , a3(3) , S , r , r3 , r5 , fk(3) , fpk(3) , fppk(3) , h(3,3) , dg(3,3)
    integer                       :: K , a , b , i , j , k2 , l , u , nc , c , Kg , mult , nb , kk , i1 , i2 , i3 , ax
    integer                       :: Md , lwork , info , nneg
    double precision, parameter   :: tpi = 2.d0*acos(-1.d0)

    done = .false.
    if (any(Mg(1:D) == 0)) return
    Kg = product(Mg(1:D))
    if (mod(Kg, nT) /= 0 .or. Kg > 64*N) return
    mult = Kg/nT
    nb    = msym*D
    K    = gcd_order
    Lb   = (/ Lx , Ly , Lz /)

    ! ---- ! Phi_ab(u) = H[(a,0),(b,u)] , D x D blocks ! ---- !
    allocate(ch(K,D,N), sh(K,D,N), Phi(D,D,msym,msym,nT))
    call trig_tables(N, D, X, Lb, K, ch, sh, a3)
    Phi = 0.d0
    do a = 1, msym
      i  = rep(a)
      dg = 0.d0
      !$omp parallel do private(j,b,u,k2,l,S,r,r3,r5,fk,fpk,fppk,h) reduction(+:dg) schedule(static)
      do j = 1, N
        if (j == i) cycle
        S = 0.d0
        do k2 = 1, D
          call pair_axis(K, ch(:,k2,i), sh(:,k2,i), ch(:,k2,j), sh(:,k2,j), a3(k2), fk(k2), fpk(k2), fppk(k2))
          S = S + fk(k2)
        end do
        r = qch(i)*qch(j)/sqrt(S) ; r3 = r/S ; r5 = r3/S
        do k2 = 1, D
          do l = 1, D
            h(k2,l) = 0.75d0*r5*fpk(k2)*fpk(l)
          end do
          h(k2,k2) = h(k2,k2) - 0.5d0*r3*fppk(k2)
        end do
        b = orb(j) ; u = tix(j)
        Phi(1:D,1:D,a,b,u) = - h(1:D,1:D)
        dg(1:D,1:D) = dg(1:D,1:D) + h(1:D,1:D)
      end do
      !$omp end parallel do
      Phi(1:D,1:D,a,a,1) = Phi(1:D,1:D,a,a,1) + dg(1:D,1:D)    ! translation 1 is the identity
    end do
    deallocate(ch, sh)

    ! ---- ! on the M1 x M2 x M3 grid, then a separable discrete Fourier transform ! ---- !
    nc = D*D*msym*msym
    allocate(Gc(Mg(1),Mg(2),Mg(3),nc))
    Gc = (0.d0, 0.d0)
    do u = 1, nT
      do b = 1, msym
        do a = 1, msym
          do l = 1, D
            do k2 = 1, D
              c = k2 + D*(l-1) + D*D*(a-1) + D*D*msym*(b-1)
              Gc(pg(1,u)+1, pg(2,u)+1, pg(3,u)+1, c) = Phi(k2,l,a,b,u)
            end do
          end do
        end do
      end do
    end do
    deallocate(Phi)

    do ax = 1, D
      Md = Mg(ax)
      if (Md == 1) cycle
      allocate(W(Md,Md))
      do kk = 0, Md-1
        do i = 0, Md-1
          W(kk+1,i+1) = exp(cmplx(0.d0, tpi*dble(mod(kk*i, Md))/dble(Md), kind(1.d0)))
        end do
      end do
      !$omp parallel private(line,c,i1,i2,i3)
      allocate(line(Md))
      !$omp do collapse(2) schedule(static)
      do c = 1, nc
        do i3 = 1, merge(Mg(3), 1, ax /= 3)
          select case (ax)
          case (1)
            do i2 = 1, Mg(2)
              line = matmul(W, Gc(:,i2,i3,c)) ; Gc(:,i2,i3,c) = line
            end do
          case (2)
            do i1 = 1, Mg(1)
              line = matmul(W, Gc(i1,:,i3,c)) ; Gc(i1,:,i3,c) = line
            end do
          case (3)
            do i1 = 1, Mg(1)
              do i2 = 1, Mg(2)
                line = matmul(W, Gc(i1,i2,:,c)) ; Gc(i1,i2,:,c) = line
              end do
            end do
          end select
        end do
      end do
      !$omp end do
      deallocate(line)
      !$omp end parallel
      deallocate(W)
    end do

    ! ---- ! eigenvalues of D(k) for every k of the grid ! ---- !
    allocate(ev(nb,Kg))
    lwork = max(1, 2*nb-1)
    !$omp parallel private(Dk,work,rwork,e,kk,i1,i2,i3,a,b,k2,l,c,info)
    allocate(Dk(nb,nb), work(lwork), rwork(max(1,3*nb-2)), e(nb))
    !$omp do schedule(static)
    do kk = 1, Kg
      i1 = mod(kk-1, Mg(1)) + 1
      i2 = mod((kk-1)/Mg(1), Mg(2)) + 1
      i3 = (kk-1)/(Mg(1)*Mg(2)) + 1
      do b = 1, msym
        do a = 1, msym
          do l = 1, D
            do k2 = 1, D
              c = k2 + D*(l-1) + D*D*(a-1) + D*D*msym*(b-1)
              Dk((a-1)*D+k2, (b-1)*D+l) = Gc(i1,i2,i3,c)
            end do
          end do
        end do
      end do
      call zheev('N', 'U', nb, Dk, nb, e, work, lwork, rwork, info)
      ev(:,kk) = e
    end do
    !$omp end do
    deallocate(Dk, work, rwork, e)
    !$omp end parallel
    deallocate(Gc)

    ! ---- ! every character appears mult times: keep one value in mult ! ---- !
    allocate(all_e(nb*Kg))
    all_e = reshape(ev, (/ nb*Kg /))
    deallocate(ev)
    call heapsort(nb*Kg, all_e)
    allocate(e(N*D))
    do i = 1, N*D
      e(i) = all_e(i*mult)
      if (abs(e(i)) < 1e-10) e(i) = 0.d0
    end do
    deallocate(all_e)

    nneg = count(e < -1.d-8)
    write(io,'(a)') "____________________________________________________________________________________________"
    write(io,'(a)') ""
    write(io,'(a)') "            The EigenValues of the hessian"
    write(io,'(a)')
    do i = 1, N*D
      write (io,'(f20.12)') e(i)
    end do
    write(io,'(a)') "____________________________________________________________________________________________"
    write(io,'(a)') ""
    write(io,'(a,i8,a,i6,a)') "(from the translation symmetry: ", Kg, " k-points, blocks of ", nb, " x nb)"
    write(io,'(a,i8)') "number of negative eigenvalues = " , nneg
    write(io,'(a)') ""
    if (nneg > 0) then
      write (io,'(a)') "you are at stationary state (Negative eignvalue)"
    else
      write (io,'(a)') "all the eignvalue is positive"
    end if
    write(io,'(a)') ""
    deallocate(e)
    done = .true.
  end subroutine

  subroutine heapsort(n, a)
    integer         , intent(in)    :: n
    double precision, intent(inout) :: a(n)
    integer                         :: i , ir , j , l
    double precision                :: ra
    if (n < 2) return
    l = n/2 + 1 ; ir = n
    do
      if (l > 1) then
        l = l - 1 ; ra = a(l)
      else
        ra = a(ir) ; a(ir) = a(1) ; ir = ir - 1
        if (ir == 1) then
          a(1) = ra
          return
        end if
      end if
      i = l ; j = l + l
      do while (j <= ir)
        if (j < ir) then
          if (a(j) < a(j+1)) j = j + 1
        end if
        if (ra < a(j)) then
          a(i) = a(j) ; i = j ; j = j + j
        else
          j = ir + 1
        end if
      end do
      a(i) = ra
    end do
  end subroutine

end module thomson_symmetry
