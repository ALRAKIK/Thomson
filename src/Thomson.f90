program Thomson

      use gcd_distance
      use thomson_energy
      use thomson_symmetry
      !$ use omp_lib
      implicit none

      ! ----------- !  variable declaration ! ----------- !

      integer                          :: n_ele , space , nlines , iter , itermax , nthreads , nr
      logical                          :: sym_done , madel
      integer                          :: ns(3) , ncell , i1 , i2 , i3 , ic
      double precision                 :: r0user
      logical                          :: quadp
      real(qp)                         :: Lq(3)
      real(qp)        , allocatable    :: Xq(:,:) , Xq2(:,:)     ! quad copy of the geometry ("precision quad")

      double precision                 :: Lx , Ly , Lz
      double precision                 :: tol , E , beta , lambda , gnorm , gnorm0
      double precision                 :: t_start , t_end , fac
      double precision, allocatable    :: Eign   (:)
      double precision, allocatable    :: q      (:)       ! charges (last column of the geometry, default -1)
      double precision, allocatable    :: g2     (:,:) , q2(:)
      double precision, allocatable    :: geo    (:,:)     ! positions        X(N,D)
      ! ---- ! with "symmetry" the vectors below hold only the m inequivalent sites ! ---- !
      double precision, allocatable    :: Xr     (:,:)     ! positions of the inequivalent sites
      double precision, allocatable    :: F      (:,:)     ! force -dE/dX     at the current geometry
      double precision, allocatable    :: conj_s (:,:)     ! conjugate direction
      double precision, allocatable    :: V    (:,:,:)     ! (conj_s , F)
      double precision, allocatable    :: HV   (:,:,:)     ! (H conj_s , H F)
      double precision, allocatable    :: H      (:,:)     ! dense Hessian, only at the end

      character (len = 50 )            :: arg
      character (len = 20 )            :: typ , multi
      character (len = 20 )            :: show , hess , distance , animation
      character (len = 20 )            :: origin

      call system('clear')
      if (command_argument_count() == 0) then
        write(*,'(a)')
        write(*,'(a)') "Sorry, you didn't add the input file"
        write(*,'(a)') "----------------------------------------------------"
        write(*,'(a)') "you can run the program using ./Thomson << the name of the input file >>"
        write(*,'(a)')
        stop
      else
        call get_command_argument(1,arg)
      end if

      call cpu_time(t_start)
      !nthreads = 1
      !$ nthreads = omp_get_max_threads()
      !$ t_start  = omp_get_wtime()

      ! ----- Read from input file  ----- !

      call read_f(arg,space,n_ele,tol,itermax,Lx,Ly,Lz,typ,multi,show,hess,distance,animation,origin,nlines)

      ! ---- ! order of the general Clifford distance (keyword: order K) ! ---- !

      call gcd_read_order(arg)

      ! ---- ! memory allocation ! --- !

      call read_extra(arg,ns,madel,r0user,quadp)
      use_quad = quadp

      allocate (geo(n_ele,space), q(n_ele))

      iter = 0

      ! ----- Generate first geometry ----- !

      call first_geo(arg,n_ele,space,Lx,Ly,Lz,typ,multi,geo,q,nlines)
      if (use_quad) then
        allocate (Xq(n_ele,space))
        call read_geo_quad(arg,n_ele,space,multi,Lq,Xq)
      end if

      ! ----- supercell n1 n2 n3 : the geometry is one unit cell (box = unit cell) ----- !

      ns(space+1:3) = 1
      ncell = product(ns)
      if (ncell > 1) then
        allocate (g2(n_ele*ncell,space), q2(n_ele*ncell))
        ic = 0
        do i3 = 0, ns(3)-1
          do i2 = 0, ns(2)-1
            do i1 = 0, ns(1)-1
              g2(ic*n_ele+1:(ic+1)*n_ele,1) = geo(:,1) + i1*Lx
              if (space >= 2) g2(ic*n_ele+1:(ic+1)*n_ele,2) = geo(:,2) + i2*Ly
              if (space >= 3) g2(ic*n_ele+1:(ic+1)*n_ele,3) = geo(:,3) + i3*Lz
              q2(ic*n_ele+1:(ic+1)*n_ele) = q
              if (use_quad) then
                if (.not. allocated(Xq2)) allocate (Xq2(n_ele*ncell,space))
                Xq2(ic*n_ele+1:(ic+1)*n_ele,1) = Xq(:,1) + i1*Lq(1)
                if (space >= 2) Xq2(ic*n_ele+1:(ic+1)*n_ele,2) = Xq(:,2) + i2*Lq(2)
                if (space >= 3) Xq2(ic*n_ele+1:(ic+1)*n_ele,3) = Xq(:,3) + i3*Lq(3)
              end if
              ic = ic + 1
            end do
          end do
        end do
        n_ele = n_ele*ncell
        Lx = Lx*ns(1) ; Ly = Ly*ns(2) ; Lz = Lz*ns(3)
        call move_alloc(g2, geo)
        call move_alloc(q2, q)
        if (use_quad) then
          call move_alloc(Xq2, Xq)
          Lq = Lq*real(ns, qp)
        end if
      end if
      call set_charges(n_ele,q)
      allocate (Eign(n_ele*space))
      if (madel) itermax = 0

      open(10,file='rand.out')

      ! ----- The Title ----- !

      call title(n_ele,space,itermax,typ,Lx,Ly,Lz,10)

      ! ----- Translation symmetry (keyword: symmetry) ----- !

      nr  = n_ele
      fac = 1.d0
      if (sym_keyword(arg)) then
        call sym_detect(n_ele,space,geo,Lx,Ly,Lz,10)
        if (sym_on) then
          nr  = msym
          fac = sqrt(dble(nT))          ! |F_full| = sqrt(nT) |F_reduced|
          allocate (Xr(nr,space))
          call sym_gather(n_ele,space,geo,Xr)
        end if
      end if

      allocate (F(nr,space), conj_s(nr,space), V(nr,space,2), HV(nr,space,2))

      write(10,*) ""
      write(10,'(a)') "                                       ((  The starting Geometry  ))  "
      write(10,*) ""

      call print_geo_small(n_ele,space,geo,10)

      call eval_EF()

      conj_s = F
      gnorm0 = fac*norm2(F)

      ! --------- ! condition if NAN or fall ! -------- !

      if (isnan(gnorm0) .or. gnorm0 > 1e20) then
        write(10,'(a)') "____________________________________________________________________________________________"
        write(10,'(a)') ""
        write(10,'(a)') "you have 2 or more electron at the same position or the energy is infinity"
        Stop
      end if

      write(10,'(a)') "____________________________________________________________________________________________"
      write(10,'(a)') ""
      write(10,'(a,f24.16)') "The energy before optimization = " , E
      write(10,'(a)') ""
      write(10,'(a,f24.16)') "and the gradiant normalization = " , gnorm0
      write(10,'(a)') "____________________________________________________________________________________________"
      write(10,'(a)') ""

      if (show /= "show" .and. gnorm0 > tol) then
        write(10,'(a)') ' Loop   |          Energy           |      Gradient NORM '
        write(10,'(a)') "_______________________________________________________________"
        write(10,'(a)') ""
      end if

      if (animation == "animation") then
        open(4,file='data_frame.dat',status = 'replace')
        open(8,file='energy.dat'    ,status = 'replace')
      end if

      ! %%%%%%%%%%%%%%%%%%%%%%%%%%% !
      ! ---- ! the main loop ! ---- !
      ! %%%%%%%%%%%%%%%%%%%%%%%%%%% !

      do while (iter < itermax)

      iter = iter + 1

      if (gnorm0 < tol) then
        write(10,'(a)') ""
        write(10,'(a,f24.16)') "you are at the minimum, The energy = " , E
        write(10,'(a)') ""
        write(10,'(a,E20.10,a)') "and the gradiant normalization = " , gnorm0, "  smaller than the tolerance"
        write(10,'(a)') "____________________________________________________________________________________________"
        write(10,'(a)') ""
        if (animation == "animation") then
          call anim(n_ele,space,geo,E,iter,origin,Lx,Ly,Lz)
        end if
        exit
      end if

      ! ---- ! force at the current geometry (computed at the end of the last step) ! ---- !

      gnorm = fac*norm2(F)

      if (gnorm < tol) then
        write(10,'(a)') ""
        write(10,'(a)') "____________________________________________________________________________________________"
        write(10,'(a)') ""
        write(10,'(a,f24.16,a,i5,a)') "Geometry converged at    ",  E ,"   after " ,iter-1  , " Loops"
        write(10,'(a)') ""
        write(10,'(a,E16.10)') "The gradiant norm  =     ", gnorm
        write(10,'(a)') ""
        exit
      end if

      ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% !
      ! ---- ! conjugated gradient with the exact Hessian, matrix free:   ! ---- !
      ! ---- !   beta   = F.H s / s.H s                                   ! ---- !
      ! ---- !   s      = F + beta s                                      ! ---- !
      ! ---- !   lambda = F.F / s.H s     (H s = H F + beta H s_old)      ! ---- !
      ! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% !

      V(:,:,1) = conj_s
      V(:,:,2) = F
      call eval_HV()

      beta   = sum(F*HV(:,:,1)) / sum(conj_s*HV(:,:,1))
      conj_s = F + beta*conj_s
      HV(:,:,2) = HV(:,:,2) + beta*HV(:,:,1)
      lambda = sum(F*F) / sum(conj_s*HV(:,:,2))

      call take_step(lambda)

      call eval_EF()

      if (show == "show") then
        write(10,'(a,i7)') "Loop = " , iter
        write(10,'(a)') ""
        write(10,'(a)') "The geometry after the optimization:"
        call print_geo_small(n_ele,space,geo,10)
        write(10,'(a)') "____________________________________________________________________________________________"
        write(10,'(a)') ""
        write(10,'(a,f24.16,a,E8.2)') "The energy after optimization =   ",  E , "     |   The derivative =  ", gnorm
        write(10,'(a)') "____________________________________________________________________________________________"
        write(10,'(a)') ""
      else
        write(10,'(i7,(1x,f24.16),(3x,f24.16))') iter , E , gnorm
      end if

      if (animation == "animation") then
        call anim(n_ele,space,geo,E,iter,origin,Lx,Ly,Lz)
      end if

      end do

      if (show /= "show") then
        write(10,'(a)') ""
        write(10,'(a)') "The final geometry after the optimization:"
        call print_geo_small(n_ele,space,geo,10)
      end if

      ! ---- ! dense Hessian once, at the final geometry (not needed with symmetry) ! ---- !

      sym_done = .false.
      if (hess == "hessian" .or. (.not. sym_on .and. .not. madel)) then
        allocate (H(n_ele*space,n_ele*space))
        call hessian(n_ele,space,geo,Lx,Ly,Lz,H)
      end if

      if (hess == "hessian") then
      write(10,'(a)') "____________________________________________________________________________________________"
      write(10,'(a)') ""
      write(10,'(a)') "                                  The Hessian matrix after the converge "
      write(10,'(a)') ""
      call matout(n_ele*space,n_ele*space,H,10)
      end if

      if (distance == "distance") then
        call print_distance(n_ele,space,geo,Lx,Ly,Lz,10)
      end if

      call madelung_print(n_ele,space,E,Lx,Ly,Lz,10)

      if (madel) then
        call ion_madelung()
      else
      if (sym_on) call sym_spectrum(n_ele,space,geo,Lx,Ly,Lz,10,sym_done)
      if (.not. sym_done) then
        if (sym_on) write(10,'(a)') "symmetry: the k-grid is too large, the full Hessian is diagonalised instead"
        if (.not. allocated(H)) then
          allocate (H(n_ele*space,n_ele*space))
          call hessian(n_ele,space,geo,Lx,Ly,Lz,H)
        end if
          call diagonalize_matrix(n_ele*space,H,Eign,10)
        end if
        end if

      if (animation == "animation") then
        close(4)
        close(8)
        open (9,file='plot',status = 'replace')
        call plot_anim(n_ele,space,iter,Lx,Ly,Lz,10)
        close(9)
        call system('gnuplot plot')
        call system('rm -rf plot')
        call system('rm -rf data_frame.dat')
        call system('rm -rf energy.dat')
      end if

      call cpu_time(t_end)
      !$ t_end = omp_get_wtime()
      write(10,'(a)') "____________________________________________________________________________________________"
      write(10,'(a)') ""
      write(10,'(a,i4,a,f12.3,a)') "Threads = ", nthreads, "    Wall time = ", t_end - t_start, " s"
      write(10,'(a)') ""

      close(10)

      contains

        ! ---- ! print the geometry only for small systems ! ---- !
        subroutine print_geo_small(N,D,X,io)
          integer         , intent(in) :: N , D , io
          double precision, intent(in) :: X(N,D)
          if (N <= 5000) then
            call print_geo(N,D,X,io)
          else
            write(io,'(a,i10,a)') "   (geometry of ", N, " sites not printed)"
          end if
        end subroutine

        ! ---- ! Madelung constant of every inequivalent ion: M_A = R0 sum'_B q_B / D_K(A,B) ! ---- !
        subroutine ion_madelung()
          integer         , allocatable :: sites(:) , mult(:)
          double precision, allocatable :: phi(:)
          real(qp)        , allocatable :: phiq(:)
          real(qp)                      :: r0q , d2q , dxq
          double precision              :: r0 , Echk , qv , mmean , mdev
          double precision              :: Qtot , vbd , Ebd , rsd
          real(qp)                      :: Qq , vbq , Ebq , rsq
          integer                       :: k2 , jj
          integer                       :: ns_ , is , j , cnt
          logical         , allocatable :: done(:)
          if (sym_on) then
            ns_ = msym
            allocate (sites(ns_), mult(ns_))
            sites = rep(1:msym) ; mult = nT
          else
            ns_ = n_ele
            allocate (sites(ns_), mult(ns_))
            sites = (/ (is, is = 1, n_ele) /) ; mult = 1
            if (n_ele > 20000) write(10,'(a)') "madelung: no symmetry found, O(N^2) evaluation (add the keyword symmetry)"
          end if
          allocate (phi(ns_), phiq(ns_))
          if (r0user > 0.d0) then
            r0 = r0user
          else
            r0 = nearest_distance(n_ele,space,geo,Lx,Ly,Lz,ns_,sites)
          end if
          r0q = real(r0, qp)
          if (use_quad) then
            call site_potential_q(n_ele,space,Xq,Lq,ns_,sites,phiq)
            phi = real(phiq, kind(1.d0))
            if (r0user <= 0.d0) then                       ! R0 again, in quad, from the quad geometry
              r0q = huge(1.0_qp)
              do is = 1, ns_
                do jj = 1, n_ele
                  if (jj == sites(is)) cycle
                  d2q = 0.0_qp
                  do k2 = 1, space
                    dxq = Xq(sites(is),k2) - Xq(jj,k2)
                    dxq = dxq - Lq(k2)*anint(dxq/Lq(k2))
                    d2q = d2q + dxq*dxq
                  end do
                  r0q = min(r0q, d2q)
                end do
              end do
              r0q = sqrt(r0q)
            end if
          else
            call site_potential(n_ele,space,geo,Lx,Ly,Lz,ns_,sites,phi)
            phiq = real(phi, qp)
          end if
          Echk = 0.5d0*sum(mult*qch(sites)*phi)
          write(10,'(a)') "____________________________________________________________________________________________"
          write(10,'(a)') ""
          write(10,'(a)') "   Madelung constants   M_A = R0 * sum'_B q_B / D_K(A,B)"
          write(10,'(a,i4,a,i10)') "   order K = ", gcd_order, "      sites N = ", n_ele
          if (use_quad) then
            write(10,'(a,i3,a)') "   precision: quad (", precision(1.0_qp), " digits)"
          else
            write(10,'(a)') "   precision: double, compensated summation"
          end if
          write(10,'(a,f40.34,a)') "   R0 = ", r0q, merge("   (given with keyword r0)        ", &
                                                          "   (nearest-neighbour distance)   ", r0user > 0.d0)
          write(10,'(a,f24.16)') "   energy per site from the potentials = ", Echk/n_ele
          write(10,'(a)') ""
          if (sym_on .or. ns_ <= 2000) then
            write(10,'(a)') "             site      charge    multiplicity           M_A"
            do is = 1, ns_
              if (use_quad) then
                write(10,'(a,i10,f12.4,i14,f44.34)') "   ion ", sites(is), qch(sites(is)), mult(is), r0q*phiq(is)
              else
                write(10,'(a,i10,f12.4,i14,f26.16)') "   ion ", sites(is), qch(sites(is)), mult(is), r0*phi(is)
              end if
            end do
          else
            write(10,'(a)') "                       charge      count               M_A (mean)        max |M - mean|"
            allocate (done(ns_)) ; done = .false.
            do is = 1, ns_
              if (done(is)) cycle
              qv = qch(sites(is)) ; cnt = 0 ; mmean = 0.d0
              do j = is, ns_
                if (.not. done(j) .and. abs(qch(sites(j)) - qv) < 1.d-12) then
                  cnt = cnt + 1 ; mmean = mmean + r0*phi(j)
                end if
              end do
              mmean = mmean/cnt ; mdev = 0.d0
              do j = is, ns_
                if (.not. done(j) .and. abs(qch(sites(j)) - qv) < 1.d-12) then
                  mdev = max(mdev, abs(r0*phi(j) - mmean)) ; done(j) = .true.
                end if
              end do
              write(10,'(a,f12.4,i11,f26.16,es18.4)') "   ion (charge) ", qv, cnt, mmean, mdev
            end do
          end if
          write(10,'(a)') ""
          ! ---- ! charged cell: uniform neutralizing background, E_b/N = sum_A q_A (phi_A - Q <1/D_K>)/(2N) ! ---- !
          Qtot = sum(qch)
          if (abs(Qtot) > 1.d-10 .and. space >= 2) then
            if (use_quad) then
              Qq  = sum(real(qch, qp))
              vbq = gcd_mean_inverse_q(space, Lq, 96)
              Ebq = 0.0_qp
              do is = 1, ns_
                Ebq = Ebq + real(mult(is),qp)*real(qch(sites(is)),qp)*(phiq(is) - Qq*vbq)
              end do
              Ebq = 0.5_qp*Ebq/real(n_ele, qp)
              if (space == 3) then
                rsq = (3.0_qp*Lq(1)*Lq(2)*Lq(3)/(16.0_qp*atan(1.0_qp)*real(n_ele,qp)))**(1.0_qp/3.0_qp)
              else
                rsq = sqrt(Lq(1)*Lq(2)/(4.0_qp*atan(1.0_qp)*real(n_ele,qp)))
              end if
              write(10,'(a)') "   charged cell, uniform neutralizing background (quad):"
              write(10,'(a,f44.34)') "   <1/D_K> over the torus           = ", vbq
              write(10,'(a,f44.34)') "   energy per site with background  = ", Ebq
              if (all_same_charge()) then
                write(10,'(a,f44.34)') "   Wigner-Seitz radius r_s          = ", rsq
                write(10,'(a,f44.34)') "   Madelung coefficient (E/N) r_s   = ", Ebq*rsq
              end if
            else
              vbd = gcd_mean_inverse(space, Lx, Ly, Lz)
              Ebd = 0.d0
              do is = 1, ns_
                Ebd = Ebd + mult(is)*qch(sites(is))*(phi(is) - Qtot*vbd)
              end do
              Ebd = 0.5d0*Ebd/n_ele
              if (space == 3) then
                rsd = (3.d0*Lx*Ly*Lz/(4.d0*gcd_pi*n_ele))**(1.d0/3.d0)
              else
                rsd = sqrt(Lx*Ly/(gcd_pi*n_ele))
              end if
              write(10,'(a)') "   charged cell, uniform neutralizing background (double):"
              write(10,'(a,f26.16)') "   <1/D_K> over the torus           = ", vbd
              write(10,'(a,f26.16)') "   energy per site with background  = ", Ebd
              if (all_same_charge()) then
                write(10,'(a,f26.16)') "   Wigner-Seitz radius r_s          = ", rsd
                write(10,'(a,f26.16)') "   Madelung coefficient (E/N) r_s   = ", Ebd*rsd
              end if
            end if
            write(10,'(a)') ""
          end if
        end subroutine

        ! ---- ! energy and force (full, or on the inequivalent sites) ! ---- !
        subroutine eval_EF()
          if (sym_on) then
            call sym_eval(n_ele,space,geo,Lx,Ly,Lz,0,V,E,F,HV)
          else
            call energy_force(n_ele,space,geo,Lx,Ly,Lz,E,F)
          end if
        end subroutine

        ! ---- ! HV(:,:,v) = H V(:,:,v) ; with symmetry V is the same on every site of an orbit ! ---- !
        subroutine eval_HV()
          double precision              :: Et
          double precision, allocatable :: Ft(:,:)
          if (sym_on) then
            allocate (Ft(nr,space))
            call sym_eval(n_ele,space,geo,Lx,Ly,Lz,2,V,Et,Ft,HV)
            deallocate (Ft)
          else
            call hessian_vec(n_ele,space,geo,Lx,Ly,Lz,2,V,HV)
          end if
        end subroutine

        subroutine take_step(lam)
          double precision, intent(in) :: lam
          if (sym_on) then
            Xr = Xr + lam*conj_s
            call sym_expand(n_ele,space,Xr,geo,Lx,Ly,Lz)
            call PBC(n_ele,space,geo,Lx,Ly,Lz)
            call sym_gather(n_ele,space,geo,Xr)
          else
            geo = geo + lam*conj_s
            call PBC(n_ele,space,geo,Lx,Ly,Lz)
          end if
        end subroutine

      end program
