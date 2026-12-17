program Thomson

  use gcd_distance
  use thomson_energy
  !$ use omp_lib
  implicit none

 ! ----------- !  variable declaration ! ----------- !

 integer                          :: n_ele , space , nlines , iter , itermax , nthreads

 double precision                 :: Lx , Ly , Lz
 double precision                 :: tol , E , beta , lambda , gnorm , gnorm0
 double precision                 :: t_start , t_end
 double precision, allocatable    :: Eign   (:)
 double precision, allocatable    :: geo    (:,:)     ! positions        X(N,D)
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
  nthreads = 1
  !$ nthreads = omp_get_max_threads()
  !$ t_start  = omp_get_wtime()

    ! ----- Read from input file  ----- !

    call read_f(arg,space,n_ele,tol,itermax,Lx,Ly,Lz,typ,multi,show,hess,distance,animation,origin,nlines)

    ! ---- ! order of the general Clifford distance (keyword: order K) ! ---- !

    call gcd_read_order(arg)

    ! ---- ! memory allocation ! --- !

    allocate (geo(n_ele,space), F(n_ele,space), conj_s(n_ele,space))
    allocate (V(n_ele,space,2), HV(n_ele,space,2))
    allocate (Eign(n_ele*space))

    iter = 0

    ! ----- Generate first geometry ----- !

    call first_geo(arg,n_ele,space,Lx,Ly,Lz,typ,multi,geo,nlines)

    open(10,file='rand.out')

    ! ----- The Title ----- !

    call title(n_ele,space,itermax,typ,Lx,Ly,Lz,10)

    write(10,*) ""
    write(10,'(a)') "                                       ((  The starting Geometry  ))  "
    write(10,*) ""

    call print_geo(n_ele,space,geo,10)

    call energy_force(n_ele,space,geo,Lx,Ly,Lz,E,F)

    conj_s = F
    gnorm0 = norm2(F)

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

    gnorm = norm2(F)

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
    call hessian_vec(n_ele,space,geo,Lx,Ly,Lz,2,V,HV)

    beta   = sum(F*HV(:,:,1)) / sum(conj_s*HV(:,:,1))
    conj_s = F + beta*conj_s
    HV(:,:,2) = HV(:,:,2) + beta*HV(:,:,1)
    lambda = sum(F*F) / sum(conj_s*HV(:,:,2))

    geo = geo + lambda*conj_s
    call PBC(n_ele,space,geo,Lx,Ly,Lz)

    call energy_force(n_ele,space,geo,Lx,Ly,Lz,E,F)

    if (show == "show") then
      write(10,'(a,i7)') "Loop = " , iter
      write(10,'(a)') ""
      write(10,'(a)') "The geometry after the optimization:"
      call print_geo(n_ele,space,geo,10)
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
      call print_geo(n_ele,space,geo,10)
    end if

    ! ---- ! dense Hessian once, at the final geometry ! ---- !

    allocate (H(n_ele*space,n_ele*space))
    call hessian(n_ele,space,geo,Lx,Ly,Lz,H)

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

    call diagonalize_matrix(n_ele*space,H,Eign,10)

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

end program
