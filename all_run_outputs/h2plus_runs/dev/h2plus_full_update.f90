module h2plus_sim
  use omp_lib
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  complex(dp), parameter :: zi = (0.0_dp,1.0_dp)
  real(dp), parameter :: pi = 3.1415926535897932384626433832795_dp
  real(dp), parameter :: M_proton = 1836.1526_dp
  real(dp), parameter :: mu_nuc = M_proton/2.0_dp
  real(dp), parameter :: au_to_cm = 219474.6313705_dp

  ! Physical/model parameters
  real(dp) :: ne_soft = 8.0346679687500006e-2_dp
  real(dp) :: nn_soft = 8.0346679687500006e-2_dp
  integer  :: pot_kind = 0          ! 0 = soft-core 1/sqrt(a^2+r^2), 1 = erf-smoothed Coulomb erf(r/rc)/r
  real(dp) :: rc_erf = 0.3_dp
  logical  :: single_center = .false.   ! calibration: one nucleus at z=R/2
  logical  :: soften_nn = .false.   ! default matches the target formalism: V_NN=1/R

  ! Electronic ground-state solver controls and last-solve diagnostics
  integer  :: gs_maxiter = 5000
  real(dp) :: gs_tol = 1.0e-9_dp    ! squared residual; the 250^3 grid floors at ~1-4e-10, 1e-12 is unreachable
  integer  :: gs_last_iters = 0
  real(dp) :: gs_last_resid = 0.0_dp
  logical  :: gs_last_converged = .false.

  ! Runtime electronic grid (allows independent spacing/box convergence studies)
  integer :: nx=0, ny=0, nz=0, npts=0
  real(dp) :: dx=0.05_dp, dy=0.05_dp, dz=0.05_dp
  real(dp) :: hx=6.225_dp, hy=6.225_dp, hz=6.225_dp
  real(dp) :: dvol=0.0_dp
  integer, parameter :: nghost=4

  real(dp), allocatable :: gx(:), gy(:), gz(:), pot(:)
  complex(dp), allocatable :: psi(:)
  complex(dp), allocatable :: wf(:,:,:)
  real(dp), allocatable :: wfr(:,:,:)      ! real ghost-padded work array for the 4D operator (ghosts stay zero)

  ! Length-gauge laser coupling -kappa*E(t)*z (midpoint frame, parallel to the bond)
  real(dp), parameter :: kappa_rel = (2.0_dp*M_proton+2.0_dp)/(2.0_dp*M_proton+1.0_dp)
  real(dp) :: efield_now = 0.0_dp          ! E(t) along the polarization; build_potential_R adds -kappa*E*(z cos(th)+x sin(th)) to pot
  real(dp) :: laser_cos = 1.0_dp, laser_sin = 0.0_dp   ! polarization (x sin th + z cos th) at angle th to the bond axis (env LASER_THETA, degrees)
  real(dp), allocatable :: emask(:)        ! optional absorbing mask for the electron (laser runs)

  ! 4D stationary states kept for the time-dependent 4D run (columns = states; slice j at rows (j-1)*npts+1..j*npts)
  real(dp), allocatable :: q4_X(:,:), q4_E(:), q4_Rg(:)
  integer :: q4_nR=0, q4_nst=0
  logical :: wf_ready=.false.                 ! ghost zones of wf are zero (apply_hc never rewrites them)
  complex(dp), allocatable, target :: l4_q(:), l4_qprev(:), l4_w(:), l4_out(:)

  ! Persistent Lanczos work vectors (allocating ~5 grid vectors every step is very expensive)
  complex(dp), allocatable, target :: lz_q(:), lz_qprev(:), lz_w(:), lz_out(:)

contains

  real(dp) function env_real(name,default) result(v)
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: default
    character(len=64) :: buf
    integer :: st
    v=default
    call get_environment_variable(name,buf,status=st)
    if (st==0) read(buf,*) v
  end function env_real

  integer function env_int(name,default) result(v)
    character(len=*), intent(in) :: name
    integer, intent(in) :: default
    character(len=64) :: buf
    integer :: st
    v=default
    call get_environment_variable(name,buf,status=st)
    if (st==0) read(buf,*) v
  end function env_int

  real(dp) function wall_seconds() result(s)
    integer(8) :: c,r
    call system_clock(c,r)
    s=real(c,dp)/real(r,dp)
  end function wall_seconds

  pure integer function idx(i,j,k) result(p)
    integer, intent(in) :: i,j,k
    p = ((i-1)*ny + (j-1))*nz + k
  end function idx

  subroutine destroy_grid()
    if (allocated(gx)) deallocate(gx,gy,gz,pot,psi,wf)
    if (allocated(wfr)) deallocate(wfr)
    wf_ready=.false.
    if (allocated(l4_q)) deallocate(l4_q,l4_qprev,l4_w,l4_out)
    if (allocated(emask)) deallocate(emask)
    if (allocated(lz_q)) deallocate(lz_q,lz_qprev,lz_w,lz_out)
    nx=0; ny=0; nz=0; npts=0
  end subroutine destroy_grid

  subroutine configure_grid(nxin, nyin, nzin, hxin, hyin, hzin)
    integer, intent(in) :: nxin,nyin,nzin
    real(dp), intent(in) :: hxin,hyin,hzin
    integer :: i,j,k,p

    call destroy_grid()
    nx=nxin; ny=nyin; nz=nzin
    hx=hxin; hy=hyin; hz=hzin
    if (nx < 2*nghost+3 .or. ny < 2*nghost+3 .or. nz < 2*nghost+3) stop 'grid too small'
    dx=2.0_dp*hx/real(nx-1,dp)
    dy=2.0_dp*hy/real(ny-1,dp)
    dz=2.0_dp*hz/real(nz-1,dp)
    npts=nx*ny*nz
    dvol=dx*dy*dz

    allocate(gx(npts),gy(npts),gz(npts),pot(npts))
    allocate(psi(npts))
    allocate(wf(-nghost:nx+nghost,-nghost:ny+nghost,-nghost:nz+nghost))

    !$omp parallel do collapse(3) private(i,j,k,p)
    do i=1,nx
      do j=1,ny
        do k=1,nz
          p=idx(i,j,k)
          gx(p)=-hx+real(i-1,dp)*dx
          gy(p)=-hy+real(j-1,dp)*dy
          gz(p)=-hz+real(k-1,dp)*dz
        end do
      end do
    end do
    !$omp end parallel do

    call initialize_gaussian()
  end subroutine configure_grid

  subroutine configure_grid_from_spacing(spacing, halfbox)
    real(dp), intent(in) :: spacing,halfbox
    integer :: n
    n = nint(2.0_dp*halfbox/spacing)+1
    if (mod(n,2)==0) n=n+1
    call configure_grid(n,n,n,halfbox,halfbox,halfbox)
  end subroutine configure_grid_from_spacing

  subroutine initialize_gaussian()
    integer :: p
    real(dp) :: r2
    if (.not.allocated(psi)) stop 'grid not configured'
    !$omp parallel do private(p,r2)
    do p=1,npts
      r2=gx(p)**2+gy(p)**2+gz(p)**2
      psi(p)=cmplx(exp(-0.5_dp*r2),0.0_dp,dp)
    end do
    !$omp end parallel do
    call normalize_vec(psi)
  end subroutine initialize_gaussian

  pure real(dp) function vne(r2) result(v)
    ! electron-nucleus attraction as a function of r^2
    real(dp), intent(in) :: r2
    real(dp) :: r,x
    if (pot_kind==0) then
      v=-1.0_dp/sqrt(ne_soft**2+r2)
    else
      r=sqrt(r2); x=r/rc_erf
      if (x<1.0e-3_dp) then
        v=-2.0_dp/(sqrt(acos(-1.0_dp))*rc_erf)*(1.0_dp-x*x/3.0_dp)
      else
        v=-erf(x)/r
      end if
    end if
  end function vne

  pure real(dp) function dvne_over_r(r2) result(g)
    ! (dV/dr)/r, so that dV/dR for a nucleus at z=+-R/2 is g*(+-(z-+R/2))/2 ... see hf_force_current
    real(dp), intent(in) :: r2
    real(dp) :: r,x,sp
    if (pot_kind==0) then
      g=1.0_dp/(ne_soft**2+r2)**1.5_dp
    else
      sp=sqrt(acos(-1.0_dp)); r=sqrt(r2); x=r/rc_erf
      if (x<1.0e-3_dp) then
        g=4.0_dp/(3.0_dp*sp*rc_erf**3)*(1.0_dp-0.3_dp*x*x)
      else
        g=(erf(x)-2.0_dp*x/sp*exp(-x*x))/(r2*r)
      end if
    end if
  end function dvne_over_r

  subroutine set_laser_angle()
    real(dp) :: th
    th=env_real('LASER_THETA',0.0_dp)*pi/180.0_dp
    laser_cos=cos(th); laser_sin=sin(th)
    if (abs(laser_sin)>1.0e-12_dp) write(*,'(A,F8.3,A)') 'laser polarization at theta=',th*180.0_dp/pi,' deg to the bond axis (field along x sin(th)+z cos(th))'
  end subroutine set_laser_angle

  subroutine build_potential_R(R)
    real(dp), intent(in) :: R
    integer :: p
    real(dp) :: r1sq,r2sq,z
    !$omp parallel do private(p,r1sq,r2sq,z)
    do p=1,npts
      z=gz(p)
      r1sq=gx(p)**2+gy(p)**2+(z-0.5_dp*R)**2
      r2sq=gx(p)**2+gy(p)**2+(z+0.5_dp*R)**2
      if (single_center) then
        pot(p)=vne(r1sq)-kappa_rel*efield_now*(z*laser_cos+gx(p)*laser_sin)
      else
        pot(p)=vne(r1sq)+vne(r2sq)-kappa_rel*efield_now*(z*laser_cos+gx(p)*laser_sin)
      end if
    end do
    !$omp end parallel do
  end subroutine build_potential_R

  pure real(dp) function vnn(R) result(v)
    real(dp), intent(in) :: R
    if (soften_nn) then
      v=1.0_dp/sqrt(nn_soft**2+R**2)
    else
      v=1.0_dp/R
    end if
  end function vnn

  pure real(dp) function force_nn_R(R) result(f)
    real(dp), intent(in) :: R
    if (soften_nn) then
      f=R/(nn_soft**2+R**2)**1.5_dp
    else
      f=1.0_dp/R**2
    end if
  end function force_nn_R

  subroutine apply_hamiltonian(vec,out)
    complex(dp), intent(in) :: vec(npts)
    complex(dp), intent(out):: out(npts)
    real(dp), parameter :: c0=-205.0_dp/72.0_dp, c1=8.0_dp/5.0_dp, c2=-1.0_dp/5.0_dp, &
                           c3=8.0_dp/315.0_dp, c4=-1.0_dp/560.0_dp
    integer :: i,j,k,p
    complex(dp) :: lx,ly,lz

    wf=(0.0_dp,0.0_dp)
    !$omp parallel do collapse(3) private(i,j,k,p)
    do i=1,nx
      do j=1,ny
        do k=1,nz
          p=idx(i,j,k)
          wf(i,j,k)=vec(p)
        end do
      end do
    end do
    !$omp end parallel do

    !$omp parallel do collapse(3) private(i,j,k,p,lx,ly,lz)
    do i=1,nx
      do j=1,ny
        do k=1,nz
          p=idx(i,j,k)
          lx=(c0*wf(i,j,k)+c1*(wf(i+1,j,k)+wf(i-1,j,k))+c2*(wf(i+2,j,k)+wf(i-2,j,k)) &
             +c3*(wf(i+3,j,k)+wf(i-3,j,k))+c4*(wf(i+4,j,k)+wf(i-4,j,k)))/dx**2
          ly=(c0*wf(i,j,k)+c1*(wf(i,j+1,k)+wf(i,j-1,k))+c2*(wf(i,j+2,k)+wf(i,j-2,k)) &
             +c3*(wf(i,j+3,k)+wf(i,j-3,k))+c4*(wf(i,j+4,k)+wf(i,j-4,k)))/dy**2
          lz=(c0*wf(i,j,k)+c1*(wf(i,j,k+1)+wf(i,j,k-1))+c2*(wf(i,j,k+2)+wf(i,j,k-2)) &
             +c3*(wf(i,j,k+3)+wf(i,j,k-3))+c4*(wf(i,j,k+4)+wf(i,j,k-4)))/dz**2
          out(p)=-0.5_dp*(lx+ly+lz)+pot(p)*vec(p)
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine apply_hamiltonian

  function dotc(a,b) result(v)
    complex(dp), intent(in) :: a(npts),b(npts)
    complex(dp) :: v,tmp
    integer :: p
    tmp=(0.0_dp,0.0_dp)
    !$omp parallel do reduction(+:tmp) private(p)
    do p=1,npts
      tmp=tmp+conjg(a(p))*b(p)
    end do
    !$omp end parallel do
    v=tmp*dvol
  end function dotc

  function norm2_vec(a) result(v)
    complex(dp), intent(in) :: a(npts)
    real(dp) :: v,tmp
    integer :: p
    tmp=0.0_dp
    !$omp parallel do reduction(+:tmp) private(p)
    do p=1,npts
      tmp=tmp+real(conjg(a(p))*a(p),dp)
    end do
    !$omp end parallel do
    v=tmp*dvol
  end function norm2_vec

  subroutine normalize_vec(a)
    complex(dp), intent(inout) :: a(npts)
    real(dp) :: nrm
    integer :: p
    nrm=sqrt(norm2_vec(a))
    if (nrm<=1.0e-30_dp) stop 'zero vector normalization'
    !$omp parallel do private(p)
    do p=1,npts
      a(p)=a(p)/nrm
    end do
    !$omp end parallel do
  end subroutine normalize_vec

  subroutine ground_state(R,maxiter,tol,E)
    ! Nonlinear conjugate-gradient minimization of the Rayleigh quotient.
    ! Each iteration performs a 2x2 Rayleigh-Ritz minimization in the
    ! orthonormal span of the current state and the conjugate direction.
    ! The conjugate direction dvec is kept UNnormalized (only a normalized copy
    ! enters the Rayleigh-Ritz step), beta is Polak-Ribiere(+), and the
    ! direction is reset to steepest descent every cg_restart iterations.
    real(dp), intent(in) :: R,tol
    integer, intent(in) :: maxiter
    real(dp), intent(out):: E
    integer, parameter :: cg_restart=50
    complex(dp), allocatable :: g(:),dvec(:),dn(:),Hd(:),Hpsi(:),gnew(:)
    complex(dp) :: h12,tcoef,proj
    real(dp) :: gg,ggnew,beta,h22,disc,lambda,normfac,pr
    integer :: it,p

    allocate(g(npts),dvec(npts),dn(npts),Hd(npts),Hpsi(npts),gnew(npts))
    call build_potential_R(R)
    call normalize_vec(psi)
    call apply_hamiltonian(psi,Hpsi)
    E=real(dotc(psi,Hpsi),dp)
    g=Hpsi-E*psi
    gg=real(dotc(g,g),dp)
    dvec=-g

    gs_last_iters=0
    do it=1,maxiter
      gs_last_iters=it-1
      if (gg < tol) exit

      ! project the direction onto the tangent space of normalized psi
      proj=dotc(psi,dvec)
      !$omp parallel do private(p)
      do p=1,npts
        dvec(p)=dvec(p)-psi(p)*proj
      end do
      !$omp end parallel do
      normfac=sqrt(max(real(dotc(dvec,dvec),dp),0.0_dp))
      if(normfac < 1.0e-16_dp) exit
      !$omp parallel do private(p)
      do p=1,npts
        dn(p)=dvec(p)/normfac
      end do
      !$omp end parallel do

      call apply_hamiltonian(dn,Hd)
      h12=dotc(psi,Hd)
      h22=real(dotc(dn,Hd),dp)
      disc=sqrt(max(((E-h22)*0.5_dp)**2 + abs(h12)**2,0.0_dp))
      lambda=0.5_dp*(E+h22)-disc

      if(abs(h12) < 1.0e-18_dp) exit
      tcoef=(lambda-E)/h12
      normfac=sqrt(1.0_dp+abs(tcoef)**2)
      !$omp parallel do private(p)
      do p=1,npts
        psi(p)=(psi(p)+tcoef*dn(p))/normfac
        Hpsi(p)=(Hpsi(p)+tcoef*Hd(p))/normfac
      end do
      !$omp end parallel do
      E=real(dotc(psi,Hpsi),dp)
      gnew=Hpsi-E*psi
      ggnew=real(dotc(gnew,gnew),dp)
      pr=real(dotc(gnew,gnew-g),dp)
      beta=max(0.0_dp,pr/max(gg,1.0e-30_dp))
      if (mod(it,cg_restart)==0) beta=0.0_dp
      !$omp parallel do private(p)
      do p=1,npts
        dvec(p)=-gnew(p)+beta*dvec(p)
      end do
      !$omp end parallel do
      g=gnew
      gg=ggnew
      gs_last_iters=it
    end do
    gs_last_resid=gg
    gs_last_converged=(gg < tol)

    call normalize_vec(psi)
    deallocate(g,dvec,dn,Hd,Hpsi,gnew)
  end subroutine ground_state

  subroutine total_energy_at_R(R,Eelec,Etot)
    real(dp), intent(in)::R
    real(dp), intent(out)::Eelec,Etot
    call ground_state(R,gs_maxiter,gs_tol,Eelec)
    Etot=Eelec+vnn(R)
  end subroutine total_energy_at_R

  subroutine hf_force_current(R,F)
    real(dp), intent(in)::R
    real(dp), intent(out)::F
    integer :: p
    real(dp)::z,sm,sp,qm,qp,dV,dens,sumv
    sumv=0.0_dp
    !$omp parallel do reduction(+:sumv) private(p,z,sm,sp,qm,qp,dV,dens)
    do p=1,npts
      z=gz(p)
      qm=z-0.5_dp*R; qp=z+0.5_dp*R
      sm=gx(p)**2+gy(p)**2+qm**2
      sp=gx(p)**2+gy(p)**2+qp**2
      dV=-qm*0.5_dp*dvne_over_r(sm)+qp*0.5_dp*dvne_over_r(sp)
      dens=real(conjg(psi(p))*psi(p),dp)
      sumv=sumv+dens*dV
    end do
    !$omp end parallel do
    F=force_nn_R(R)-sumv*dvol
  end subroutine hf_force_current

  subroutine ground_state_hf_force(R,Eelec,Etot,F)
    real(dp), intent(in)::R
    real(dp), intent(out)::Eelec,Etot,F
    call total_energy_at_R(R,Eelec,Etot)
    call hf_force_current(R,F)
  end subroutine ground_state_hf_force

  subroutine fd_force_R(R,dr,F)
    real(dp), intent(in)::R,dr
    real(dp), intent(out)::F
    real(dp)::ee,ep,em
    complex(dp), allocatable::backup(:)
    allocate(backup(npts)); backup=psi
    call total_energy_at_R(R+dr,ee,ep)
    psi=backup
    call total_energy_at_R(R-dr,ee,em)
    psi=backup
    F=-(ep-em)/(2.0_dp*dr)
    deallocate(backup)
  end subroutine fd_force_R

  subroutine compute_bo_curve(Rmin,Rmax,nR,Rgrid,Ubo,filename)
    real(dp), intent(in)::Rmin,Rmax
    integer, intent(in)::nR
    real(dp), intent(out)::Rgrid(nR),Ubo(nR)
    character(len=*), intent(in)::filename
    integer::i,u
    real(dp)::dr,ee,et
    dr=(Rmax-Rmin)/real(nR-1,dp)
    open(newunit=u,file=filename,status='replace',action='write')
    write(u,'(A)') '# R(a.u.) E_electronic(a.u.) U_BO(a.u.) gs_iters gs_residual converged'
    call initialize_gaussian()
    do i=1,nR
      Rgrid(i)=Rmin+real(i-1,dp)*dr
      call total_energy_at_R(Rgrid(i),ee,et)
      Ubo(i)=et
      write(u,'(3ES24.14,I8,ES12.3,L3)')Rgrid(i),ee,et,gs_last_iters,gs_last_resid,gs_last_converged
      if(.not.gs_last_converged) write(*,'(A,F8.4,A,ES10.3)')'WARNING: GS not converged at R=',Rgrid(i),' residual=',gs_last_resid
      if (mod(i,max(1,nR/20))==0 .or. i==1 .or. i==nR) &
        write(*,'(A,I0,A,I0,A,F8.4,A,ES15.7)')'BO ',i,'/',nR,' R=',Rgrid(i),' U=',et
    end do
    close(u)
  end subroutine compute_bo_curve

  subroutine refine_bo_minimum(Rgrid,Ubo,nR,Req,Umin,kcurv,omega_au,omega_cm,tag)
    ! Least-squares polynomial fit of U_BO(R) over a window around the discrete
    ! minimum (degree fit_deg, at least 2*fit_deg+1 points), then Newton on U'(R)=0.
    ! The old 3-point parabola is kept in the report for comparison.
    integer, intent(in)::nR
    real(dp), intent(in)::Rgrid(nR),Ubo(nR)
    real(dp), intent(out)::Req,Umin,kcurv,omega_au,omega_cm
    character(len=*), intent(in), optional::tag
    integer, parameter::fit_deg=4
    real(dp), parameter::fit_halfwin=0.35_dp   ! bohr
    integer::m,i,j,lo,hi,npf,it,info,lwork,u
    real(dp)::h,ym,y0,yp,delta,Req3,k3,s,x,p,dp1,dp2,rms
    real(dp),allocatable::A(:,:),b(:),work(:)
    real(dp)::c(0:fit_deg)
    character(len=64)::fname
    external dgels

    m=minloc(Ubo,dim=1)
    if (m<=1 .or. m>=nR) stop 'BO minimum at edge of grid'
    h=Rgrid(2)-Rgrid(1); ym=Ubo(m-1); y0=Ubo(m); yp=Ubo(m+1)
    delta=0.5_dp*(ym-yp)/(ym-2.0_dp*y0+yp)
    Req3=Rgrid(m)+delta*h
    k3=(ym-2.0_dp*y0+yp)/h**2

    ! window: all points within fit_halfwin, but never fewer than 2*fit_deg+1
    lo=m; hi=m
    do while ((lo>1) .and. (Rgrid(m)-Rgrid(lo-1) <= fit_halfwin+1.0e-12_dp)); lo=lo-1; end do
    do while ((hi<nR) .and. (Rgrid(hi+1)-Rgrid(m) <= fit_halfwin+1.0e-12_dp)); hi=hi+1; end do
    do while ((hi-lo+1 < 2*fit_deg+1) .and. (lo>1 .or. hi<nR))
      if (lo>1) lo=lo-1
      if (hi<nR .and. hi-lo+1 < 2*fit_deg+1) hi=hi+1
    end do
    npf=hi-lo+1
    s=max(Rgrid(m)-Rgrid(lo),Rgrid(hi)-Rgrid(m))   ! scale x into [-1,1] for conditioning

    allocate(A(npf,fit_deg+1),b(npf))
    do i=1,npf
      x=(Rgrid(lo+i-1)-Rgrid(m))/s
      do j=0,fit_deg
        A(i,j+1)=x**j
      end do
      b(i)=Ubo(lo+i-1)-y0
    end do
    lwork=max(1,2*npf*(fit_deg+1)); allocate(work(lwork))
    call dgels('N',npf,fit_deg+1,1,A,npf,b,npf,work,lwork,info)
    if(info/=0) stop 'DGELS failed in BO minimum fit'
    c=b(1:fit_deg+1)

    ! residual of the fit
    rms=0.0_dp
    do i=1,npf
      x=(Rgrid(lo+i-1)-Rgrid(m))/s
      p=0.0_dp
      do j=fit_deg,0,-1; p=p*x+c(j); end do
      rms=rms+(p-(Ubo(lo+i-1)-y0))**2
    end do
    rms=sqrt(rms/real(npf,dp))

    ! Newton on p'(x)=0 starting from the 3-point estimate
    x=(Req3-Rgrid(m))/s
    do it=1,50
      dp1=0.0_dp; dp2=0.0_dp
      do j=1,fit_deg;   dp1=dp1+real(j,dp)*c(j)*x**(j-1); end do
      do j=2,fit_deg;   dp2=dp2+real(j*(j-1),dp)*c(j)*x**(j-2); end do
      if (abs(dp2)<1.0e-30_dp) exit
      x=x-dp1/dp2
      if (abs(dp1/dp2)<1.0e-14_dp) exit
    end do
    p=0.0_dp
    do j=fit_deg,0,-1; p=p*x+c(j); end do
    dp2=0.0_dp
    do j=2,fit_deg; dp2=dp2+real(j*(j-1),dp)*c(j)*x**(j-2); end do

    Req=Rgrid(m)+x*s
    Umin=y0+p
    kcurv=dp2/s**2
    omega_au=sqrt(max(kcurv,0.0_dp)/mu_nuc)
    omega_cm=omega_au*au_to_cm

    fname='bo_minimum_fit.dat'
    if (present(tag)) fname='bo_minimum_fit'//trim(tag)//'.dat'
    open(newunit=u,file=trim(fname),status='replace',action='write')
    write(u,'(A)')'# Least-squares polynomial fit of U_BO(R) around the minimum'
    write(u,'(A,I0,A,I0,A,2F10.5)')'# degree=',fit_deg,'  npoints=',npf,'  window R=',Rgrid(lo),Rgrid(hi)
    write(u,'(A,ES14.6)')'# rms fit residual (a.u.) = ',rms
    write(u,'(A)')'# method            R_eq(a.u.)            U_min(a.u.)           k=U''''(a.u.)          omega_harm(cm^-1)'
    write(u,'(A,4ES22.13)')'poly_fit  ',Req,Umin,kcurv,omega_cm
    write(u,'(A,4ES22.13)')'3pt_parab ',Req3,y0-0.25_dp*(ym-yp)*delta,k3,sqrt(max(k3,0.0_dp)/mu_nuc)*au_to_cm
    close(u)
    deallocate(A,b,work)
  end subroutine refine_bo_minimum

  subroutine solve_bo_vibrations(Rgrid,Ubo,nR,nstates,evals,chi,tag)
    ! tag (optional) is appended to the output filenames so convergence scans
    ! do not overwrite the production bo_vibrational_*.dat files.
    integer,intent(in)::nR,nstates
    real(dp),intent(in)::Rgrid(nR),Ubo(nR)
    real(dp),intent(out)::evals(nstates),chi(nR,nstates)
    character(len=*),intent(in),optional::tag
    integer::nint,i,j,info,lwork,u
    real(dp)::hR,kdiag,koff,norm
    real(dp),allocatable::H(:,:),w(:),work(:)
    character(len=64)::sfx
    external dsyev
    sfx=''
    if(present(tag)) sfx=tag
    nint=nR-2
    allocate(H(nint,nint),w(nint))
    H=0.0_dp; hR=Rgrid(2)-Rgrid(1)
    kdiag=2.0_dp/(M_proton*hR*hR); koff=-1.0_dp/(M_proton*hR*hR)
    do i=1,nint
      H(i,i)=kdiag+Ubo(i+1)
      if(i<nint) then; H(i,i+1)=koff; H(i+1,i)=koff; end if
    end do
    lwork=max(1,3*nint-1); allocate(work(lwork))
    call dsyev('V','U',nint,H,nint,w,work,lwork,info)
    if(info/=0) stop 'DSYEV failed in BO vibration solver'
    evals=w(1:nstates); chi=0.0_dp
    do j=1,nstates
      chi(2:nR-1,j)=H(:,j)
      norm=sqrt(sum(chi(:,j)**2)*hR)
      chi(:,j)=chi(:,j)/norm
    end do
    open(newunit=u,file='bo_vibrational_levels'//trim(sfx)//'.dat',status='replace')
    write(u,'(A)')'# v E_v(a.u.) DeltaE(a.u.) DeltaE(cm^-1) <R>(a.u.)'
    do j=1,nstates
      write(u,'(I4,4ES24.14)')j-1,evals(j),evals(j)-evals(1),(evals(j)-evals(1))*au_to_cm, &
        sum(Rgrid*chi(:,j)**2)*hR
    end do
    close(u)
    open(newunit=u,file='bo_vibrational_wavefunctions'//trim(sfx)//'.dat',status='replace')
    write(u,'(A)')'# R followed by chi_v(R), v=0..nstates-1'
    do i=1,nR
      write(u,'(*(ES20.10,1X))')Rgrid(i),(chi(i,j),j=1,nstates)
    end do
    close(u)
    deallocate(H,w,work)
  end subroutine solve_bo_vibrations

  subroutine force_step_convergence(R)
    ! HF vs central-difference force at a fixed R away from R_eq (the force
    ! there is O(1e-2), so the relative error is meaningful). The reference
    ! state is solved from a fresh Gaussian with a large iteration budget, and
    ! every solve's convergence is recorded, so an unconverged psi cannot hide.
    real(dp),intent(in)::R
    real(dp),parameter::steps(7)=[1e-2_dp,3e-3_dp,1e-3_dp,3e-4_dp,1e-4_dp,3e-5_dp,1e-5_dp]
    integer,parameter::maxiter_force=20000
    integer::i,u,save_maxiter
    integer::it0,itp,itm
    real(dp)::ee,et,fhf,ffd,res0,resp,resm,ep,em,dr
    logical::cv0,cvp,cvm
    complex(dp),allocatable::backup(:)
    character(len=64)::fname

    save_maxiter=gs_maxiter
    gs_maxiter=maxiter_force
    call initialize_gaussian()
    call ground_state_hf_force(R,ee,et,fhf)
    it0=gs_last_iters; res0=gs_last_resid; cv0=gs_last_converged
    allocate(backup(npts)); backup=psi

    write(fname,'("force_step_convergence_R",F5.3,".dat")') R
    open(newunit=u,file=trim(fname),status='replace')
    write(u,'(A,F8.4,A,ES24.14)')'# R = ',R,' bohr   F_HF = ',fhf
    write(u,'(A,I0,A,ES10.3,A,L1)')'# reference GS: iters=',it0,' residual=',res0,' converged=',cv0
    write(u,'(A)')'# dR F_HF F_FD abs_diff rel_diff  iters(+) resid(+) conv(+)  iters(-) resid(-) conv(-)'
    do i=1,size(steps)
      dr=steps(i)
      psi=backup
      call total_energy_at_R(R+dr,ee,ep); itp=gs_last_iters; resp=gs_last_resid; cvp=gs_last_converged
      psi=backup
      call total_energy_at_R(R-dr,ee,em); itm=gs_last_iters; resm=gs_last_resid; cvm=gs_last_converged
      ffd=-(ep-em)/(2.0_dp*dr)
      write(u,'(5ES24.14,2(I8,ES12.3,L3))')dr,fhf,ffd,abs(fhf-ffd),abs(fhf-ffd)/max(abs(fhf),1e-30_dp), &
        itp,resp,cvp,itm,resm,cvm
      flush(u)
    end do
    close(u)
    psi=backup
    deallocate(backup)
    gs_maxiter=save_maxiter
    write(*,'(A,F6.3,A,ES16.8,A,L1)')'Force check at R=',R,'  F_HF=',fhf,'  ref GS converged=',cv0
  end subroutine force_step_convergence

  subroutine electronic_grid_convergence(R)
    real(dp),intent(in)::R
    real(dp),parameter::sp(4)=[0.10_dp,0.075_dp,0.060_dp,0.050_dp]
    real(dp),parameter::boxes(4)=[5.0_dp,6.0_dp,7.0_dp,8.0_dp]
    integer::i,u
    real(dp)::ee,et,F
    ! Resolution scan at fixed half-box 6.25
    open(newunit=u,file='grid_spacing_convergence.dat',status='replace')
    write(u,'(A)')'# spacing halfbox N Eelec Etot F_HF'
    do i=1,size(sp)
      call configure_grid_from_spacing(sp(i),6.25_dp)
      call ground_state_hf_force(R,ee,et,F)
      write(u,'(2F12.6,I8,3ES24.14)')dx,hx,nx,ee,et,F
    end do
    close(u)
    ! Box scan at approximately fixed 0.075 spacing (keeps cost manageable)
    open(newunit=u,file='box_size_convergence.dat',status='replace')
    write(u,'(A)')'# spacing halfbox N Eelec Etot F_HF'
    do i=1,size(boxes)
      call configure_grid_from_spacing(0.075_dp,boxes(i))
      call ground_state_hf_force(R,ee,et,F)
      write(u,'(2F12.6,I8,3ES24.14)')dx,hx,nx,ee,et,F
    end do
    close(u)
    ! restore production grid
    call configure_grid(250,250,250,6.225_dp,6.225_dp,6.225_dp)
  end subroutine electronic_grid_convergence

  subroutine bo_rgrid_convergence(Rmin,Rmax)
    real(dp),intent(in)::Rmin,Rmax
    integer,parameter::nrlist(3)=[81,121,161]
    integer::s,nr,u
    real(dp),allocatable::Rg(:),Ub(:),ev(:),ch(:,:)
    real(dp)::Req,Umin,k,oa,oc
    character(len=64)::fname,tg
    open(newunit=u,file='bo_rgrid_convergence.dat',status='replace')
    write(u,'(A)')'# nR dR Req omega_harm_cm omega01_cm'
    do s=1,size(nrlist)
      nr=nrlist(s); allocate(Rg(nr),Ub(nr),ev(2),ch(nr,2))
      write(fname,'("bo_curve_nR",I0,".dat")')nr
      write(tg,'("_nR",I0)')nr
      call compute_bo_curve(Rmin,Rmax,nr,Rg,Ub,trim(fname))
      call refine_bo_minimum(Rg,Ub,nr,Req,Umin,k,oa,oc,trim(tg))
      call solve_bo_vibrations(Rg,Ub,nr,2,ev,ch,trim(tg))
      write(u,'(I8,4ES24.14)')nr,(Rmax-Rmin)/real(nr-1,dp),Req,oc,(ev(2)-ev(1))*au_to_cm
      deallocate(Rg,Ub,ev,ch)
    end do
    close(u)
  end subroutine bo_rgrid_convergence

  subroutine interp_force_bo(R,Rg,Ug,nR,F,U)
    integer,intent(in)::nR
    real(dp),intent(in)::R,Rg(nR),Ug(nR)
    real(dp),intent(out)::F,U
    integer::i
    real(dp)::h,a,b,c,x
    h=Rg(2)-Rg(1)
    i=max(2,min(nR-1,int((R-Rg(1))/h)+1))
    x=R-Rg(i)
    a=(Ug(i+1)-2.0_dp*Ug(i)+Ug(i-1))/(2.0_dp*h*h)
    b=(Ug(i+1)-Ug(i-1))/(2.0_dp*h)
    c=Ug(i)
    U=a*x*x+b*x+c
    F=-(2.0_dp*a*x+b)
  end subroutine interp_force_bo

  subroutine run_bo_trajectory(Rg,Ug,nR,Req,deltaR,dt,nt)
    integer,intent(in)::nR,nt
    real(dp),intent(in)::Rg(nR),Ug(nR),Req,deltaR,dt
    integer::n,unit_traj,k,us
    real(dp)::R,v,a,F,Uval,t,E0,Etot,meanR,omega,amp,re,im
    real(dp),allocatable::Rt(:),Vt(:)
    allocate(Rt(nt),Vt(nt))
    R=Req+deltaR; v=0.0_dp
    call interp_force_bo(R,Rg,Ug,nR,F,Uval); a=F/mu_nuc
    E0=0.5_dp*mu_nuc*v*v+Uval
    open(newunit=unit_traj,file='bo_trajectory.dat',status='replace')
    write(unit_traj,'(A)')'# t R v total_energy energy_drift'
    do n=1,nt
      t=real(n-1,dp)*dt
      Rt(n)=R; Vt(n)=v
      Etot=0.5_dp*mu_nuc*v*v+Uval
      write(unit_traj,'(5ES24.14)')t,R,v,Etot,Etot-E0
      v=v+0.5_dp*dt*a
      R=R+dt*v
      call interp_force_bo(R,Rg,Ug,nR,F,Uval); a=F/mu_nuc
      v=v+0.5_dp*dt*a
    end do
    close(unit_traj)
    meanR=sum(Rt)/real(nt,dp)
    open(newunit=us,file='bo_trajectory_spectrum.dat',status='replace')
    write(us,'(A)')'# omega(a.u.) wavenumber(cm^-1) power'
    do k=1,nt/2
      omega=2.0_dp*pi*real(k-1,dp)/(real(nt,dp)*dt)
      re=0.0_dp; im=0.0_dp
      !$omp parallel do reduction(+:re,im) private(n)
      do n=1,nt
        re=re+(Rt(n)-meanR)*cos(omega*real(n-1,dp)*dt)
        im=im-(Rt(n)-meanR)*sin(omega*real(n-1,dp)*dt)
      end do
      !$omp end parallel do
      amp=(re*re+im*im)/real(nt*nt,dp)
      write(us,'(3ES24.14)')omega,omega*au_to_cm,amp
    end do
    close(us)
    deallocate(Rt,Vt)
  end subroutine run_bo_trajectory

  subroutine electronic_expectation_energy(R,Eelec)
    real(dp),intent(in)::R
    real(dp),intent(out)::Eelec
    complex(dp),allocatable::Hv(:)
    allocate(Hv(npts)); call build_potential_R(R); call apply_hamiltonian(psi,Hv)
    Eelec=real(dotc(psi,Hv),dp)
    deallocate(Hv)
  end subroutine electronic_expectation_energy

  subroutine lanczos_propagate(R,dt,mmax)
    real(dp),intent(in)::R,dt
    integer,intent(in)::mmax
    real(dp),allocatable::alpha(:),beta(:),T(:,:),eval(:),work(:)
    complex(dp),allocatable::y(:)
    integer::j,k,info,lwork,mused,p
    real(dp)::b,nrm
    external dsyev

    if (.not.allocated(lz_q)) allocate(lz_q(npts),lz_qprev(npts),lz_w(npts),lz_out(npts))
    call build_potential_R(R)
    nrm=sqrt(norm2_vec(psi)); if(nrm<=1e-30_dp) stop 'zero psi in Lanczos'
    allocate(alpha(mmax),beta(mmax),T(mmax,mmax),eval(mmax),y(mmax))
    lz_qprev=(0.0_dp,0.0_dp); lz_q=psi/nrm; beta=0.0_dp; mused=mmax

    do j=1,mmax
      call apply_hamiltonian(lz_q,lz_w)
      if(j>1) lz_w=lz_w-beta(j-1)*lz_qprev
      alpha(j)=real(dotc(lz_q,lz_w),dp)
      lz_w=lz_w-alpha(j)*lz_q
      b=sqrt(max(real(dotc(lz_w,lz_w),dp),0.0_dp))
      beta(j)=b
      if(b<1e-13_dp .or. j==mmax) then
        mused=j; exit
      end if
      ! lz_q <- lz_w/b, lz_qprev <- old lz_q (no extra copy of the old lz_q is needed beyond the swap)
      !$omp parallel do private(p)
      do p=1,npts
        lz_qprev(p)=lz_q(p)
        lz_q(p)=lz_w(p)/b
      end do
      !$omp end parallel do
    end do

    T=0.0_dp
    do j=1,mused
      T(j,j)=alpha(j)
      if(j<mused) then; T(j,j+1)=beta(j); T(j+1,j)=beta(j); end if
    end do
    lwork=max(1,3*mused-1); allocate(work(lwork))
    call dsyev('V','U',mused,T,mmax,eval,work,lwork,info)
    if(info/=0) stop 'DSYEV failed in Lanczos propagator'
    y=(0.0_dp,0.0_dp)
    do k=1,mused
      do j=1,mused
        y(j)=y(j)+T(j,k)*exp(-zi*dt*eval(k))*T(1,k)
      end do
    end do

    ! second pass: regenerate Krylov vectors and accumulate exp(-iHdt)psi
    lz_out=(0.0_dp,0.0_dp); lz_qprev=(0.0_dp,0.0_dp); lz_q=psi/nrm
    do j=1,mused
      !$omp parallel do private(p)
      do p=1,npts
        lz_out(p)=lz_out(p)+nrm*y(j)*lz_q(p)
      end do
      !$omp end parallel do
      if(j<mused) then
        call apply_hamiltonian(lz_q,lz_w)
        if(j>1) lz_w=lz_w-beta(j-1)*lz_qprev
        lz_w=lz_w-alpha(j)*lz_q
        !$omp parallel do private(p)
        do p=1,npts
          lz_qprev(p)=lz_q(p)
          lz_q(p)=lz_w(p)/beta(j)
        end do
        !$omp end parallel do
      end if
    end do
    psi=lz_out
    deallocate(alpha,beta,T,eval,work,y)
  end subroutine lanczos_propagate

  ! ---------------------------------------------------------------------------
  ! Laser pulse and electron absorbing mask
  ! ---------------------------------------------------------------------------
  pure real(dp) function laser_field(t,e0,omega,ncyc,phase,t0) result(E)
    ! E(t)=e0*sin^2(pi (t-t0)/Tp)*cos(omega (t-t0)+phase) for t0<=t<=t0+Tp, Tp=ncyc*2pi/omega
    real(dp), intent(in) :: t,e0,omega,ncyc,phase,t0
    real(dp) :: tp,s
    E=0.0_dp
    if (e0==0.0_dp .or. omega<=0.0_dp) return
    tp=ncyc*2.0_dp*pi/omega
    if (t<t0 .or. t>t0+tp) return
    s=sin(pi*(t-t0)/tp)
    E=e0*s*s*cos(omega*(t-t0)+phase)
  end function laser_field

  pure real(dp) function cap_rate(dist,width,gamma) result(g)
    ! amplitude decay rate (1/a.u.) of a smooth quadratic absorbing layer of the given width;
    ! dist = distance to the edge of the box. exp(-g*dt) per step is independent of dt by construction.
    real(dp), intent(in) :: dist,width,gamma
    if (dist>=width .or. width<=0.0_dp) then
      g=0.0_dp
    else
      g=gamma*((width-max(dist,0.0_dp))/width)**2
    end if
  end function cap_rate

  subroutine build_emask(width,dt)
    ! per-step electron absorbing factor exp(-dt*Gamma(x,y,z)), Gamma = sum of the three quadratic CAP rates
    ! (strength MASK_GAMMA, default 3 a.u.), so the absorption per unit time does not depend on dt
    real(dp), intent(in) :: width,dt
    integer :: p
    real(dp) :: gam
    gam=env_real('MASK_GAMMA',3.0_dp)
    if (.not.allocated(emask)) allocate(emask(npts))
    !$omp parallel do private(p)
    do p=1,npts
      emask(p)=exp(-dt*(cap_rate(hx-abs(gx(p)),width,gam)+cap_rate(hy-abs(gy(p)),width,gam)+cap_rate(hz-abs(gz(p)),width,gam)))
    end do
    !$omp end parallel do
  end subroutine build_emask

  real(dp) function dipole_z() result(d)
    integer :: p
    d=0.0_dp
    !$omp parallel do reduction(+:d) private(p)
    do p=1,npts
      d=d+(gz(p)*laser_cos+gx(p)*laser_sin)*real(conjg(psi(p))*psi(p),dp)   ! dipole along the polarization (= <z> for th=0)
    end do
    !$omp end parallel do
    d=d*dvol
  end function dipole_z

  ! ---------------------------------------------------------------------------
  ! Ehrenfest checkpoint files (stream binary, written to .tmp then renamed so a
  ! kill mid-write never corrupts the last good checkpoint)
  ! ---------------------------------------------------------------------------
  subroutine write_checkpoint(fname,n_next,R,v,a,F,E0,Req,omega_cm,dt,deltaR)
    character(len=*), intent(in) :: fname
    integer, intent(in) :: n_next
    real(dp), intent(in) :: R,v,a,F,E0,Req,omega_cm,dt,deltaR
    integer :: u
    open(newunit=u,file=trim(fname)//'.tmp',form='unformatted',access='stream',status='replace',action='write')
    write(u) 20260930, npts, nx, ny, nz, n_next
    write(u) R,v,a,F,E0,Req,omega_cm,dt,deltaR,ne_soft,hx,hy,hz
    write(u) psi
    close(u)
    call execute_command_line('mv -f '//trim(fname)//'.tmp '//trim(fname),wait=.true.)
  end subroutine write_checkpoint

  logical function read_checkpoint(fname,n_next,R,v,a,F,E0,Req,omega_cm,dt,deltaR) result(ok)
    character(len=*), intent(in) :: fname
    integer, intent(out) :: n_next
    real(dp), intent(out) :: R,v,a,F,E0,Req,omega_cm
    real(dp), intent(in) :: dt,deltaR
    integer :: u,magic,np,nx0,ny0,nz0
    real(dp) :: dt0,dR0,soft0,hx0,hy0,hz0
    logical :: ex
    ok=.false.
    inquire(file=trim(fname),exist=ex)
    if (.not.ex) return
    open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old',action='read')
    read(u) magic,np,nx0,ny0,nz0,n_next
    read(u) R,v,a,F,E0,Req,omega_cm,dt0,dR0,soft0,hx0,hy0,hz0
    if (magic/=20260930 .or. np/=npts .or. nx0/=nx .or. ny0/=ny .or. nz0/=nz .or. abs(dt0-dt)>1.0e-14_dp &
        .or. abs(soft0-ne_soft)>1.0e-14_dp .or. abs(hx0-hx)+abs(hy0-hy)+abs(hz0-hz)>1.0e-12_dp) then
      write(*,'(A)') 'ERROR: checkpoint does not match the current grid/dt/softening; remove ehrenfest.chk to start over'
      stop 'checkpoint mismatch'
    end if
    read(u) psi
    close(u)
    ok=.true.
  end function read_checkpoint

  subroutine locate_req(Rlo,Rhi,nscan,Req,omega_cm)
    ! Short BO scan on the CURRENT grid around the minimum: gives R_eq and the BO harmonic frequency
    real(dp), intent(in) :: Rlo,Rhi
    integer, intent(in) :: nscan
    real(dp), intent(out) :: Req,omega_cm
    real(dp), allocatable :: Rg(:),Ub(:)
    real(dp) :: Umin,kc,oa
    allocate(Rg(nscan),Ub(nscan))
    call compute_bo_curve(Rlo,Rhi,nscan,Rg,Ub,'bo_window.dat')
    call refine_bo_minimum(Rg,Ub,nscan,Req,Umin,kc,oa,omega_cm,'_window')
    deallocate(Rg,Ub)
  end subroutine locate_req

  ! ---------------------------------------------------------------------------
  ! Production Ehrenfest run: restartable, optional laser pulse and absorbing mask.
  ! All settings come from environment variables (see the job scripts):
  !   EH_DELTAR EH_V0 EH_DT EH_NT EH_MKRYLOV EH_CKPT EH_NEN EH_REQ EH_RLO EH_RHI EH_NSCAN EH_WALL EH_MASKW
  !   LASER_E0 LASER_OMEGA LASER_NCYC LASER_PHASE LASER_T0 LASER_THETA   (laser mode only; THETA in degrees, 0 = parallel to the bond)
  ! Output: ehr_traj_<n>.dat (n t R v F norm E(t) <z>) and ehr_en_<n>.dat (t E_el E_tot drift) chunks,
  ! one pair per checkpoint interval; ehrenfest.chk is the restart file; ehrenfest.done marks completion.
  ! ---------------------------------------------------------------------------
  subroutine run_ehrenfest_prod(with_laser)
    logical, intent(in) :: with_laser
    integer :: nt,mkry,ckpt,nen,nscan,n,n0,nchunk,ib,ie,u,ip
    real(dp) :: deltaR,dt,e0f,wl,ncyc,phase,tdel,maskw,walllim,t_start,t_chunk
    real(dp) :: R,v,a,F,t,E0,Req,omega_cm,Rold,Rmid,ee,etot,normpsi,Ef,Rbox,Rlo,Rhi
    real(dp), allocatable :: tb(:,:),eb(:,:)
    character(len=64) :: fn
    logical :: restarted,finished,stop_wall

    t_start=wall_seconds()
    deltaR=env_real('EH_DELTAR',0.02_dp); dt=env_real('EH_DT',0.05_dp)
    nt=env_int('EH_NT',2000); mkry=env_int('EH_MKRYLOV',8)
    ckpt=env_int('EH_CKPT',500); nen=env_int('EH_NEN',20); walllim=env_real('EH_WALL',1.0e30_dp)
    Rlo=env_real('EH_RLO',1.6_dp); Rhi=env_real('EH_RHI',2.8_dp); nscan=env_int('EH_NSCAN',25)
    if (with_laser) then
      e0f=env_real('LASER_E0',0.04_dp); wl=env_real('LASER_OMEGA',0.057_dp); ncyc=env_real('LASER_NCYC',6.0_dp)
      phase=env_real('LASER_PHASE',0.0_dp); tdel=env_real('LASER_T0',0.0_dp); maskw=env_real('EH_MASKW',1.5_dp)
      call set_laser_angle()
    else
      e0f=0.0_dp; wl=0.0_dp; ncyc=0.0_dp; phase=0.0_dp; tdel=0.0_dp; maskw=env_real('EH_MASKW',0.0_dp)
    end if
    Rbox=2.0_dp*(hz-1.0_dp)    ! stop before a proton reaches the edge of the grid
    if (maskw>0.0_dp) call build_emask(maskw,dt)

    inquire(file='ehrenfest.done',exist=finished)
    if (finished) then
      write(*,'(A)') 'ehrenfest.done exists: run already complete, nothing to do'
      return
    end if

    efield_now=0.0_dp
    restarted=read_checkpoint('ehrenfest.chk',n0,R,v,a,F,E0,Req,omega_cm,dt,deltaR)
    if (restarted) then
      write(*,'(A,I0,A,F10.3,A,F9.5)') 'RESTART from checkpoint: next step ',n0,'  t=',real(n0-1,dp)*dt,'  R=',R
    else
      Req=env_real('EH_REQ',0.0_dp); omega_cm=0.0_dp
      if (Req<=0.0_dp) call locate_req(Rlo,Rhi,nscan,Req,omega_cm)
      write(*,'(A,F12.6,A,F10.3,A)') 'R_eq (this grid) = ',Req,'   BO harmonic omega = ',omega_cm,' cm^-1'
      R=Req+deltaR; v=env_real('EH_V0',0.0_dp)   ! initial nuclear velocity (a.u.); 0 = start at rest
      call initialize_gaussian(); call ground_state(R,gs_maxiter,gs_tol,ee)
      call hf_force_current(R,F); a=F/mu_nuc
      call electronic_expectation_energy(R,ee)
      E0=ee+vnn(R)
      n0=1
      write(*,'(A,F10.5,A,ES12.4)') 'start: R0=',R,'  E0=',E0
    end if
    write(*,'(A,I0,A,ES10.3,A,I0,A,I0)') 'steps ',nt,'  dt=',dt,'  ckpt every ',ckpt,'  krylov ',mkry
    if (with_laser) write(*,'(A,F8.4,A,F8.5,A,F6.2,A)') 'laser: E0=',e0f,' omega=',wl,' cycles=',ncyc,'  (sin^2 envelope)'
    call flush(6)

    allocate(tb(8,ckpt),eb(5,ckpt/max(nen,1)+2))
    nchunk=n0; ib=0; ie=0; t_chunk=wall_seconds()
    do n=n0,nt
      t=real(n-1,dp)*dt
      normpsi=norm2_vec(psi)
      Ef=laser_field(t,e0f,wl,ncyc,phase,tdel)
      ib=ib+1
      tb(:,ib)=(/real(n,dp),t,R,v,F,normpsi,Ef,dipole_z()/)
      if (mod(n-1,max(nen,1))==0) then
        efield_now=0.0_dp
        call electronic_expectation_energy(R,ee)
        ee=ee/max(normpsi,1.0e-300_dp)
        etot=0.5_dp*mu_nuc*v*v+ee+vnn(R)
        ie=ie+1
        eb(:,ie)=(/t,ee,etot,etot-E0,real(n,dp)/)
      end if

      ! velocity-Verlet nuclei + midpoint electronic propagation (field at the step midpoint)
      v=v+0.5_dp*dt*a
      Rold=R
      R=R+dt*v
      Rmid=0.5_dp*(Rold+R)
      efield_now=laser_field(t+0.5_dp*dt,e0f,wl,ncyc,phase,tdel)
      call lanczos_propagate(Rmid,dt,mkry)
      efield_now=0.0_dp
      if (maskw>0.0_dp) then
        !$omp parallel do
        do ip=1,npts
          psi(ip)=psi(ip)*emask(ip)
        end do
        !$omp end parallel do
      end if
      call hf_force_current(R,F); a=F/mu_nuc
      v=v+0.5_dp*dt*a

      stop_wall=(wall_seconds()-t_start>walllim)
      if (mod(n,ckpt)==0 .or. n==nt .or. stop_wall .or. R>Rbox) then
        write(fn,'(A,I0,A)') 'ehr_traj_',nchunk,'.dat'
        open(newunit=u,file=trim(fn),status='replace',action='write')
        write(u,'(A)') '# n t R v F norm E_laser(t) <z>'
        do ib=1,n-nchunk+1
          write(u,'(F10.0,7ES24.14)') tb(:,ib)
        end do
        close(u)
        write(fn,'(A,I0,A)') 'ehr_en_',nchunk,'.dat'
        open(newunit=u,file=trim(fn),status='replace',action='write')
        write(u,'(A)') '# t E_electronic(normalized) E_total(field-free) drift n'
        do ib=1,ie
          write(u,'(5ES24.14)') eb(:,ib)
        end do
        close(u)
        call write_checkpoint('ehrenfest.chk',n+1,R,v,a,F,E0,Req,omega_cm,dt,deltaR)
        write(*,'(A,I0,A,F10.3,A,F9.5,A,F7.4,A,F8.3,A)') 'checkpoint step ',n,'  t=',t+dt,'  R=',R,'  norm=',norm2_vec(psi), &
          '  (',(wall_seconds()-t_chunk)/real(max(n-nchunk+1,1),dp),' s/step)'
        call flush(6)
        nchunk=n+1; ib=0; ie=0; t_chunk=wall_seconds()
        if (n==nt .or. R>Rbox) then
          open(newunit=u,file='ehrenfest.done',status='replace'); 
          if (R>Rbox) then; write(u,'(A,I0)') 'proton left the box (R>box) at step ',n; else; write(u,'(A,I0)') 'completed step ',n; end if
          close(u)
          exit
        end if
        if (stop_wall) then
          write(*,'(A)') 'STOPPED_FOR_WALLTIME: checkpoint written, resubmit to continue'
          exit
        end if
      end if
    end do
    deallocate(tb,eb)
  end subroutine run_ehrenfest_prod

  ! ---------------------------------------------------------------------------
  ! Born-Oppenheimer MD: classical nuclei on the instantaneous electronic ground state,
  ! dressed by the laser field in bomd-laser mode (adiabatic surface U(R,E) = E_el(R,E) + 1/R).
  ! The ground state is re-converged every step, warm-started from a linear extrapolation of the
  ! last two steps. The force is the Hellmann-Feynman force of hf_force_current: the dipole
  ! coupling does not depend on R in the midpoint frame, so the field-free formula still holds.
  ! Environment (names shared with run_ehrenfest_prod mean the same thing):
  !   EH_REQ EH_RLO EH_RHI EH_NSCAN EH_DELTAR EH_V0   start at R_eq+EH_DELTAR (default 0.02) with velocity EH_V0
  !   BOMD_DT BOMD_NT BOMD_TOL BOMD_MAXIT BOMD_EXTRAP  step, steps, CG squared-residual tolerance, CG cap, 1 = extrapolate psi
  !   LASER_E0 LASER_OMEGA LASER_NCYC LASER_PHASE LASER_T0 LASER_THETA   (bomd-laser only)
  ! Output: bomd_traj.dat; columns 1-8 as in ehr_traj_*.dat (n t R v F norm E(t) <e.r>), then
  ! E_el(R,E) U(R,E) E_tot(field-free) = mu v^2/2 + E_el + kappa E <e.r> + 1/R, CG iterations, CG squared residual.
  ! ---------------------------------------------------------------------------
  subroutine run_bomd(with_laser)
    logical, intent(in) :: with_laser
    integer :: nt,n,u,maxit,extrap,nscan,nbad,itmax,ndone
    integer(8) :: itsum
    real(dp) :: deltaR,dt,tol,e0f,wl,ncyc,phase,tdel,Rlo,Rhi,Req,omega_cm
    real(dp) :: R,v,a,F,t,ee,Ef,d,eff,eff0,drift,resmax,Rbox,t_start
    complex(dp), allocatable :: psi_old(:),psi_save(:)

    t_start=wall_seconds()
    deltaR=env_real('EH_DELTAR',0.02_dp); dt=env_real('BOMD_DT',0.5_dp); nt=env_int('BOMD_NT',6000)
    tol=env_real('BOMD_TOL',1.0e-12_dp); maxit=env_int('BOMD_MAXIT',2000); extrap=env_int('BOMD_EXTRAP',1)
    Rlo=env_real('EH_RLO',1.6_dp); Rhi=env_real('EH_RHI',2.8_dp); nscan=env_int('EH_NSCAN',25)
    if (with_laser) then
      e0f=env_real('LASER_E0',0.04_dp); wl=env_real('LASER_OMEGA',0.057_dp); ncyc=env_real('LASER_NCYC',6.0_dp)
      phase=env_real('LASER_PHASE',0.0_dp); tdel=env_real('LASER_T0',0.0_dp)
      call set_laser_angle()
    else
      e0f=0.0_dp; wl=0.0_dp; ncyc=0.0_dp; phase=0.0_dp; tdel=0.0_dp
    end if
    Rbox=2.0_dp*(hz-1.0_dp)    ! stop before a proton reaches the edge of the grid

    efield_now=0.0_dp
    Req=env_real('EH_REQ',0.0_dp); omega_cm=0.0_dp
    if (Req<=0.0_dp) call locate_req(Rlo,Rhi,nscan,Req,omega_cm)
    write(*,'(A,F12.8,A,F10.3,A)') 'R_eq (this grid) = ',Req,'   BO harmonic omega = ',omega_cm,' cm^-1'
    R=Req+deltaR; v=env_real('EH_V0',0.0_dp)
    write(*,'(A,I0,A,ES10.3,A,ES10.3,A,I0,A,I0)') 'BOMD steps ',nt,'  dt=',dt,'  CG tol=',tol,'  CG cap ',maxit,'  extrapolate ',extrap
    if (with_laser) write(*,'(A,F8.4,A,F8.5,A,F6.2,A)') 'laser: E0=',e0f,' omega=',wl,' cycles=',ncyc,'  (sin^2 envelope)'
    call flush(6)

    allocate(psi_old(npts),psi_save(npts))
    call initialize_gaussian()
    efield_now=laser_field(0.0_dp,e0f,wl,ncyc,phase,tdel)
    call ground_state(R,gs_maxiter,tol,ee)
    psi_old=psi
    call hf_force_current(R,F); a=F/mu_nuc
    write(*,'(A,F12.8,A,ES12.4,A,I0,A,ES10.3)') 'start: R0=',R,'  F=',F,'  CG its ',gs_last_iters,'  resid ',gs_last_resid

    open(newunit=u,file='bomd_traj.dat',status='replace',action='write')
    write(u,'(A)') '# n t R v F norm E_laser(t) <e.r> E_el(R,E) U(R,E) E_tot(field-free) cg_iters cg_resid2'
    nbad=0; itsum=0; itmax=0; resmax=0.0_dp; drift=0.0_dp; eff0=0.0_dp; ndone=0
    do n=1,nt
      t=real(n-1,dp)*dt
      Ef=efield_now
      d=dipole_z()
      eff=0.5_dp*mu_nuc*v*v+ee+kappa_rel*Ef*d+vnn(R)
      if (n==1) eff0=eff
      if (.not.with_laser) drift=max(drift,abs(eff-eff0))
      write(u,'(F10.0,10ES24.14,I7,ES11.3)') real(n,dp),t,R,v,F,norm2_vec(psi),Ef,d,ee,ee+vnn(R),eff,gs_last_iters,gs_last_resid
      ndone=n
      if (n==nt .or. R>Rbox) exit

      ! velocity Verlet; psi is re-converged at the new R and at the field of the new time
      v=v+0.5_dp*dt*a
      R=R+dt*v
      efield_now=laser_field(t+dt,e0f,wl,ncyc,phase,tdel)
      psi_save=psi
      if (extrap==1) psi=2.0_dp*psi-psi_old
      psi_old=psi_save
      call ground_state(R,maxit,tol,ee)
      itsum=itsum+gs_last_iters; itmax=max(itmax,gs_last_iters); resmax=max(resmax,gs_last_resid)
      if (.not.gs_last_converged) nbad=nbad+1
      call hf_force_current(R,F); a=F/mu_nuc
      v=v+0.5_dp*dt*a

      if (mod(n,500)==0) then
        flush(u)
        write(*,'(A,I0,A,F10.3,A,F9.5,A,F8.2,A,F8.3,A)') 'step ',n,'  t=',t+dt,'  R=',R,'  mean CG its ',real(itsum,dp)/real(n,dp), &
          '  (',(wall_seconds()-t_start)/real(n,dp),' s/step)'
        call flush(6)
      end if
    end do
    close(u)
    write(*,'(A,I0,A,F10.3,A,F9.5,A,ES12.4)') 'BOMD done: ',ndone,' steps, t_end=',real(ndone-1,dp)*dt,'  R_end=',R,'  v_end=',v
    write(*,'(A,F8.2,A,I0,A,ES10.3,A,I0)') 'CG iterations: mean ',real(itsum,dp)/real(max(ndone-1,1),dp),'  max ',itmax, &
      '  max squared residual ',resmax,'  unconverged steps ',nbad
    if (.not.with_laser) write(*,'(A,ES12.4)') 'field-free energy drift max|E_tot-E_tot(0)| = ',drift
    if (R>Rbox) write(*,'(A)') 'stopped: proton near the edge of the grid'
    write(*,'(A,F10.1,A)') 'wall time ',wall_seconds()-t_start,' s'
    deallocate(psi_old,psi_save)
  end subroutine run_bomd

  ! ---------------------------------------------------------------------------
  ! Real-valued Hamiltonian (half the memory/time of the complex one) for the 4D solver
  ! ---------------------------------------------------------------------------
  subroutine apply_h_real(vec,out)
    real(dp), intent(in) :: vec(npts)
    real(dp), intent(out):: out(npts)
    real(dp), parameter :: c0=-205.0_dp/72.0_dp, c1=8.0_dp/5.0_dp, c2=-1.0_dp/5.0_dp, &
                           c3=8.0_dp/315.0_dp, c4=-1.0_dp/560.0_dp
    integer :: i,j,k,p
    real(dp) :: lx,ly,lz
    if (.not.allocated(wfr)) then
      allocate(wfr(-nghost:nx+nghost,-nghost:ny+nghost,-nghost:nz+nghost))
      wfr=0.0_dp
    end if
    !$omp parallel do collapse(3) private(i,j,k,p)
    do i=1,nx
      do j=1,ny
        do k=1,nz
          wfr(i,j,k)=vec(idx(i,j,k))
        end do
      end do
    end do
    !$omp end parallel do
    !$omp parallel do collapse(3) private(i,j,k,p,lx,ly,lz)
    do i=1,nx
      do j=1,ny
        do k=1,nz
          p=idx(i,j,k)
          lx=(c0*wfr(i,j,k)+c1*(wfr(i+1,j,k)+wfr(i-1,j,k))+c2*(wfr(i+2,j,k)+wfr(i-2,j,k)) &
             +c3*(wfr(i+3,j,k)+wfr(i-3,j,k))+c4*(wfr(i+4,j,k)+wfr(i-4,j,k)))/dx**2
          ly=(c0*wfr(i,j,k)+c1*(wfr(i,j+1,k)+wfr(i,j-1,k))+c2*(wfr(i,j+2,k)+wfr(i,j-2,k)) &
             +c3*(wfr(i,j+3,k)+wfr(i,j-3,k))+c4*(wfr(i,j+4,k)+wfr(i,j-4,k)))/dy**2
          lz=(c0*wfr(i,j,k)+c1*(wfr(i,j,k+1)+wfr(i,j,k-1))+c2*(wfr(i,j,k+2)+wfr(i,j,k-2)) &
             +c3*(wfr(i,j,k+3)+wfr(i,j,k-3))+c4*(wfr(i,j,k+4)+wfr(i,j,k-4)))/dz**2
          out(p)=-0.5_dp*(lx+ly+lz)+pot(p)*vec(p)
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine apply_h_real

  subroutine fourd_apply(u,Au,nint,Rg,nR)
    ! H_4D u = [-1/M d^2/dR^2 + H_e(R) + 1/R] u with the same 3-point radial stencil and
    ! Dirichlet ends as the 1D BO solver, so 4D and BO differ only by nonadiabatic coupling.
    integer, intent(in) :: nint,nR
    real(dp), intent(in) :: u(npts,nint),Rg(nR)
    real(dp), intent(out):: Au(npts,nint)
    integer :: j,p
    real(dp) :: R,rk,cdiag
    rk=1.0_dp/(M_proton*(Rg(2)-Rg(1))**2)
    do j=1,nint
      R=Rg(j+1)
      call build_potential_R(R)
      call apply_h_real(u(:,j),Au(:,j))
      cdiag=vnn(R)+2.0_dp*rk
      !$omp parallel do private(p)
      do p=1,npts
        Au(p,j)=Au(p,j)+cdiag*u(p,j)
        if (j>1)    Au(p,j)=Au(p,j)-rk*u(p,j-1)
        if (j<nint) Au(p,j)=Au(p,j)-rk*u(p,j+1)
      end do
      !$omp end parallel do
    end do
  end subroutine fourd_apply

  ! ---------------------------------------------------------------------------
  ! Fully quantum 4D stationary solve for u(R,x,y,z) (fixed-axis model, flat measure):
  !   1. BO ground-state electronic solves on the R grid (keeps phi_0(r;R) as the guess)
  !   2. 1D BO vibrational levels chi_v(R)
  !   3. block LOBPCG on the 4D Hamiltonian started from chi_v(R) phi_0(r;R)
  ! Outputs: fourd_levels.dat, fourd_rhoR.dat (rho_v(R)=int|u_v|^2 dxdydz), fourd_bo_curve.dat
  ! ---------------------------------------------------------------------------
  subroutine fourd_solve(Rmin,Rmax,nR,nst,keep)
    integer, intent(in) :: nR,nst
    real(dp), intent(in) :: Rmin,Rmax
    logical, intent(in), optional :: keep
    integer :: nint,j,i,p,it,m,k3,info,lwork,u,maxit,k,c,nn
    real(dp) :: hR,ee,et,wgt,tol,rnmax,sgn,Req,Umin,kc,oa,oc,tstart,nrm,sumsq,Rav,rho
    real(dp), allocatable :: Rg(:),Ubo(:),ev(:),chi(:,:),phi0(:,:)
    real(dp), allocatable :: V(:,:),AV(:,:),T1(:,:),T2(:,:),G(:,:),Hs(:,:),lam(:),wk(:),rn(:)
    external dgemm,dsygv

    k=nst; k3=3*k
    hR=(Rmax-Rmin)/real(nR-1,dp); nint=nR-2; nn=npts*nint
    wgt=dvol*hR
    allocate(Rg(nR),Ubo(nR),ev(nst),chi(nR,nst),phi0(npts,nint))
    do i=1,nR; Rg(i)=Rmin+real(i-1,dp)*hR; end do
    tstart=wall_seconds()

    write(*,'(A,I0,A,I0,A,I0,A,I0)') '4D: electronic grid ',nx,' x ',ny,' x ',nz,'   R points ',nR
    write(*,'(A,F8.4,A,F8.4,A,F8.5,A,F8.5)') '4D: R range ',Rmin,' .. ',Rmax,'  dR=',hR,'  soft-core a=',ne_soft
    write(*,'(A,ES12.4,A)') '4D: unknowns ',real(nn,dp),' (real)'
    call flush(6)

    ! 1. BO stage (interior R points only; the ends are Dirichlet zeros of u)
    call initialize_gaussian()
    do j=1,nint
      call total_energy_at_R(Rg(j+1),ee,et); Ubo(j+1)=et
      sgn=0.0_dp
      do p=1,npts; sgn=sgn+real(psi(p),dp); end do
      sgn=sign(1.0_dp,sgn)
      do p=1,npts; phi0(p,j)=sgn*real(psi(p),dp); end do
      if (mod(j,max(1,nint/10))==0 .or. j==1 .or. j==nint) &
        write(*,'(A,I0,A,I0,A,F8.4,A,ES16.8,A,I0,A,L1)') 'BO ',j,'/',nint,' R=',Rg(j+1),' U=',et,' iters=',gs_last_iters,' conv=',gs_last_converged
      call flush(6)
    end do
    Ubo(1)=Ubo(2); Ubo(nR)=Ubo(nR-1)
    open(newunit=u,file='fourd_bo_curve.dat',status='replace')
    write(u,'(A)') '# R U_BO (interior points only; end points are copies)'
    do i=1,nR; write(u,'(2ES24.14)') Rg(i),Ubo(i); end do
    close(u)
    call refine_bo_minimum(Rg,Ubo,nR,Req,Umin,kc,oa,oc,'_fourd')
    call solve_bo_vibrations(Rg,Ubo,nR,nst,ev,chi,'_fourd')
    write(*,'(A,F10.5,A,F10.3,A,F10.3,A)') 'BO: R_eq=',Req,'  harmonic ',oc,' cm^-1   BO omega_01=',(ev(2)-ev(1))*au_to_cm,' cm^-1'
    write(*,'(A,F10.1,A)') 'BO stage done in ',wall_seconds()-tstart,' s'
    call flush(6)

    ! 2. block LOBPCG. V=[X W P], AV=A*V, columns 1..k / k+1..2k / 2k+1..3k
    allocate(V(nn,k3),AV(nn,k3),T1(nn,k),T2(nn,k),G(k3,k3),Hs(k3,k3),lam(k3),rn(k))
    lwork=max(1,8*k3); allocate(wk(lwork))
    do c=1,k
      do j=1,nint
        do p=1,npts
          V((j-1)*npts+p,c)=chi(j+1,c)*phi0(p,j)
        end do
      end do
    end do
    deallocate(phi0)
    do c=1,k
      call fourd_apply(V(:,c),AV(:,c),nint,Rg,nR)
    end do
    ! initial Rayleigh-Ritz in span(X)
    call dgemm('T','N',k,k,nn,1.0_dp,V,nn,V,nn,0.0_dp,G,k3)
    call dgemm('T','N',k,k,nn,1.0_dp,V,nn,AV,nn,0.0_dp,Hs,k3)
    call dsygv(1,'V','U',k,Hs,k3,G,k3,lam,wk,lwork,info)
    if (info/=0) stop 'initial Rayleigh-Ritz failed in fourd_solve'
    call dgemm('N','N',nn,k,k,1.0_dp,V,nn,Hs,k3,0.0_dp,T1,nn)
    call dgemm('N','N',nn,k,k,1.0_dp,AV,nn,Hs,k3,0.0_dp,T2,nn)
    V(:,1:k)=T1; AV(:,1:k)=T2

    tol=env_real('FOURD_TOL',1.0e-5_dp); maxit=env_int('FOURD_MAXIT',400)
    V(:,2*k+1:3*k)=0.0_dp; AV(:,2*k+1:3*k)=0.0_dp
    m=2*k
    do it=1,maxit
      ! residuals R_i = A x_i - lam_i x_i -> W columns
      do c=1,k
        !$omp parallel do private(p)
        do p=1,nn
          V(p,k+c)=AV(p,c)-lam(c)*V(p,c)
        end do
        !$omp end parallel do
        sumsq=0.0_dp
        !$omp parallel do reduction(+:sumsq) private(p)
        do p=1,nn
          sumsq=sumsq+V(p,k+c)**2
        end do
        !$omp end parallel do
        rn(c)=sqrt(sumsq)
        nrm=sqrt(max(sumsq,1.0e-300_dp))
        !$omp parallel do private(p)
        do p=1,nn
          V(p,k+c)=V(p,k+c)/nrm
        end do
        !$omp end parallel do
      end do
      rnmax=maxval(rn)
      write(*,'(A,I4,A,*(ES20.12,1X))') 'LOBPCG it ',it,'  E=',(lam(c),c=1,k)
      write(*,'(A,I4,A,*(ES12.3,1X))')  '           it ',it,'  resid=',(rn(c),c=1,k)
      call flush(6)
      if (rnmax<tol) exit
      do c=1,k
        call fourd_apply(V(:,k+c),AV(:,k+c),nint,Rg,nR)
      end do
      m=3*k; if (it==1) m=2*k
      call dgemm('T','N',m,m,nn,1.0_dp,V,nn,V,nn,0.0_dp,G,k3)
      call dgemm('T','N',m,m,nn,1.0_dp,V,nn,AV,nn,0.0_dp,Hs,k3)
      call dsygv(1,'V','U',m,Hs,k3,G,k3,lam,wk,lwork,info)
      if (info/=0 .and. m==3*k) then
        ! P nearly dependent: drop it and redo this step with [X W]
        m=2*k
        call dgemm('T','N',m,m,nn,1.0_dp,V,nn,V,nn,0.0_dp,G,k3)
        call dgemm('T','N',m,m,nn,1.0_dp,V,nn,AV,nn,0.0_dp,Hs,k3)
        call dsygv(1,'V','U',m,Hs,k3,G,k3,lam,wk,lwork,info)
      end if
      if (info/=0) stop 'dsygv failed in LOBPCG'
      ! new P = W cW (+ P cP);  new X = X cX + new P   (same combination applied to A*vectors)
      call dgemm('N','N',nn,k,m-k,1.0_dp,V(1,k+1),nn,Hs(k+1,1),k3,0.0_dp,T1,nn)
      T2=T1
      call dgemm('N','N',nn,k,k,1.0_dp,V(1,1),nn,Hs(1,1),k3,1.0_dp,T2,nn)
      V(:,2*k+1:3*k)=T1
      V(:,1:k)=T2
      call dgemm('N','N',nn,k,m-k,1.0_dp,AV(1,k+1),nn,Hs(k+1,1),k3,0.0_dp,T1,nn)
      T2=T1
      call dgemm('N','N',nn,k,k,1.0_dp,AV(1,1),nn,Hs(1,1),k3,1.0_dp,T2,nn)
      AV(:,2*k+1:3*k)=T1
      AV(:,1:k)=T2
    end do

    ! 3. analysis
    write(*,'(A,F10.1,A)') '4D solve done in ',wall_seconds()-tstart,' s total'
    open(newunit=u,file='fourd_levels.dat',status='replace')
    write(u,'(A)') '# v E_4D(a.u.) DeltaE_4D(a.u.) DeltaE_4D(cm^-1) <R>_4D E_BO(a.u.) E_4D-E_BO(a.u.) E_4D-E_BO(cm^-1) final_resid'
    open(newunit=i,file='fourd_rhoR.dat',status='replace')
    write(i,'(A)') '# R then rho_v(R)=int|u_v|^2 dx dy dz, v=0..nst-1 (each integrates to 1 over R)'
    do c=1,k
      sumsq=sum(V(:,c)**2)
      V(:,c)=V(:,c)/sqrt(sumsq*wgt)
    end do
    if (present(keep)) then
      if (keep) then
        if (allocated(q4_X)) deallocate(q4_X,q4_E,q4_Rg)
        allocate(q4_X(nn,k),q4_E(k),q4_Rg(nR))
        q4_X=V(:,1:k); q4_E=lam(1:k); q4_Rg=Rg; q4_nR=nR; q4_nst=k
      end if
    end if
    Rav=0.0_dp
    do c=1,k
      Rav=0.0_dp
      do j=1,nint
        rho=0.0_dp
        do p=1,npts; rho=rho+V((j-1)*npts+p,c)**2; end do
        rho=rho*dvol
        Rav=Rav+Rg(j+1)*rho*hR
      end do
      write(u,'(I4,8ES24.14)') c-1,lam(c),lam(c)-lam(1),(lam(c)-lam(1))*au_to_cm,Rav,ev(c),lam(c)-ev(c),(lam(c)-ev(c))*au_to_cm,rn(c)
    end do
    close(u)
    do j=1,nint
      write(i,'(*(ES20.10,1X))') Rg(j+1),(dvol*sum(V((j-1)*npts+1:j*npts,c)**2),c=1,k)
    end do
    close(i)
    write(*,'(A,F12.4,A,F12.4,A)') '4D omega_01 = ',(lam(2)-lam(1))*au_to_cm,' cm^-1   BO omega_01 = ',(ev(2)-ev(1))*au_to_cm,' cm^-1'
    write(*,'(A,ES12.4,A)') '4D E_0 - BO E_0 = ',lam(1)-ev(1),' a.u.'
    deallocate(V,AV,T1,T2,G,Hs,lam,wk,rn,Rg,Ubo,ev,chi)
  end subroutine fourd_solve

  ! ---------------------------------------------------------------------------
  ! Fully quantum 4D time-dependent laser propagation (paper Eq. TD4D):
  !     i d/dt u(R,x,y,z,t) = [ -1/M d^2/dR^2 + H_e(R) + 1/R - kappa E(t) z ] u
  ! Short-iterative Lanczos propagator on H(t+dt/2) (second-order midpoint Magnus).
  ! ---------------------------------------------------------------------------
  subroutine apply_hc(vec,out)
    ! complex Hamiltonian, ghost zones of wf stay zero so only the interior is rewritten
    complex(dp), intent(in) :: vec(npts)
    complex(dp), intent(out):: out(npts)
    real(dp), parameter :: c0=-205.0_dp/72.0_dp, c1=8.0_dp/5.0_dp, c2=-1.0_dp/5.0_dp, &
                           c3=8.0_dp/315.0_dp, c4=-1.0_dp/560.0_dp
    integer :: i,j,k,p
    complex(dp) :: lx,ly,lz
    if (.not.wf_ready) then
      wf=(0.0_dp,0.0_dp); wf_ready=.true.
    end if
    !$omp parallel do collapse(3) private(i,j,k)
    do i=1,nx
      do j=1,ny
        do k=1,nz
          wf(i,j,k)=vec(idx(i,j,k))
        end do
      end do
    end do
    !$omp end parallel do
    !$omp parallel do collapse(3) private(i,j,k,p,lx,ly,lz)
    do i=1,nx
      do j=1,ny
        do k=1,nz
          p=idx(i,j,k)
          lx=(c0*wf(i,j,k)+c1*(wf(i+1,j,k)+wf(i-1,j,k))+c2*(wf(i+2,j,k)+wf(i-2,j,k)) &
             +c3*(wf(i+3,j,k)+wf(i-3,j,k))+c4*(wf(i+4,j,k)+wf(i-4,j,k)))/dx**2
          ly=(c0*wf(i,j,k)+c1*(wf(i,j+1,k)+wf(i,j-1,k))+c2*(wf(i,j+2,k)+wf(i,j-2,k)) &
             +c3*(wf(i,j+3,k)+wf(i,j-3,k))+c4*(wf(i,j+4,k)+wf(i,j-4,k)))/dy**2
          lz=(c0*wf(i,j,k)+c1*(wf(i,j,k+1)+wf(i,j,k-1))+c2*(wf(i,j,k+2)+wf(i,j,k-2)) &
             +c3*(wf(i,j,k+3)+wf(i,j,k-3))+c4*(wf(i,j,k+4)+wf(i,j,k-4)))/dz**2
          out(p)=-0.5_dp*(lx+ly+lz)+pot(p)*vec(p)
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine apply_hc

  subroutine fourd_apply_c(u,Au,nint,Rg,nR)
    ! complex version of fourd_apply; pot (and so the laser term) comes from build_potential_R with efield_now
    integer, intent(in) :: nint,nR
    complex(dp), intent(in) :: u(npts,nint)
    real(dp), intent(in) :: Rg(nR)
    complex(dp), intent(out):: Au(npts,nint)
    integer :: j,p
    real(dp) :: R,rk,cdiag
    rk=1.0_dp/(M_proton*(Rg(2)-Rg(1))**2)
    do j=1,nint
      R=Rg(j+1)
      call build_potential_R(R)
      call apply_hc(u(:,j),Au(:,j))
      cdiag=vnn(R)+2.0_dp*rk
      !$omp parallel do private(p)
      do p=1,npts
        Au(p,j)=Au(p,j)+cdiag*u(p,j)
        if (j>1)    Au(p,j)=Au(p,j)-rk*u(p,j-1)
        if (j<nint) Au(p,j)=Au(p,j)-rk*u(p,j+1)
      end do
      !$omp end parallel do
    end do
  end subroutine fourd_apply_c

  function dot4(a,b,n) result(v)
    integer, intent(in) :: n
    complex(dp), intent(in) :: a(n),b(n)
    complex(dp) :: v,tmp
    integer :: p
    tmp=(0.0_dp,0.0_dp)
    !$omp parallel do reduction(+:tmp) private(p)
    do p=1,n
      tmp=tmp+conjg(a(p))*b(p)
    end do
    !$omp end parallel do
    v=tmp
  end function dot4

  subroutine lanczos4d(u,dt,mmax,nint,Rg,nR)
    ! u <- exp(-i H dt) u with H the current 4D Hamiltonian (efield_now fixed during the step).
    ! Two-pass scheme: Krylov vectors are regenerated in the second pass instead of stored.
    integer, intent(in) :: mmax,nint,nR
    real(dp), intent(in) :: dt,Rg(nR)
    complex(dp), intent(inout) :: u(npts*nint)
    real(dp), allocatable :: alpha(:),beta(:),T(:,:),eval(:),work(:)
    complex(dp), allocatable :: y(:)
    integer :: j,k,p,info,lwork,mused,nn
    real(dp) :: b,nrm
    external dsyev
    nn=npts*nint
    if (.not.allocated(l4_q)) allocate(l4_q(nn),l4_qprev(nn),l4_w(nn),l4_out(nn))
    nrm=sqrt(real(dot4(u,u,nn),dp)); if (nrm<=1.0e-30_dp) stop 'zero 4D state in Lanczos'
    allocate(alpha(mmax),beta(mmax),T(mmax,mmax),eval(mmax),y(mmax))
    l4_qprev=(0.0_dp,0.0_dp)
    !$omp parallel do private(p)
    do p=1,nn
      l4_q(p)=u(p)/nrm
    end do
    !$omp end parallel do
    beta=0.0_dp; mused=mmax
    do j=1,mmax
      call fourd_apply_c(l4_q,l4_w,nint,Rg,nR)
      if (j>1) then
        !$omp parallel do private(p)
        do p=1,nn
          l4_w(p)=l4_w(p)-beta(j-1)*l4_qprev(p)
        end do
        !$omp end parallel do
      end if
      alpha(j)=real(dot4(l4_q,l4_w,nn),dp)
      !$omp parallel do private(p)
      do p=1,nn
        l4_w(p)=l4_w(p)-alpha(j)*l4_q(p)
      end do
      !$omp end parallel do
      b=sqrt(max(real(dot4(l4_w,l4_w,nn),dp),0.0_dp))
      beta(j)=b
      if (b<1.0e-13_dp .or. j==mmax) then
        mused=j; exit
      end if
      !$omp parallel do private(p)
      do p=1,nn
        l4_qprev(p)=l4_q(p)
        l4_q(p)=l4_w(p)/b
      end do
      !$omp end parallel do
    end do
    T=0.0_dp
    do j=1,mused
      T(j,j)=alpha(j)
      if (j<mused) then; T(j,j+1)=beta(j); T(j+1,j)=beta(j); end if
    end do
    lwork=max(1,3*mused-1); allocate(work(lwork))
    call dsyev('V','U',mused,T,mmax,eval,work,lwork,info)
    if (info/=0) stop 'DSYEV failed in 4D Lanczos'
    y=(0.0_dp,0.0_dp)
    do k=1,mused
      do j=1,mused
        y(j)=y(j)+T(j,k)*exp(-zi*dt*eval(k))*T(1,k)
      end do
    end do
    ! second pass
    l4_out=(0.0_dp,0.0_dp); l4_qprev=(0.0_dp,0.0_dp)
    !$omp parallel do private(p)
    do p=1,nn
      l4_q(p)=u(p)/nrm
    end do
    !$omp end parallel do
    do j=1,mused
      !$omp parallel do private(p)
      do p=1,nn
        l4_out(p)=l4_out(p)+nrm*y(j)*l4_q(p)
      end do
      !$omp end parallel do
      if (j<mused) then
        call fourd_apply_c(l4_q,l4_w,nint,Rg,nR)
        !$omp parallel do private(p)
        do p=1,nn
          l4_w(p)=l4_w(p)-alpha(j)*l4_q(p)
          if (j>1) l4_w(p)=l4_w(p)-beta(j-1)*l4_qprev(p)
        end do
        !$omp end parallel do
        !$omp parallel do private(p)
        do p=1,nn
          l4_qprev(p)=l4_q(p)
          l4_q(p)=l4_w(p)/beta(j)
        end do
        !$omp end parallel do
      end if
    end do
    u=l4_out
    deallocate(alpha,beta,T,eval,work,y)
  end subroutine lanczos4d

  subroutine write_q4_states(fname)
    character(len=*), intent(in) :: fname
    integer :: u
    open(newunit=u,file=trim(fname)//'.tmp',form='unformatted',access='stream',status='replace',action='write')
    write(u) 20260931, npts, nx, ny, nz, q4_nR, q4_nst
    write(u) ne_soft,hx,hy,hz
    write(u) q4_Rg, q4_E
    write(u) q4_X
    close(u)
    call execute_command_line('mv -f '//trim(fname)//'.tmp '//trim(fname),wait=.true.)
  end subroutine write_q4_states

  logical function read_q4_states(fname,nR,nst) result(ok)
    character(len=*), intent(in) :: fname
    integer, intent(in) :: nR,nst
    integer :: u,magic,np,nx0,ny0,nz0,nR0,ns0
    real(dp) :: soft0,hx0,hy0,hz0
    logical :: ex
    ok=.false.
    inquire(file=trim(fname),exist=ex)
    if (.not.ex) return
    open(newunit=u,file=trim(fname),form='unformatted',access='stream',status='old',action='read')
    read(u) magic,np,nx0,ny0,nz0,nR0,ns0
    read(u) soft0,hx0,hy0,hz0
    if (magic/=20260931 .or. np/=npts .or. nx0/=nx .or. ny0/=ny .or. nz0/=nz .or. nR0/=nR .or. ns0/=nst &
        .or. abs(soft0-ne_soft)>1.0e-14_dp .or. abs(hx0-hx)+abs(hy0-hy)+abs(hz0-hz)>1.0e-12_dp) then
      write(*,'(A)') 'ERROR: fourd_states.bin does not match the current grid/R grid; remove it to recompute'
      stop 'fourd_states mismatch'
    end if
    if (allocated(q4_X)) deallocate(q4_X,q4_E,q4_Rg)
    allocate(q4_Rg(nR),q4_E(nst),q4_X(npts*(nR-2),nst))
    read(u) q4_Rg, q4_E
    read(u) q4_X
    close(u)
    q4_nR=nR; q4_nst=nst
    ok=.true.
  end function read_q4_states

  ! ---------------------------------------------------------------------------
  ! 4D time-dependent run driver (restartable, same env variables as the Ehrenfest modes plus
  !   FOURD_RMIN FOURD_RMAX FOURD_NR FOURD_NST FOURD_TOL FOURD_MAXIT  (stationary stage, cached in fourd_states.bin)
  !   FOURD_RMASKW  width of the absorbing mask at large R (dissociation flux, bohr, default 1.5)
  !   FOURD_RD      dissociation threshold R_d for P(R>R_d) (bohr)
  !   EH_NOUT       output every EH_NOUT steps;  EH_MASKW  electron edge mask width)
  ! Output chunks: fourd_td_<n>.dat (observables) and fourd_rho_<n>.dat (rho(R,t) rows);
  ! checkpoint fourd_td.chk; marker fourd_td.done.
  ! ---------------------------------------------------------------------------
  subroutine run_fourd_td()
    integer :: nR,nst,nint,nn,j,p,n,n0,nt,mkry,ckpt,nout,nchunk,ib,u,v,r0,c
    real(dp) :: Rmin,Rmax,hR,dt,e0f,wl,ncyc,phase,tdel,maskw,rmaskw,Rd,walllim,t_start,t_chunk,t,wgt
    real(dp) :: s0,s1,s2,loss_e,loss_R,tnorm,Rav,R2av,Pd,dip,rj
    real(dp), allocatable :: Rg(:),Rmask(:),obs(:,:),rhob(:,:),rho(:)
    complex(dp), allocatable :: uu(:)
    complex(dp) :: ov
    logical :: finished,restarted,stop_wall,lastrec
    character(len=64) :: fn
    integer :: nobs,magic,np0,nr0,ns0,nn0,ios
    real(dp) :: dt0

    t_start=wall_seconds()
    Rmin=env_real('FOURD_RMIN',1.0_dp); Rmax=env_real('FOURD_RMAX',9.0_dp)
    nR=env_int('FOURD_NR',81); nst=env_int('FOURD_NST',4)
    dt=env_real('EH_DT',0.1_dp); nt=env_int('EH_NT',1000); mkry=env_int('EH_MKRYLOV',8)
    ckpt=env_int('EH_CKPT',500); nout=env_int('EH_NOUT',20); walllim=env_real('EH_WALL',1.0e30_dp)
    e0f=env_real('LASER_E0',0.04_dp); wl=env_real('LASER_OMEGA',0.057_dp); ncyc=env_real('LASER_NCYC',6.0_dp)
    phase=env_real('LASER_PHASE',0.0_dp); tdel=env_real('LASER_T0',0.0_dp)
    call set_laser_angle()
    maskw=env_real('EH_MASKW',1.5_dp); rmaskw=env_real('FOURD_RMASKW',1.5_dp); Rd=env_real('FOURD_RD',5.0_dp)
    hR=(Rmax-Rmin)/real(nR-1,dp); nint=nR-2; nn=npts*nint; wgt=dvol*hR
    nobs=9+nst

    inquire(file='fourd_td.done',exist=finished)
    if (finished) then
      write(*,'(A)') 'fourd_td.done exists: run already complete, nothing to do'
      return
    end if

    ! stationary 4D states (initial state and population projectors)
    if (.not.read_q4_states('fourd_states.bin',nR,nst)) then
      call fourd_solve(Rmin,Rmax,nR,nst,.true.)
      call write_q4_states('fourd_states.bin')
      write(*,'(A)') 'stationary 4D states written to fourd_states.bin'
    else
      write(*,'(A)') 'stationary 4D states read from fourd_states.bin'
    end if
    allocate(Rg(nR),Rmask(nint),uu(nn),rho(nint))
    Rg=q4_Rg
    do j=1,nint
      Rmask(j)=exp(-dt*cap_rate(Rmax-Rg(j+1),rmaskw,env_real('MASK_GAMMA',3.0_dp)))
    end do
    call build_emask(maskw,dt)
    efield_now=0.0_dp

    ! restart?
    restarted=.false.
    inquire(file='fourd_td.chk',exist=finished)
    if (finished) then
      open(newunit=u,file='fourd_td.chk',form='unformatted',access='stream',status='old',action='read')
      read(u) magic,np0,nr0,ns0,nn0,n0
      read(u) dt0,loss_e,loss_R
      if (magic/=20260932 .or. np0/=npts .or. nr0/=nR .or. nn0/=nn .or. abs(dt0-dt)>1.0e-14_dp) &
        stop 'fourd_td.chk does not match current setup; remove it to start over'
      read(u) uu
      close(u)
      restarted=.true.
      write(*,'(A,I0,A,F10.3)') 'RESTART 4D TD: next step ',n0,'  t=',real(n0-1,dp)*dt
    else
      !$omp parallel do private(p)
      do p=1,nn
        uu(p)=cmplx(q4_X(p,1),0.0_dp,dp)
      end do
      !$omp end parallel do
      n0=1; loss_e=0.0_dp; loss_R=0.0_dp
    end if
    write(*,'(A,I0,A,I0,A,I0,A,ES9.2,A,I0)') '4D TD: R points ',nR,'  unknowns ',nn,'  steps ',nt,'  dt=',dt,'  krylov ',mkry
    write(*,'(A,F8.4,A,F8.5,A,F6.2,A,F8.2,A)') 'laser E0=',e0f,' omega=',wl,' cycles=',ncyc,' start t=',tdel,'  (sin^2 envelope)'
    call flush(6)

    allocate(obs(nobs,ckpt/max(nout,1)+3),rhob(nint+1,ckpt/max(nout,1)+3))
    nchunk=n0; ib=0; t_chunk=wall_seconds()
    do n=n0,nt+1
      t=real(n-1,dp)*dt
      lastrec=(n==nt+1)     ! extra pass: record the final state, nothing is propagated
      if (mod(n-1,max(nout,1))==0 .or. lastrec) then
        ! observables of the current state
        do j=1,nint
          rj=0.0_dp
          !$omp parallel do reduction(+:rj) private(p)
          do p=1,npts
            rj=rj+real(conjg(uu((j-1)*npts+p))*uu((j-1)*npts+p),dp)
          end do
          !$omp end parallel do
          rho(j)=rj*dvol
        end do
        tnorm=sum(rho)*hR
        Rav=sum(Rg(2:nR-1)*rho)*hR; R2av=sum(Rg(2:nR-1)**2*rho)*hR
        Pd=0.0_dp
        do j=1,nint
          if (Rg(j+1)>Rd) Pd=Pd+rho(j)*hR
        end do
        dip=0.0_dp
        do j=1,nint
          rj=0.0_dp
          !$omp parallel do reduction(+:rj) private(p)
          do p=1,npts
            rj=rj+(gz(p)*laser_cos+gx(p)*laser_sin)*real(conjg(uu((j-1)*npts+p))*uu((j-1)*npts+p),dp)
          end do
          !$omp end parallel do
          dip=dip+rj
        end do
        dip=dip*dvol*hR
        ib=ib+1
        obs(1:9,ib)=(/real(n,dp),t,tnorm,loss_e,loss_R,Rav/max(tnorm,1.0e-300_dp), &
                      sqrt(max(R2av/max(tnorm,1.0e-300_dp)-(Rav/max(tnorm,1.0e-300_dp))**2,0.0_dp)),Pd,dip/)
        do v=1,nst
          ov=(0.0_dp,0.0_dp)
          !$omp parallel do reduction(+:ov) private(p)
          do p=1,nn
            ov=ov+q4_X(p,v)*uu(p)
          end do
          !$omp end parallel do
          obs(9+v,ib)=abs(ov*wgt)**2
        end do
        rhob(1,ib)=t; rhob(2:nint+1,ib)=rho
      end if

      if (.not.lastrec) then
      efield_now=laser_field(t+0.5_dp*dt,e0f,wl,ncyc,phase,tdel)
      call lanczos4d(uu,dt,mkry,nint,Rg,nR)
      efield_now=0.0_dp
      ! absorbing masks: electron edges (ionization) then large R (dissociation)
      s0=0.0_dp; s1=0.0_dp; s2=0.0_dp
      !$omp parallel do reduction(+:s0,s1) private(j,p)
      do j=1,nint
        do p=1,npts
          s0=s0+real(conjg(uu((j-1)*npts+p))*uu((j-1)*npts+p),dp)
          uu((j-1)*npts+p)=uu((j-1)*npts+p)*emask(p)
          s1=s1+real(conjg(uu((j-1)*npts+p))*uu((j-1)*npts+p),dp)
        end do
      end do
      !$omp end parallel do
      !$omp parallel do reduction(+:s2) private(j,p)
      do j=1,nint
        do p=1,npts
          uu((j-1)*npts+p)=uu((j-1)*npts+p)*Rmask(j)
          s2=s2+real(conjg(uu((j-1)*npts+p))*uu((j-1)*npts+p),dp)
        end do
      end do
      !$omp end parallel do
      loss_e=loss_e+wgt*(s0-s1); loss_R=loss_R+wgt*(s1-s2)
      end if

      stop_wall=(wall_seconds()-t_start>walllim)
      if (mod(n,ckpt)==0 .or. lastrec .or. stop_wall) then
        write(fn,'(A,I0,A)') 'fourd_td_',nchunk,'.dat'
        open(newunit=u,file=trim(fn),status='replace',action='write')
        write(u,'(A,I0,A)') '# n t norm loss_electron loss_R <R> sigma_R P(R>Rd) <z> P_0..P_',nst-1,' (populations of the stationary 4D states)'
        do c=1,ib
          write(u,'(F10.0,*(ES22.14))') obs(:,c)
        end do
        close(u)
        write(fn,'(A,I0,A)') 'fourd_rho_',nchunk,'.dat'
        open(newunit=u,file=trim(fn),status='replace',action='write')
        write(u,'(A)') '# t  rho(R_j,t) for the interior R points (see fourd_bo_curve.dat for R_j)'
        do c=1,ib
          write(u,'(*(ES20.10))') rhob(:,c)
        end do
        close(u)
        open(newunit=u,file='fourd_td.chk.tmp',form='unformatted',access='stream',status='replace',action='write')
        write(u) 20260932,npts,nR,nst,nn,n+1
        write(u) dt,loss_e,loss_R
        write(u) uu
        close(u)
        call execute_command_line('mv -f fourd_td.chk.tmp fourd_td.chk',wait=.true.)
        write(*,'(A,I0,A,F10.3,A,F8.5,A,F8.5,A,F8.5,A,F8.3,A)') 'checkpoint step ',n,'  t=',t+dt,'  norm=',wgt*s2,'  lossE=',loss_e, &
          '  lossR=',loss_R,'  (',(wall_seconds()-t_chunk)/real(max(n-nchunk+1,1),dp),' s/step)'
        call flush(6)
        nchunk=n+1; ib=0; t_chunk=wall_seconds()
        if (lastrec) then
          open(newunit=u,file='fourd_td.done',status='replace'); write(u,'(A,I0)') 'completed step ',nt; close(u)
          exit
        end if
        if (stop_wall) then
          write(*,'(A)') 'STOPPED_FOR_WALLTIME: checkpoint written, resubmit to continue'
          exit
        end if
      end if
    end do
    deallocate(obs,rhob,uu,Rg,Rmask,rho)
  end subroutine run_fourd_td

  subroutine run_erf_calib()
    ! Single hydrogen atom on the grid: scan rc/h and the nucleus offset (fractions of the spacing).
    ! Smoothing can only raise E, so this shows the grid error of bare Coulomb and the egg-box amplitude
    ! (E at different offsets) as a function of rc.  Columns: rc/h, E(0)+.5, E(h/4)+.5, E(h/2)+.5, spread.
    real(dp) :: E0,E1,E2,hh
    real(dp), parameter :: fr(9)=(/0.05_dp,0.25_dp,0.5_dp,0.75_dp,1.0_dp,1.25_dp,1.5_dp,2.0_dp,3.0_dp/)
    integer :: k
    pot_kind=1; single_center=.true.
    hh=dz
    write(*,'(A)')'  rc/h        rc      E(0)+.5      E(h/4)+.5    E(h/2)+.5    spread'
    do k=1,size(fr)
      rc_erf=fr(k)*hh
      call h_energy(0.0_dp,E0)
      call h_energy(0.5_dp*hh,E1)      ! R=2*shift -> nucleus at z=shift
      call h_energy(1.0_dp*hh,E2)
      write(*,'(F6.3,F11.5,4ES13.4)') fr(k),rc_erf,E0+0.5_dp,E1+0.5_dp,E2+0.5_dp,maxval((/E0,E1,E2/))-minval((/E0,E1,E2/))
    end do
  end subroutine run_erf_calib

  subroutine h_energy(R,E)
    real(dp), intent(in) :: R
    real(dp), intent(out) :: E
    call ground_state(R,gs_maxiter,gs_tol,E)
  end subroutine h_energy

end module h2plus_sim

program h2plus
  use h2plus_sim
  implicit none
  integer,parameter::nR=161,nstates=6
  real(dp),parameter::Rmin=0.8_dp,Rmax=8.0_dp
  real(dp),parameter::R_force_test=1.9_dp   ! bohr
  real(dp),allocatable::Rg(:),Ub(:),ev(:),chi(:,:)
  real(dp)::Req,Umin,k,oa,oc
  character(len=32)::mode
  integer::narg
  integer::nz_env,envst
  real(dp)::hz_env
  character(len=64)::envbuf

  mode='baseline'
  narg=command_argument_count()
  if(narg>=1) call get_command_argument(1,mode)

  write(*,'(A)')'H2+ fixed-axis simulation (BO + validation + dynamics)'
  write(*,'(A,A)')'mode = ',trim(mode)
  write(*,'(A,I0)')'OpenMP max threads = ',omp_get_max_threads()
  write(*,'(A,L1)')'soften nuclear repulsion = ',soften_nn

  ! Grid from the environment (defaults = original 250 x 250 x 250, half-box 6.225 bohr, h=0.05):
  !   H2P_NX H2P_NY H2P_NZ   points per axis (z is the bond axis)
  !   H2P_HX H2P_HY H2P_HZ   half-box per axis (bohr)
  !   H2P_SOFT               soft-core length of the electron-nucleus attraction
  nz_env=env_int('H2P_NZ',250); hz_env=env_real('H2P_HZ',6.225_dp)
  ne_soft=env_real('H2P_SOFT',ne_soft)
  rc_erf=env_real('H2P_RC',rc_erf)
  if (env_int('H2P_ERF',0)==1) then
    pot_kind=1
    write(*,'(A,F10.6)')'electron-nucleus potential: erf(r/rc)/r, rc = ',rc_erf
  end if
  write(*,'(A,I0,A,I0,A,I0,A,F8.3,A,F8.3,A,F8.3,A,F8.5)')'grid: ',env_int('H2P_NX',250),' x ',env_int('H2P_NY',250),' x ',nz_env, &
       '  half-box ',env_real('H2P_HX',6.225_dp),' ',env_real('H2P_HY',6.225_dp),' ',hz_env,'  soft-core ',ne_soft
  call configure_grid(env_int('H2P_NX',250),env_int('H2P_NY',250),nz_env,env_real('H2P_HX',6.225_dp),env_real('H2P_HY',6.225_dp),hz_env)
  write(*,'(A,3F9.5)')'grid spacing dx dy dz = ',dx,dy,dz

  ! Modes that do not need the full baseline BO curve
  if (trim(mode)=='erf-calib') then
    call run_erf_calib()
    call destroy_grid()
    stop
  end if
  if (trim(mode)=='ehrenfest' .or. trim(mode)=='ehrenfest-laser') then
    call run_ehrenfest_prod(trim(mode)=='ehrenfest-laser')
    call destroy_grid()
    stop
  else if (trim(mode)=='bomd' .or. trim(mode)=='bomd-laser') then
    call run_bomd(trim(mode)=='bomd-laser')
    call destroy_grid()
    stop
  else if (trim(mode)=='fourd-td') then
    call run_fourd_td()
    call destroy_grid()
    stop
  else if (trim(mode)=='fourd') then
    call fourd_solve(env_real('FOURD_RMIN',1.2_dp),env_real('FOURD_RMAX',3.6_dp),env_int('FOURD_NR',61),env_int('FOURD_NST',3))
    call destroy_grid()
    stop
  end if

  allocate(Rg(nR),Ub(nR),ev(nstates),chi(nR,nstates))

  ! Baseline BO calculation is shared by all dynamics modes.
  call compute_bo_curve(Rmin,Rmax,nR,Rg,Ub,'bo_curve.dat')
  call refine_bo_minimum(Rg,Ub,nR,Req,Umin,k,oa,oc)
  call solve_bo_vibrations(Rg,Ub,nR,nstates,ev,chi)

  write(*,'(A,F14.8)')'Refined R_eq = ',Req
  write(*,'(A,ES18.10)')'U_min = ',Umin
  write(*,'(A,F14.4,A)')'Harmonic frequency = ',oc,' cm^-1'
  write(*,'(A,F14.4,A)')'BO omega_01 = ',(ev(2)-ev(1))*au_to_cm,' cm^-1'

  ! Force validation away from the minimum (F ~ 1e-2 there); R_eq is a poor
  ! test point because F_HF ~ 0 and any relative error is meaningless.
  call force_step_convergence(R_force_test)

  select case(trim(mode))
  case('baseline')
    continue
  case('bo-dynamics')
    call run_bo_trajectory(Rg,Ub,nR,Req,0.05_dp,0.20_dp,6000)
  case('ehrenfest')
    call run_ehrenfest_prod(.false.)
  case('convergence')
    call electronic_grid_convergence(Req)
    call bo_rgrid_convergence(Rmin,Rmax)
  case('all')
    call run_bo_trajectory(Rg,Ub,nR,Req,0.05_dp,0.20_dp,6000)
    call run_ehrenfest_prod(.false.)
    call electronic_grid_convergence(Req)
    call bo_rgrid_convergence(Rmin,Rmax)
  case default
    write(*,'(A)')'Unknown mode. Use: baseline | bo-dynamics | ehrenfest | ehrenfest-laser | bomd | bomd-laser | fourd | fourd-td | convergence | all'
  end select

  write(*,'(A)')'Outputs include:'
  write(*,'(A)')'  bo_curve.dat'
  write(*,'(A)')'  bo_vibrational_levels.dat'
  write(*,'(A)')'  bo_vibrational_wavefunctions.dat'
  write(*,'(A)')'  force_step_convergence_R1.900.dat, bo_minimum_fit.dat'
  write(*,'(A)')'Additional mode-dependent outputs are documented in README_h2plus_update.txt'

  deallocate(Rg,Ub,ev,chi)
  call destroy_grid()
end program h2plus
