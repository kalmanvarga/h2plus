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

contains

  pure integer function idx(i,j,k) result(p)
    integer, intent(in) :: i,j,k
    p = ((i-1)*ny + (j-1))*nz + k
  end function idx

  subroutine destroy_grid()
    if (allocated(gx)) deallocate(gx,gy,gz,pot,psi,wf)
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

  subroutine build_potential_R(R)
    real(dp), intent(in) :: R
    integer :: p
    real(dp) :: r1sq,r2sq,z
    !$omp parallel do private(p,r1sq,r2sq,z)
    do p=1,npts
      z=gz(p)
      r1sq=gx(p)**2+gy(p)**2+(z-0.5_dp*R)**2
      r2sq=gx(p)**2+gy(p)**2+(z+0.5_dp*R)**2
      pot(p)=-1.0_dp/sqrt(ne_soft**2+r1sq)-1.0_dp/sqrt(ne_soft**2+r2sq)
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
      sm=ne_soft**2+gx(p)**2+gy(p)**2+qm**2
      sp=ne_soft**2+gx(p)**2+gy(p)**2+qp**2
      dV=-qm/(2.0_dp*sm**1.5_dp)+qp/(2.0_dp*sp**1.5_dp)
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
    complex(dp),allocatable::qprev(:),q(:),w(:),qnext(:),psiout(:)
    real(dp),allocatable::alpha(:),beta(:),T(:,:),eval(:),work(:)
    complex(dp),allocatable::y(:)
    integer::j,k,info,lwork,mused,p
    real(dp)::b,nrm
    external dsyev

    call build_potential_R(R)
    nrm=sqrt(norm2_vec(psi)); if(nrm<=1e-30_dp) stop 'zero psi in Lanczos'
    allocate(qprev(npts),q(npts),w(npts),qnext(npts),psiout(npts))
    allocate(alpha(mmax),beta(mmax),T(mmax,mmax),eval(mmax),y(mmax))
    qprev=(0.0_dp,0.0_dp); q=psi/nrm; beta=0.0_dp; mused=mmax

    do j=1,mmax
      call apply_hamiltonian(q,w)
      if(j>1) w=w-beta(j-1)*qprev
      alpha(j)=real(dotc(q,w),dp)
      w=w-alpha(j)*q
      b=sqrt(max(real(dotc(w,w),dp),0.0_dp))
      beta(j)=b
      if(b<1e-13_dp .or. j==mmax) then
        mused=j; exit
      end if
      qprev=q; q=w/b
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
    psiout=(0.0_dp,0.0_dp); qprev=(0.0_dp,0.0_dp); q=psi/nrm
    do j=1,mused
      !$omp parallel do private(p)
      do p=1,npts
        psiout(p)=psiout(p)+nrm*y(j)*q(p)
      end do
      !$omp end parallel do
      if(j<mused) then
        call apply_hamiltonian(q,w)
        if(j>1) w=w-beta(j-1)*qprev
        w=w-alpha(j)*q
        qnext=w/beta(j)
        qprev=q; q=qnext
      end if
    end do
    psi=psiout
    deallocate(qprev,q,w,qnext,psiout,alpha,beta,T,eval,work,y)
  end subroutine lanczos_propagate

  subroutine run_ehrenfest(Req,deltaR,dt,nt,mkrylov)
    real(dp),intent(in)::Req,deltaR,dt
    integer,intent(in)::nt,mkrylov
    integer::n,u
    real(dp)::R,v,a,F,t,ee,Etot,E0,normpsi,Rold,Rmid
    R=Req+deltaR; v=0.0_dp
    call initialize_gaussian(); call ground_state(R,gs_maxiter,gs_tol,ee)
    call hf_force_current(R,F); a=F/mu_nuc
    call electronic_expectation_energy(R,ee)
    E0=0.5_dp*mu_nuc*v*v+ee+vnn(R)
    open(newunit=u,file='ehrenfest_trajectory.dat',status='replace')
    write(u,'(A)')'# t R v F norm electronic_E total_E energy_drift'
    do n=1,nt
      t=real(n-1,dp)*dt
      normpsi=norm2_vec(psi)
      call electronic_expectation_energy(R,ee)
      Etot=0.5_dp*mu_nuc*v*v+ee+vnn(R)
      write(u,'(8ES24.14)')t,R,v,F,normpsi,ee,Etot,Etot-E0

      ! velocity-Verlet nuclei + midpoint-style electronic propagation
      v=v+0.5_dp*dt*a
      Rold=R
      R=R+dt*v
      Rmid=0.5_dp*(Rold+R)
      call lanczos_propagate(Rmid,dt,mkrylov)
      call build_potential_R(R)
      call hf_force_current(R,F); a=F/mu_nuc
      v=v+0.5_dp*dt*a
    end do
    close(u)
  end subroutine run_ehrenfest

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

  ! Optional elongated box along the bond (z): H2P_NZ, H2P_HZ environment variables.
  ! Default (unset) is the original 250^3 grid, half-box 6.225 bohr, spacing 0.05 bohr.
  nz_env=250; hz_env=6.225_dp
  call get_environment_variable('H2P_NZ',envbuf,status=envst)
  if (envst==0) read(envbuf,*) nz_env
  call get_environment_variable('H2P_HZ',envbuf,status=envst)
  if (envst==0) read(envbuf,*) hz_env
  write(*,'(A,I0,A,F8.3,A,F8.5)')'grid: 250 x 250 x ',nz_env,'  half-box z = ',hz_env,'  hz = ',2.0_dp*hz_env/real(nz_env-1,dp)
  call configure_grid(250,250,nz_env,6.225_dp,6.225_dp,hz_env)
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
    call run_ehrenfest(Req,0.02_dp,0.05_dp,2000,8)
  case('convergence')
    call electronic_grid_convergence(Req)
    call bo_rgrid_convergence(Rmin,Rmax)
  case('all')
    call run_bo_trajectory(Rg,Ub,nR,Req,0.05_dp,0.20_dp,6000)
    call run_ehrenfest(Req,0.02_dp,0.05_dp,2000,8)
    call electronic_grid_convergence(Req)
    call bo_rgrid_convergence(Rmin,Rmax)
  case default
    write(*,'(A)')'Unknown mode. Use: baseline | bo-dynamics | ehrenfest | convergence | all'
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
