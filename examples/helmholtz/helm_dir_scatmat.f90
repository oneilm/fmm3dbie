program helm_dir_scatmat

  use iso_fortran_env
  
  implicit real *8 (a-h,o-z) 
  implicit integer *8 (i-n)
  real *8, allocatable :: srcvals(:,:),srccoefs(:,:)
  real *8, allocatable :: wts(:)
  character *100 fname
  integer *8 ipars(2)

  integer *8, allocatable :: norders(:),ixyzs(:),iptype(:)

  real *8 xyz_out(3), xyz_in(3)
  real *8 xyz_src(3), xyz_targ(3)
  complex *16, allocatable :: sigma(:),rhs(:)
  complex *16 zk
  real *8, allocatable :: errs(:)
  real *8 eps_gmres
  complex * 16 zpars(3)
  integer *8 numit,niter

  real(real64) :: pc0(3), pvec(3), origin(3)
  real(real64), allocatable :: proxy(:,:), testpts(:,:)
  real(real64), allocatable :: whts(:), normals(:,:)
  real(real64), allocatable :: spectrum(:)

  complex(real64), allocatable :: u2(:,:), dudn2(:,:)
  complex(real64), allocatable :: scatmat(:,:)
  complex(real64), allocatable :: umat(:,:), vtmat(:,:)
  
  !real(real64), allocatable :: xyz_out(:,:), xyz_src(:,:)
  !complex(real64), allocatable :: sigma(:,:),rhs(:,:)

  
  integer *8 ipatch_id
  real *8 uvs_targ(2)

  logical isout0,isout1

  complex *16 pot,potex,ztmp,ima
  real *8 c0(3)
  integer *8 int8_0,int8_1,int8_3
  integer *8 nuv(2)
  character *100, igeom

  data ima/(0.0d0,1.0d0)/


  call prini(6,13)

  int8_0 = 0
  int8_1 = 1
  int8_3 = 3
  done = 1
  pi = atan(done)*4

  norder = 4 

  
  ! patch type, iptype0 = 1, for triangles with RV nodes
  !                     = 11, for quadrangles with GL nodes
  !                     = 12, for quadrangles with Cheb nodes      
  iptype0 = 1
  igeom = 'sphere'
  !igeom = 'stellarator'
  

  if (trim(igeom).eq.'sphere') then
     a = 1
     na = 8
     c0(1) = .5d0
     c0(2) = -.3d0
     c0(3) = .4d0
     call get_sphere_npat_mem(a, na, c0, norder, iptype0,  &
          npatches, npts)

     allocate(srcvals(12,npts), srccoefs(9,npts))
     allocate(ixyzs(npatches+1), iptype(npatches))
     allocate(norders(npatches))

     call get_sphere_npat(a, na, c0, norder, iptype0, &
          npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals)

     ! construct a proxy surface surrounding the object
     pc0(1) = c0(1) + .3d0
     pc0(2) = c0(2) - .2d0
     pc0(3) = c0(3) + .1d0
     prad = a*2.5d0
     ntheta = 4
     nphi = 8
     nout = ntheta*nphi
     allocate( scatmat(2*nout,2*nout) )
     allocate( proxy(3,nout), whts(nout), normals(3,nout) )
     allocate( u2(nout,nout), dudn2(nout,nout) )
     call sphgrid0(pc0, prad, ntheta, nphi, proxy, whts, normals)


     ! ! put a test point inside
     
     

     ! ! !allocate( xyz_out(3,nout) )
     
     ! ra = a*2.05d0

     ! ! if (nout .eq. 1) then
        
     ! thet = 0.8d0*pi
     ! phi = 1.13d0*2*pi
     ! xyz_out(1) = ra*sin(thet)*cos(phi) + c0(1)
     ! xyz_out(2) = ra*sin(thet)*sin(phi) + c0(2)
     ! xyz_out(3) = ra*cos(thet) + c0(3)
     ! ! end if

     ! ! if (nout .gt. 1) then
        
     ! ! end if
     

     xyz_in(1) = c0(1) + a*0.17d0
     xyz_in(2) = c0(2) + a*0.23d0
     xyz_in(3) = c0(3) + a*(-0.11d0)

  elseif (trim(igeom).eq.'stellarator') then

     nuv(1) = 10
     nuv(2) = 30

     call get_stellarator_npat_mem(nuv, norder, iptype0,  &
          npatches, npts)

     allocate(srcvals(12,npts), srccoefs(9,npts))
     allocate(ixyzs(npatches+1), iptype(npatches))
     allocate(norders(npatches))

     call get_stellarator_npat(nuv, norder, iptype0, &
          npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals)


     xyz_in(1) = -4.501d0
     xyz_in(2) = 1.7d-3
     xyz_in(3) = 0.00001d0

     xyz_out(1) = -3.5d0
     xyz_out(2) = 3.1d0
     xyz_out(3) = 20.1d0
  endif


  scatmat(:,:) = 0
  

  !
  ! plot the geometry now
  !
  call surf_vtk_plot(npatches, norders, ixyzs,iptype, npts, srccoefs, &
       srcvals, 'scatter.vtk', 'The scatterer')

  
  zk = 8.11d0+ima*0.0d0
  zpars(1) = zk 
  zpars(2) = ima*zk
  zpars(3) = 1.0d0 

  print *
  print *
  call prinf('npts = *', npts, 1)
  call prin2('zk = *', zk, 1)
  
  allocate(wts(npts))
  call get_qwts(npatches,norders,ixyzs,iptype,npts,srcvals,wts)

  allocate( sigma(npts), rhs(npts) )
  numit = 200
  allocate(errs(numit+1))

  print *
  print *, '. . . constructing scattering matrix'
  
  
  ifinout = 1 
  do ijk = 1,nout

     print *, '. . . processing ', ijk, ' of ', nout
     
     
     !xyz_src(1) = proxy(1,ijk)
     !xyz_src(2) = proxy(2,ijk)
     !xyz_src(3) = proxy(3,ijk)

     xyz_src(1) = proxy(1,ijk)
     xyz_src(2) = proxy(2,ijk)
     xyz_src(3) = proxy(3,ijk)

     xyz_targ(1) = xyz_in(1)
     xyz_targ(2) = xyz_in(2)
     xyz_targ(3) = xyz_in(3)
     
     do i=1,npts
        call h3d_slp(xyz_src, int8_3, srcvals(1,i), int8_0, dpars, &
             int8_1, zpars, int8_0, ipars, rhs(i) )        
        sigma(i) = 0 
     enddo

     ! now solve the equation
     niter = 0
     eps = 0.51d-4

     eps_gmres = 0.5d-6

     call helm_comb_dir_solver(npatches, norders, ixyzs, iptype, npts, &
          srccoefs, srcvals, eps, zpars, numit, ifinout, rhs, eps_gmres, &
          niter, errs, rres, sigma )

     !call prinf('niter=*',niter,1)
     !call prin2('rres=*',rres,1)
     !call prin2('errs=*',errs,niter)

     
     call surf_vtk_plot_scalar(npatches, norders, ixyzs,iptype, npts, srccoefs, &
          srcvals, real(sigma), 'solution.vtk', 'The int eq solution')

     !call prin2('sigma = *', real(sigma), 1000)

     
     !
     ! test solution at interior point
     !
     !call h3d_slp(xyz_src,int8_3,xyz_targ,int8_0,dpars,int8_1, &
     !     zpars,int8_0,ipars,potex)

     ! pot = 0
     ! do i=1,npts
     !    call h3d_comb(srcvals(1,i),int8_3,xyz_targ,int8_0,dpars, &
     !         int8_3,zpars,int8_0,ipars,ztmp)
     !    pot = pot + sigma(i)*wts(i)*ztmp
     ! enddo

     ! call prin2('potex=*',potex,2)
     ! call prin2('pot=*',pot,2)
     ! erra = abs(pot-potex)/abs(potex)
     ! call prin2('relative error=*',erra,1)


     !
     ! eval the scattered field and its normal derivative at each of the
     ! proxy points
     !
     ndtarg = 3
     ntarg = nout
     ipatch_id = -1
     uvs_targ(1) = 0
     uvs_targ(2) = 0
     call helm_comb_dir_eval(npatches, norders, ixyzs, iptype, &
          npts, srccoefs, srcvals, ndtarg, ntarg, proxy, ipatch_id, &
          uvs_targ, eps, zpars, sigma, scatmat(1,ijk) )
     


     cycle
     
     ! stop
     
     ndtarg = 3
     ntarg = 1
     ipatch_id = -1
     uvs_targ(1) = 0
     uvs_targ(2) = 0
     call helm_comb_dir_eval(npatches,norders,ixyzs,iptype, &
          npts,srccoefs,srcvals,ndtarg,ntarg,xyz_targ,ipatch_id, &
          uvs_targ,eps,zpars,sigma,pot)

     !call prin2('potex=*',potex,2)
     !call prin2('pot=*',pot,2)
     erra = abs(pot-potex)/abs(potex)
     call prin2('relative error=*',erra,1)
     
  end do

  
  
  ! save scatmat and all the proxy info
  open( newunit = iunit, file='scatmat.bin', form='unformatted', &
       access='stream', action='write')
  write(iunit) nout
  write(iunit) proxy
  write(iunit) whts
  write(iunit) normals
  write(iunit) scatmat
  close(iunit)

  
  ! look at the svd of scatmat
  allocate( umat(nout,nout), spectrum(nout), vtmat(nout,nout) )
  call zsvd(nout, nout, scatmat(1:nout,1:nout), umat, spectrum, vtmat)

  call prin2('spectrum of scatmat = *', spectrum, nout)
  


  




  stop
end program helm_dir_scatmat





! program helm_dir_iter1

!   use iso_fortran_env
  
!   implicit real *8 (a-h,o-z) 
!   implicit integer *8 (i-n)
!   real *8, allocatable :: srcvals(:,:),srccoefs(:,:)
!   real *8, allocatable :: wts(:)
!   character *100 fname
!   integer *8 ipars(2)

!   integer *8, allocatable :: norders(:),ixyzs(:),iptype(:)

!   real *8 xyz_out(3), xyz_in(3)
!   real *8 xyz_src(3), xyz_targ(3)
!   complex *16, allocatable :: sigma(:),rhs(:)
!   complex *16 zk
!   real *8, allocatable :: errs(:)
!   real *8 eps_gmres
!   complex * 16 zpars(3)
!   integer *8 numit,niter

!   real(real64) :: pc0(3), pvec(3), origin(3)
!   real(real64), allocatable :: proxy(:,:), testpts(:,:)
!   real(real64), allocatable :: whts(:), normals(:,:)
  
  
!   !real(real64), allocatable :: xyz_out(:,:), xyz_src(:,:)
!   !complex(real64), allocatable :: sigma(:,:),rhs(:,:)

  
!   integer *8 ipatch_id
!   real *8 uvs_targ(2)

!   logical isout0,isout1

!   complex *16 pot,potex,ztmp,ima
!   real *8 c0(3)
!   integer *8 int8_0,int8_1,int8_3
!   integer *8 nuv(2)
!   character *100, igeom

!   data ima/(0.0d0,1.0d0)/


!   call prini(6,13)

!   int8_0 = 0
!   int8_1 = 1
!   int8_3 = 3
!   done = 1
!   pi = atan(done)*4

!   norder = 4 

  
!   ! patch type, iptype0 = 1, for triangles with RV nodes
!   !                     = 11, for quadrangles with GL nodes
!   !                     = 12, for quadrangles with Cheb nodes      
!   iptype0 = 1

!   igeom = 'sphere'
!   !igeom = 'stellarator'

!   ifpw = 1
  

!   if (trim(igeom).eq.'sphere') then
!      a = 1
!      na = 8
!      c0(1) = .5d0
!      c0(2) = -.3d0
!      c0(3) = .4d0
!      call get_sphere_npat_mem(a, na, c0, norder, iptype0,  &
!           npatches, npts)

!      allocate(srcvals(12,npts), srccoefs(9,npts))
!      allocate(ixyzs(npatches+1), iptype(npatches))
!      allocate(norders(npatches))

!      call get_sphere_npat(a, na, c0, norder, iptype0, &
!           npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals)

!      ! construct a proxy surface surrounding the object
!      pc0(1) = c0(1) + .3d0
!      pc0(2) = c0(2) - .2d0
!      pc0(3) = c0(3) + .1d0
!      prad = a*2.5d0
!      ntheta = 8
!      nphi = 16
!      nout = ntheta*nphi
!      allocate( proxy(3,nout), whts(nout), normals(3,nout) )
!      call sphgrid0(pc0, prad, ntheta, nphi, proxy, whts, normals)

!      ! put a test point inside
     
     

!      ! !allocate( xyz_out(3,nout) )
     
!      ra = a*2.05d0

!      ! if (nout .eq. 1) then
        
!      thet = 0.8d0*pi
!      phi = 1.13d0*2*pi
!      xyz_out(1) = ra*sin(thet)*cos(phi) + c0(1)
!      xyz_out(2) = ra*sin(thet)*sin(phi) + c0(2)
!      xyz_out(3) = ra*cos(thet) + c0(3)
!      ! end if

!      ! if (nout .gt. 1) then
        
!      ! end if
     

!      xyz_in(1) = c0(1) + a*0.17d0
!      xyz_in(2) = c0(2) + a*0.23d0
!      xyz_in(3) = c0(3) + a*(-0.11d0)

!   elseif (trim(igeom).eq.'stellarator') then

!      nuv(1) = 10
!      nuv(2) = 30

!      call get_stellarator_npat_mem(nuv, norder, iptype0,  &
!           npatches, npts)

!      allocate(srcvals(12,npts), srccoefs(9,npts))
!      allocate(ixyzs(npatches+1), iptype(npatches))
!      allocate(norders(npatches))

!      call get_stellarator_npat(nuv, norder, iptype0, &
!           npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals)


!      xyz_in(1) = -4.501d0
!      xyz_in(2) = 1.7d-3
!      xyz_in(3) = 0.00001d0

!      xyz_out(1) = -3.5d0
!      xyz_out(2) = 3.1d0
!      xyz_out(3) = 20.1d0
!   endif


!   !
!   ! plot the geometry now
!   !
!   call surf_vtk_plot(npatches, norders, ixyzs,iptype, npts, srccoefs, &
!        srcvals, 'scatter.vtk', 'The scatterer')

  
!   zk = 8.11d0+ima*0.0d0
!   zpars(1) = zk 
!   zpars(2) = ima*zk
!   zpars(3) = 1.0d0 

!   print *
!   print *
!   call prinf('npts = *', npts, 1)
!   call prin2('zk = *', zk, 1)
  
!   allocate(wts(npts))
!   call get_qwts(npatches,norders,ixyzs,iptype,npts,srcvals,wts)

  



!   allocate( sigma(npts), rhs(npts) )
!   numit = 200
!   allocate(errs(numit+1))

  
!   ifinout = 0 
!   do ijk = 1,nout

     
!      !xyz_src(1) = proxy(1,ijk)
!      !xyz_src(2) = proxy(2,ijk)
!      !xyz_src(3) = proxy(3,ijk)

!      xyz_src(1) = xyz_out(1)
!      xyz_src(2) = xyz_out(2)
!      xyz_src(3) = xyz_out(3)

!      xyz_targ(1) = xyz_in(1)
!      xyz_targ(2) = xyz_in(2)
!      xyz_targ(3) = xyz_in(3)
     
!      print *
!      print *, 'testing interior problem . . . '
!      call prin2('xyz_src = *', xyz_src, 3)
!      call prin2('xyz_targ = *', xyz_targ, 3)

!      do i=1,npts

!         pvec = pc0 - proxy(:,ijk)
!         dd = sqrt(pvec(1)**2 + pvec(2)**2 + pvec(3)**2)
!         pvec(1) = pvec(1)/dd
!         pvec(2) = pvec(2)/dd
!         pvec(3) = pvec(3)/dd
        
!         origin(1) = 0
!         origin(2) = 0
!         origin(3) = 0
!         !call prin2('pvec = *', pvec, 3)

!         if (ifpw .eq. 1) then
!            call h3d_pw(origin, int8_3, srcvals(1,i), int8_0, pvec, &
!                 int8_1, zk, int8_0, ipars, rhs(i) )
!         end if

!         if (ifpw .ne. 1) then
!            call h3d_slp(xyz_src, int8_3, srcvals(1,i), int8_0, dpars, &
!                 int8_1, zpars, int8_0, ipars, rhs(i) )
!         end if
        
!         sigma(i) = 0 
!      enddo


!      ! evaluate the field on the proxy surface
     

     

!      ! now solve the equation
!      niter = 0
!      eps = 0.51d-4

!      eps_gmres = 0.5d-6

!      call helm_comb_dir_solver(npatches, norders, ixyzs, iptype, npts, &
!           srccoefs, srcvals, eps, zpars, numit, ifinout, rhs, eps_gmres, &
!           niter, errs, rres, sigma )

!      call prinf('niter=*',niter,1)
!      call prin2('rres=*',rres,1)
!      call prin2('errs=*',errs,niter)

     
!      call surf_vtk_plot_scalar(npatches, norders, ixyzs,iptype, npts, srccoefs, &
!           srcvals, real(sigma), 'solution.vtk', 'The int eq solution')

!      call prin2('sigma = *', real(sigma), 1000)

     
!      !
!      ! test solution at interior point
!      !
!      if (ifpw .eq. 1) then
!         call h3d_pw(origin, int8_3, xyz_targ, int8_0, pvec, &
!              int8_1, zk, int8_0, ipars, potex )
!      else
!         call h3d_slp(xyz_src,int8_3,xyz_targ,int8_0,dpars,int8_1, &
!              zpars,int8_0,ipars,potex)
!      end if
     

!      pot = 0
!      do i=1,npts
!         call h3d_comb(srcvals(1,i),int8_3,xyz_targ,int8_0,dpars, &
!              int8_3,zpars,int8_0,ipars,ztmp)
!         pot = pot + sigma(i)*wts(i)*ztmp
!      enddo

!      call prin2('potex=*',potex,2)
!      call prin2('pot=*',pot,2)
!      erra = abs(pot-potex)/abs(potex)
!      call prin2('relative error=*',erra,1)

!      stop
     
!      ndtarg = 3
!      ntarg = 1
!      ipatch_id = -1
!      uvs_targ(1) = 0
!      uvs_targ(2) = 0
!      call helm_comb_dir_eval(npatches,norders,ixyzs,iptype, &
!           npts,srccoefs,srcvals,ndtarg,ntarg,xyz_targ,ipatch_id, &
!           uvs_targ,eps,zpars,sigma,pot)

!      call prin2('potex=*',potex,2)
!      call prin2('pot=*',pot,2)
!      erra = abs(pot-potex)/abs(potex)
!      call prin2('relative error=*',erra,1)


     
     
!   end do



  


  




!   stop
! end program


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


subroutine sphgrid0(center, radius, ntheta, nphi, nodes, whts, normals)
  use iso_fortran_env
  implicit real(real64) (a-h,o-z)
  integer(int32) :: ntheta, nphi
  real(real64) :: center(3), nodes(3,ntheta,nphi), whts(ntheta,nphi)
  real(real64) :: normals(3,ntheta,nphi)
  !
  ! This routine constructs a tensor-product grid of nodes, normals, and
  ! corresponding quadrature weights on a sphere of radius "radius" centered at
  ! "center"
  !

  real(real64) :: ts(10000), u(100), v(100), ws(10000)

  done = 1.0d0
  pi = 4*atan(done)

  itype = 1
  call legeexps(itype, ntheta, ts, u, v, ws)

  !exact = 4*pi*radius**2
  !dint = 0
  !do i = 1,ntheta
  !   do j = 1,nphi
  !      dint = dint + ws(i)*1
  !   end do
  !end do
  !dint = dint*2*pi*radius**2/nphi

  !print *
  !call prin2('radius = *', radius, 1)
  !call prin2('center = *', center, 3)
  !call prin2('from integral, dint = *', dint, 1)
  !call prin2('error = *', (dint-exact)/exact, 1)

  
  hphi = 2*pi/nphi
  do j = 1,nphi
     phi = (j-1)*hphi
     do i = 1,ntheta
        theta = acos(-ts(i))
        nodes(1,i,j) = center(1) + radius*sin(theta)*cos(phi)
        nodes(2,i,j) = center(2) + radius*sin(theta)*sin(phi)
        nodes(3,i,j) = center(3) + radius*cos(theta)
        normals(1,i,j) = sin(theta)*cos(phi)
        normals(2,i,j) = sin(theta)*sin(phi)
        normals(3,i,j) = cos(theta)
        whts(i,j) = ws(i)*2*pi*radius**2/nphi
        !call prin2('new node = *', nodes(1,i,j), 3)
     end do
  end do


  return
end subroutine sphgrid0





subroutine h3d_pw(src, ndt, targ, ndd, pvec, ndz, zk, ndi, ipars, val)
  use iso_fortran_env
  implicit real(real64) (a-h,o-z)
  implicit integer(int64) (i-n)
  real(real64) :: src(3), targ(3), pvec(3)
  real(real64) :: over4pi
  integer(int64) :: ipars(*)
  complex(real64) :: zk, val
  complex(real64) :: ima

  data ima/(0.0d0,1.0d0)/
  data over4pi/0.07957747154594767d0/
  !
  ! returns a helmholtz plane wave propagating according to:
  !
  !     val = exp( i * zk * pvec \cdot (targ - src) )
  !
  ! The assumption is that ||pvec|| = 1
  !

  dx=targ(1)-src(1)
  dy=targ(2)-src(2)
  dz=targ(3)-src(3)

  r = pvec(1)*dx + pvec(2)*dy + pvec(3)*dz

  val =  exp(ima*zk*r)

  return
end subroutine h3d_pw





