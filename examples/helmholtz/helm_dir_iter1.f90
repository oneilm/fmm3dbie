program helm_dir_iter1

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
!c
!c  patch type, iptype0 = 1, for triangles with RV nodes
!c                      = 11, for quadrangles with GL nodes
!c                      = 12, for quadrangles with Cheb nodes      
!c      
      iptype0 = 1

!cccc      igeom = 'sphere'
      igeom = 'stellarator'

      
      if (trim(igeom).eq.'sphere') then
        a = 1
        na = 2
        c0(1) = 0
        c0(2) = 0
        c0(3) = 0
        call get_sphere_npat_mem(a, na, c0, norder, iptype0,  &
         npatches, npts)

        allocate(srcvals(12,npts), srccoefs(9,npts))
        allocate(ixyzs(npatches+1), iptype(npatches))
        allocate(norders(npatches))

        call get_sphere_npat(a, na, c0, norder, iptype0, &
         npatches, npts, norders, ixyzs, iptype, srccoefs, srcvals)

        ra = 1.05d0
        thet = 0.8d0*pi
        phi = 1.13d0*2*pi
        xyz_out(1) = ra*sin(thet)*cos(phi) 
        xyz_out(2) = ra*sin(thet)*sin(phi) 
        xyz_out(3) = ra*cos(thet) 

        xyz_in(1) = 0.17d0
        xyz_in(2) = 0.23d0
        xyz_in(3) = -0.11d0
        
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



      zk = 1.11d0+ima*0.0d0
      zpars(1) = zk 
      zpars(2) = ima*zk
      zpars(3) = 1.0d0 

      allocate(wts(npts))
      call get_qwts(npatches,norders,ixyzs,iptype,npts,srcvals,wts)

      ifinout = 1
      if(ifinout.eq.0) then
        xyz_src(1) = xyz_out(1)
        xyz_src(2) = xyz_out(2)
        xyz_src(3) = xyz_out(3)

        xyz_targ(1) = xyz_in(1)
        xyz_targ(2) = xyz_in(2)
        xyz_targ(3) = xyz_in(3)
      endif

      if(ifinout.eq.1) then
        xyz_src(1) = xyz_in(1)
        xyz_src(2) = xyz_in(2)
        xyz_src(3) = xyz_in(3)

        xyz_targ(1) = xyz_out(1)
        xyz_targ(2) = xyz_out(2)
        xyz_targ(3) = xyz_out(3)
      endif


      allocate(sigma(npts),rhs(npts))

      do i=1,npts
        call h3d_slp(xyz_src,int8_3,srcvals(1,i),int8_0,dpars, &
          int8_1,zpars,int8_0,ipars,rhs(i))
        sigma(i) = 0 
      enddo



      numit = 200
      niter = 0
      allocate(errs(numit+1))

      eps = 0.51d-4

      eps_gmres = 0.5d-6

      call helm_comb_dir_solver(npatches,norders,ixyzs,iptype,npts, &
       srccoefs,srcvals,eps,zpars,numit,ifinout,rhs,eps_gmres, &
       niter,errs,rres,sigma)

      call prinf('niter=*',niter,1)
      call prin2('rres=*',rres,1)
      call prin2('errs=*',errs,niter)


!c
!c       test solution at interior point
!c
      call h3d_slp(xyz_src,int8_3,xyz_targ,int8_0,dpars,int8_1, &
                  zpars,int8_0,ipars,potex)
      pot = 0
      do i=1,npts
        call h3d_comb(srcvals(1,i),int8_3,xyz_targ,int8_0,dpars, &
          int8_3,zpars,int8_0,ipars,ztmp)
        pot = pot + sigma(i)*wts(i)*ztmp
      enddo

      call prin2('potex=*',potex,2)
      call prin2('pot=*',pot,2)
      erra = abs(pot-potex)/abs(potex)
      call prin2('relative error=*',erra,1)

      ndtarg = 3
      ntarg = 1
      ipatch_id = -1
      uvs_targ(1) = 0
      uvs_targ(2) = 0
      call helm_comb_dir_eval(npatches,norders,ixyzs,iptype, &
        npts,srccoefs,srcvals,ndtarg,ntarg,xyz_targ,ipatch_id, &
       uvs_targ,eps,zpars,sigma,pot)

      call prin2('potex=*',potex,2)
      call prin2('pot=*',pot,2)
      erra = abs(pot-potex)/abs(potex)
      call prin2('relative error=*',erra,1)



      stop
    end program helm_dir_iter1
    


