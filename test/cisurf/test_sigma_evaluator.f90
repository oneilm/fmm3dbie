      implicit real *8 (a-h,o-z)
      integer ncm, nt, nlevels, nboxes
      integer *8 ltree, iptr(8)
      integer, allocatable :: itree(:)
      real *8 c0, rlam
      real *8, allocatable :: cms(:,:), targs(:,:), rads(:)
      real *8, allocatable :: centers(:,:), boxsize(:)
      integer mnlist1
      integer, allocatable :: nlist1(:), list1(:,:)
      real *8, allocatable :: sigma(:), grad_sigma(:,:)
      real *8, allocatable :: sigmaex(:), grad_sigmaex(:,:)
      real *8 drdendx(3), drnumdx(3)
      integer ntest

      integer i, j, k, l

      call prini(6,13)

      
      ncm = 9000
      nt = 10001
      ntest = 100

      allocate(cms(3,ncm), rads(ncm), targs(3,nt))
      allocate(sigma(nt), grad_sigma(3,nt))
      allocate(sigmaex(ntest), grad_sigmaex(3,ntest))
      
      do i=1,ncm
        cms(1,i) = hkrand(0)
        cms(2,i) = hkrand(0)
        cms(3,i) = hkrand(0)

        rads(i) = 0.1d0*hkrand(0)
      enddo

      do i=1,nt
        targs(1,i) = hkrand(0)
        targs(2,i) = hkrand(0)
        targs(3,i) = hkrand(0)

        sigma(i) = 0

        grad_sigma(1,i) = 0
        grad_sigma(2,i) = 0
        grad_sigma(3,i) = 0
      enddo

      c0 = 1.1d0
      rlam = 2.5d0

      ndiv = 100
      nlevels = 0
      nboxes = 0
      ltree = 0
      call compute_sigma_tree_mem(ncm, cms, rads, c0, rlam, ndiv, &
        nlevels, nboxes, ltree)
      

      allocate(itree(ltree), centers(3,nboxes), boxsize(0:nlevels))

      call compute_sigma_tree(ncm, cms, rads, c0, rlam, ndiv, &
        nlevels, nboxes, ltree, itree, iptr, centers, boxsize)

      call compute_mnlist1_tree(nlevels, nboxes, ltree, itree, iptr, &
        centers, boxsize, mnlist1)
      
      allocate(nlist1(nboxes), list1(mnlist1, nboxes))
      
      
      call compute_list1_tree(nlevels, nboxes, ltree, itree, iptr, &
        centers, boxsize, mnlist1, nlist1, list1)

      ier = 0
      
      call compute_sigma(ncm, cms, rads, c0, rlam, nt, targs, &
        nlevels, nboxes, ltree, itree, iptr, centers, boxsize, &
        mnlist1, nlist1, list1, sigma, grad_sigma, ier)
      call prin2('sigma=*', sigma, 24)
      call prin2('grad_sigma=*', grad_sigma, 24)
      
      

!
!  Now compute the sums directly
!
      call get_sigma0(ncm, rads, c0, sigma0)

      sigma02 = sigma0**2
      dmax2 = sigma0**2*log(1.0d16)
      rfac = -2.0d0/sigma02


      ra = 0
      erra = 0

      do i=1,ntest
        sigmaex(i) = 0
        grad_sigmaex(1,i) = 0
        grad_sigmaex(2,i) = 0
        grad_sigmaex(3,i) = 0
        rnum = 0
        rden = 0

        drnumdx(1) = 0
        drnumdx(2) = 0
        drnumdx(3) = 0

        drdendx(1) = 0
        drdendx(2) = 0
        drdendx(3) = 0

        do j=1,ncm
          dx = targs(1,i) - cms(1,j)
          dy = targs(2,i) - cms(2,j)
          dz = targs(3,i) - cms(3,j)

          sj = rads(j)/rlam
          rr2 = dx**2 + dy**2 + dz**2
          if(rr2.le.dmax2) then
            rexp = exp(-rr2/sigma02)  
            rnum = rnum + sj*rexp
            rden = rden + rexp
            
            dx = dx*rfac
            dy = dy*rfac
            dz = dz*rfac


            drnumdx(1) = drnumdx(1) + sj*dx*rexp
            drnumdx(2) = drnumdx(2) + sj*dy*rexp
            drnumdx(3) = drnumdx(3) + sj*dz*rexp
          
            drdendx(1) = drdendx(1) + dx*rexp
            drdendx(2) = drdendx(2) + dy*rexp
            drdendx(3) = drdendx(3) + dz*rexp
          endif
          
        enddo
        sigmaex(i) = rnum/rden
        grad_sigmaex(1,i) = (rden*drnumdx(1) - rnum*drdendx(1))/rden**2
        grad_sigmaex(2,i) = (rden*drnumdx(2) - rnum*drdendx(2))/rden**2
        grad_sigmaex(3,i) = (rden*drnumdx(3) - rnum*drdendx(3))/rden**2

        erra = erra + (sigmaex(i) - sigma(i))**2
        erra = erra + (grad_sigmaex(1,i) - grad_sigma(1,i))**2
        erra = erra + (grad_sigmaex(2,i) - grad_sigma(2,i))**2
        erra = erra + (grad_sigmaex(3,i) - grad_sigma(3,i))**2
        ra = ra + sigmaex(i)**2
        ra = ra + grad_sigmaex(1,i)**2
        ra = ra + grad_sigmaex(2,i)**2
        ra = ra + grad_sigmaex(3,i)**2

      enddo

      call prin2('sigma=*', sigma, 24)
      call prin2('sigmaex=*', sigmaex, 24)


      erra = sqrt(erra/ra)
      call prin2('error in sigma evaluation=*', erra, 1)
      
      

      stop
      end
