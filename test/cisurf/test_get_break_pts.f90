      implicit real *8 (a-h,o-z)
      integer n
      integer *8, allocatable :: icost_cum(:)
      integer nthd
      integer, allocatable :: ibpts(:)

      n = 100
      nthd = 3
      allocate(icost_cum(n), ibpts(nthd))
      nmax = 1e9
      icost_cum(1) = ceiling(nmax*hkrand(0))
      do i=2,n
        icost_cum(i) = icost_cum(i-1) + ceiling(nmax*hkrand(0))
      enddo



      call get_break_pts(n, icost_cum, nthd, ibpts)



      stop
      end



