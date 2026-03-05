!
!  This file contains the routines required to for computing high
!  order meshes from input flat/quadratic triangulations/
!  quadrilaterizations.
!
!  Recall that there are 4 levels of meshes
!  1. User Mesh (U), stores adjacency information, and points
!     defining the input surface. The user mesh is the one that
!     defines \sigma(x) for constructing the level set
!
!     \sigma(x) = \sum_{j=1}^{N_{U}} \sigma_{j} \exp{-|x-c_{j}|^2/\sigma_{0}^2}/
!                  \sum_{j=1}^{N_{U}} \exp{-|x-c_{j}|^2/\sigma_{0}^2} \, ,
!     where c_{j} are the centroids of the elements on the user mesh, 
!     N_{U} is the number of elements on the user mesh, 
!     \sigma_{j} = r_{j}/\lambda, 
!     and \sigma_{0} = c_{\sigma_{0}} \max_{j} r_{j}
!     where r_{j} is the bounding radius of the smallest sphere
!     centered at the triangle centroid which completely contains
!     the triangle,
!     and c_{\sigma_{0}}, \lambda are user defined parameters.
!
!     Recommended values for \lambda, and c_{\sigma_{0}} are 5 and \sqrt{5}
!     respectively.
!
!     The following information regarding the user mesh is required: 
!      * Points defining the geometry, (nv, verts(3,nv))
!      * Elements defined via their point ids (ne, numesh, umesh_elem_ind(numesh), 
!                                             umesh_elem_se(2,ne)
!      * type of elements in the mesh (ielemtypes)
!      * centroid and radii (umesh_cms(3,ne), umesh_rads(ne) = D_{j}/2)
!      * Normals at the points on the surface (rnormals(3,nv))
!     
!     
!  2. Quadrature Mesh (Q), a refinement of triangles/quads on U
!     such that i
!       \phi(x) = \int_{U} \nabla n(y) \cdot 
!          \nabla_{y} (\erf(|x-y|/sqrt{2} \sigma(x))/4\pi |x-y|) dS 
!       \phi(x) = \int_{U} K(x,y, n(y)) dS
!     is well approximated by the quadrature rule on the mesh Q, i.e. 
!     if y_{j}, n_{j}, and w_{j} are the nodes, normals and weights on
!     the mesh Q, j=1,2, \ldots nquad then
!        |\phi(x) - \sum_{j=1}^{nquad} K(x,y_{j},n_{j}) w_{j}| < \eps_{mach}
!     and a similar result holds for its gradient, for all points
!     x \in R^{3}
!
!     The following information regarding the quadrature mesh is required: 
!      * qpts, qnormals, qwts: discretization nodes, normals, and weights
!                              for computing \phi, and \nabla \phi accurately
!
!  3. Control mesh (C), the mesh which serves as the domain of the charts in
!     the atlas for discretizing \phi = 1/2. Let $\Gamma$ denote 
!     the $\phi = 1/2$ level set.
!     Let $H$ be the pseudonormal vector field constructed on C.
!     Then $\Gamma$ is discretized as $C + hH$ where h is parameterized on 
!     the control mesh and computed on high order discretization rule at 
!     the basis elements.
!
!     The following information regarding the control mesh is required:
!     * Points defining the geometry, (ncv, verts(3,ncv))
!     * Elements defined via their point ids (nce, ncmesh, cmesh_elem_ind(ncmesh), 
!                                             cmesh_elem_se(2,nce)
!     * type of elements in the mesh (ielemtypes(nce))
!     * Normals at the points on the control mesh (rcnormals(3,ncv))
!     * High order discretization nodes (npts, xyzs(3,npts), H(3,npts), h(npts), 
!       hinit(npts)),
!       where, H(3,npts) are the pseudonormals constructed from rcnormals, 
!       and the connectivity information, h is the height function from 
!       the skeleton mesh, that takes us to the \phi = 1/2 surface, and
!       hinit is an initialization for this height function
!
!  4. Discretized surface (S), go3 format of high order phi=1/2 surface
!     with a given U, Q, and S.
!
!  Q is a function of U, and a user defined high order quadrature rule on the
!  elements. There are several options for constructing Q from U, 
!  * Q = U with the high order rule
!  * Q is a uniform refinement of U with the high order rule
!  * Q is determined adaptively starting at U to resolve \phi, and  \nabla \phi
!
!  C in theory can be chosen arbitrarily as long as it is a surface close
!  enough to the \phi=1/2 surface which is watertight. There are
!  several options for choosing C, 
!  * C = U
!  * C is a uniform refinement of U
!  * C is refined adaptively with U as an initial guess such that the certain
!    metrics on Phi=1/2 surface with that given C are well-resolved
! 
!  This file contains the following routines
!    compute_sigma: 
!      Given U, a pre-built tree, \lambda, c_{\sigma_{0}} compute \sigma
!    compute_qmesh:
!      Determine qmesh given U, \lambda, c_{\sigma_{0}} with 
!      input quadrature order, number of uniform refinements, and 
!      subsequent adaptive refinement if requested. (The adaptive
!      part of this routine might have to be written in C, since
!      the number of elements required are not apriori known)
!    compute_pseudonormals_verts: 
!      Given points, element info, normals, compute psuedonormals
!      at all vertices on the control mesh.
!    compute_pseudonormals_pts:
!      Given pseudonormals at the vertices on the mesh, evaluate
!      the psuedonormals at given interior discretization points
!    compute_phi:
!      Given U, Q, xyz, compute phi, and grad phi 
!    compute_level_set: Given U, Q, C, compute S
!
!
!
!  Developer notes:
!   * The normals on the user mesh don't seem to be required as they
!     can be reconstructed from the vertex information of the corresponding
!     elements. For higher order elements, it is anyway more beneficial to
!     interpolate the derivative and recompute the normals rather than 
!     interpolating the components of the normal. We will leave these 
!     as a user input in case it is required in the future.
!
      subroutine compute_qmesh_nqpts(ne, ielemtypes, qorders, nrefs, &
        nqpts)
!
!  This subroutine estimates the number of quadrature points on the
!  quadrature mesh given the element types on the user mesh, 
!  the order of discretization on each patch, and the number of refinement
!  levels on each patch. 
!
!  For triangles, with qorder = q, and nrefs = n, the total number
!  of quadrature points on the patch will be 
!  (q+1)*(q+2)/2*nref^2
!
!  For quads, with qorder, the corresponding number of points is
!  (q+1)*(q+1)*nref^2
!
!  Input arguments:
!    - ne: integer
!        number of elements
!    - ielemtypes: integer(ne)
!        element types of patches on user mesh
!          * iptype = 1, flat triangular patch
!          * iptype = 2, quadratic triangular patch
!          * iptype = 11, flat quadrangular patch
!          * iptype = 12, quadratic quadrangular patch (9 points)
!          * iptype = 13, quadratic quadrangular patch (8 points)
!    - qorders: integer(ne)
!        qorders(i) is the quadrature order for the nodes
!        on each of the subelements of element i, note that
!        each element is first uniformly divided into
!        4**nref elements
!    - nrefs: integer(ne)
!        nrefs(i) is the number of refinements of subdivision
!        for element i
!
!  Output arguments:
!    - nqpts: integer
!        number of quadrature points on the quadrature mesh
!
      implicit none
      integer, intent(in) :: ne
      integer, intent(in) :: ielemetypes(ne)
      integer, intent(in) :: qorders(ne), nrefs(ne)
      integer, intent(out) :: nqpts

      integer i, nqp, np, nq
      integer, allocatable :: nqpts_elem(:)
      

      allocate(nqpts_elem(ne))
!$OMP DO PARALLEL DEFAULT(SHARED) PRIVATE(i, nq, nqp, np)
      do i = 1,ne
        np = nrefs(i)*nrefs(i)
        nq = qorders(i)
        if (ielemtypes(i).le.10) nqp = (nq + 1)*(nq + 2)/2
        if (ielemtypes(i).gt.10.and.ielemtypes(i).le.20) &
          nqp = (nq + 1)*(nq + 1)

        nqpts_elem(i) = nqp*np
      enddo
!$OMP END PARALLEL DO


      nqpts = 0
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i) REDUCTION(+:nqpts)
      do i = 1,ne
        nqpts = nqpts + nqpts_eleme(i)
      enddo
!$OMP END PARALLEL DO 

      return
      end
!
!
!
!
!
      subroutine compute_qmesh(nv, verts, rnormals, ne, numesh, &
        umesh_elem_ind,  umesh_elem_se, ielemtypes, qorders, &
        nrefs, nqpts, qpts, qnormals, qwts)
!
!  This subroutine computes the required information for the quadrature 
!  mesh (Q) for computing the level set function \Phi. 
!  This is a discretization of the user mesh (U) with high order 
!  quadrature nodes
!
!  Input arguments:
!    - nv: integer
!        number of vertices in U
!    - verts: real *8(3,nv)
!        xyz coordinates of the vertices in U
!    - rnormals: real *8(2,nv)
!        normal to surface at the vertices
!    - ne: integer
!        number of elements in U
!    - numesh: integer
!        length of array listing vertices in elements array
!    - umesh_elem_ind: integer(numesh)
!        array listing vertices that define the elements
!        umesh_elem_ind(istart:iend) are the list of vertices
!        that define element i, where istart = umesh_elem_se(1,i)
!        and iend = umesh_elem_se(2,i)
!    - umesh_elem_se: integer(2,ne)
!        starting and ending locations in umesh_elem_ind where
!        vertex information for element i begins and ends
!    - ielemtypes: integer(ne)
!        element types of patches on user mesh
!          * iptype = 1, flat triangular patch
!          * iptype = 2, quadratic triangular patch
!          * iptype = 11, flat quadrangular patch
!          * iptype = 12, quadratic quadrangular patch (9 points)
!          * iptype = 13, quadratic quadrangular patch (8 points)
!    - qorders: integer(ne)
!        qorders(i) is the quadrature order for the nodes
!        on each of the subelements of element i, note that
!        each element is first uniformly divided into
!        4**nref elements
!    - nrefs: integer(ne)
!        nrefs(i) is the number of refinements of subdivision
!        for element i
!    - nqpts: integer
!        number of quadrature points on the quadrature mesh
!
!  Output arguments:
!    - qpts: real *8(3,nqpts)
!        xyz locations of nodes on Q
!    - qnormals: real *8(3,nqpts)
!        normals to surface at nodes on Q
!    - qwts: real *8(nqpts)
!        quadrature weights on Q for integrating smooth functions
!
!
!
      implicit none
      integer, intent(in) :: nv
      real *8, intent(in) :: verts(3,nv), rnormals(3,nv)
      integer, intent(in) :: ne, numesh
      integer, intent(in) :: umesh_elem_ind(numesh)
      integer, intent(in) :: umesh_elem_se(2,ne)
      integer, intent(in) :: ielemtypes(ne), qorders(ne), nrefs(ne)
      integer, intent(in) :: nqpts
      real *8, intent(out) :: qpts(3,nqpts), qnormals(3,nqpts)
      real *8, intent(out) :: qwts(nqpts)

      integer i, nq, np, nqp, nmax, j, jstart
      integer, allocatable :: nqpts_elem(:)
      integer, allocatable :: iqstart(:)
      real *8, allocatable :: qpts_loc(:,:), qwts_loc(:)
      integer nvlocmax, nclocmax
      integer, allocatable :: nvloc(:)
      real *8, allocatable :: vloc(:,:), coefsloc(:,:)
      

      allocate(nqpts_elem(ne))
      allocate(nvloc(ne))
      allocate(iqstart(ne+1))
!$OMP DO PARALLEL DEFAULT(SHARED) PRIVATE(i, nq, nqp, np)
      do i = 1,ne
        np = nrefs(i)*nrefs(i)
        nq = qorders(i)
        if (ielemtypes(i).le.10) nqp = (nq + 1)*(nq + 2)/2
        if (ielemtypes(i).gt.10.and.ielemtypes(i).le.20) &
          nqp = (nq + 1)*(nq + 1)

        nqpts_elem(i) = nqp*np
        nvloc(i) = umesh_elem_se(2,i) - umesh_elem_se(1,i) + 1
      enddo
!$OMP END PARALLEL DO

      iqstart(1) = 1
      call cumsum(ne, nqpts_elem, iqstart(2))
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i)       
      do i = 2,ne+1
        iqstart(i) = iqstart(i) + 1
      enddo
!$OMP END PARALLEL DO   

      nmax = maxval(nqpts_elem)
      nvlocmax = maxval(nvloc)
      nclocmax = nvlocmax

      iadd = 0 
      do i=1,ne
        if(ielemtypes(i).eq.13) iadd = 1
      enddo
      nclocmax = nclocmax + iadd
      
      allocate(qpts_loc(2,nmax), qwts_loc(nmax))
      allocate(vloc(3,nvlocmax))
      allocate(coefsloc(3,nclocmax))
      

!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i, istart, qpts_loc) &
!$OMP PRIVATE(qwts_loc, vloc, j, jind, jstart, ncloc)
      do i = 1,ne
        istart = iqstart(i)
        call get_qnodes_loc(ielemtypes(i), qorders(i), nrefs(i), &
          qpts_loc, qwts_loc)

        do j = 1,nvloc(i) 
          jstart = umesh_elem_se(1,i) 
          jind = umesh_elem_ind(jstart+j-1)
          vloc(1,j) = verts(1,jind)
          vloc(2,j) = verts(2,jind)
          vloc(3,j) = verts(3,jind)
        enddo

        ncloc = nvloc(i)
        if(ielemtypes(i).eq.13) ncloc = ncloc + 1
        
        call get_mesh_coefs(ielemtypes(i), nvloc(i), vloc, ncloc, &
          coefsloc)
!
!  todo: Continue from here
!


      enddo
!$OMP END PARALLEL DO

      return
      end
!
!
!
!
!

      subroutine compute_sigma_tree_mem(ncm, cms, rads, c0, rlam, &
         ndiv, nlevels, nboxes, ltree)
!
!
!   Memory estimator for building tree for computing \sigma(x).
!
!   Given centroid locations and $\sigma_{0}$, this routine creates a
!   bounding box which is a factor of 2 larger than the smallest bounding
!   box that contains all the sources. If the targets lie outside of the
!   bounding box then the Newton solve is already in trouble, and the 
!   surface smoother should abort.
!
!
!  Let y_{j} = cms_{j}, and r_{j} = rads_{j}.
!  Recall that, 
!  \sigma(x) = \sum_{j=1}^{ncm} \sigma_{j} \exp{-|x-y_{j}|^2/(\sigma_{0}^2)}/
!               \sum_{j=1}^{ncm} \exp{-|x-y_{j}|^2/(\sigma_{0}^2)}
!
!  with \sigma_{j} = r_{j}/ rlam, and 
!  \sigma_{0} = c_{0} \max_{j} r_{j}.
!   
!
!  Input arguments
!    - ncm: integer
!        number of centroids
!    - cms: real *8 (3,ncm)
!        xyz coordinates of centroids
!    - rads: real *8 (ncm)
!        radii associated with the centroids
!    - c0: real *8
!        scaling parameter for computing \sigma_{0}
!    - rlam: real *8
!        scaling parameter for defining \sigma_{j}
!    - ndiv: integer
!        subdivision criterion for maximum number of sources. Small would
!        be good in this setting
!
!  Output arguments:
!    - nlevels: integer
!        number of levels in the tree
!    - nboxes: integer
!        number of boxes in the tree
!    - ltree: integer *8
!        length of tree array required

      implicit none
      integer, intent(in) :: ncm
      real *8, intent(in) :: cms(3,ncm), rads(ncm), c0, rlam
      integer, intent(in) :: ndiv
      integer, intent(out) :: nlevels, nboxes
      integer *8, intent(out) :: ltree

      real *8 bs0, cen0(3), targ(3)
      integer nt

      real *8 sigma0
      integer nlmin, ifunif, iper, idivflag, nlmax

!
!  Compute sigma0
!

      call get_sigma0(ncm, rads, c0, sigma0)

      nt = 0 
      targ(1) = 0
      targ(2) = 0
      targ(3) = 0

!
!  Estimate the bounding box for efficient computation of
!  gauss transform
!

      call estimate_bounding_box_sigma(cms, ncm, sigma0, bs0, cen0, &
        nlmax)

      idivflag = 0
      nlmin = 0
      ifunif = 0
      iper = 0
!
!  Estimate tree stuff
!
!
      call pts_tree_mem_bbox(cms, ncm, targ, nt, idivflag, ndiv, &
        nlmin, nlmax, ifunif, iper, bs0, cen0, nlevels, nboxes, ltree)
      
      return
      end
!
!
!
!
!
!
      subroutine compute_sigma_tree(ncm, cms, rads, c0, rlam, &
         ndiv, nlevels, nboxes, ltree, itree, iptr, centers, boxsize)
!
!
!   Build tree for computing \sigma(x).
!
!   Given centroid locations and $\sigma_{0}$, this routine creates a
!   bounding box which is a factor of 2 larger than the smallest bounding
!   box that contains all the sources. If the targets lie outside of the
!   bounding box then the Newton solve is already in trouble, and the 
!   surface smoother should abort.
!
!
!  Let y_{j} = cms_{j}, and r_{j} = rads_{j}.
!  Recall that, 
!  \sigma(x) = \sum_{j=1}^{ncm} \sigma_{j} \exp{-|x-y_{j}|^2/(\sigma_{0}^2)}/
!               \sum_{j=1}^{ncm} \exp{-|x-y_{j}|^2/(2\sigma_{0}^2)}
!
!  with \sigma_{j} = r_{j}/ rlam, and 
!  \sigma_{0} = c_{0} \max_{j} r_{j}.
!   
!
!  Input arguments
!    - ncm: integer
!        number of centroids
!    - cms: real *8 (3,ncm)
!        xyz coordinates of centroids
!    - rads: real *8 (ncm)
!        radii associated with the centroids
!    - c_{0}: real *8
!        scaling parameter for computing \sigma_{0}
!    - rlam: real *8
!        scaling parameter for defining \sigma_{j}
!    - ndiv: integer
!        subdivision criterion for maximum number of sources. Small would
!        be good in this setting
!    - nlevels: integer
!        number of levels in the tree
!    - nboxes: integer
!        number of boxes in the tree
!    - ltree: integer *8
!        length of tree array required
!
!  Output arguments
!    - itree: integer(ltree)
!        tree info
!    - iptr: integer *8 (8)
!        * iptr(1) - laddr
!        * iptr(2) - ilevel
!        * iptr(3) - iparent
!        * iptr(4) - nchild
!        * iptr(5) - ichild
!        * iptr(6) - ncoll
!        * iptr(7) - coll
!        * iptr(8) - ltree
!    - centers: double precision (3,nboxes)
!        xy coordinates of box centers in the oct tree
!    - boxsize: double precision (0:nlevels)
!        size of box at each of the levels
!

      implicit none
      integer, intent(in) :: ncm
      real *8, intent(in) :: cms(3,ncm), rads(ncm), c0, rlam
      integer, intent(in) :: nlevels, nboxes, ndiv
      integer *8, intent(in) :: ltree

      integer, intent(out) :: itree(ltree)
      integer *8, intent(out) :: iptr(8)
      real *8, intent(out) :: boxsize(0:nlevels), centers(3,nboxes)

      real *8 bs0, cen0(3), targ(3)
      integer nt

      real *8 sigma0
      integer nlmin, ifunif, iper, idivflag, nlmax

      nt = 0 
      targ(1) = 0
      targ(2) = 0
      targ(3) = 0
!
!  Compute sigma0
!

      call get_sigma0(ncm, rads, c0, sigma0)

!
!  Estimate the bounding box for efficient computation of
!  gauss transform
!

      call estimate_bounding_box_sigma(cms, ncm, sigma0, bs0, cen0, &
        nlmax)

      idivflag = 0
      nlmin = 0
      ifunif = 0
      iper = 0

      call pts_tree_build_bbox(cms, ncm, targ, nt, idivflag, ndiv, &
        nlmin, nlmax, ifunif, iper, nlevels, nboxes, bs0, cen0, ltree, &
        itree, iptr, centers, boxsize)
      
      
      return
      end
!
!
!  Compute tree lists mem
!
!
      subroutine compute_mnlist1_tree(nlevels, nboxes, ltree, itree, &
         iptr, centers, boxsize, mnlist1)
!
!  estimate the maximum number of boxes in list1 for a given tree. 
!  This is packed and condensed version of computemnlists in the FMM
!  tree code, since none of the other lists are required we discard that
!  information
!
!  Input arguments:
!    - nlevels: integer
!        number of levels in the tree
!    - nboxes: integer
!        number of boxes in the tree
!    - ltree: integer *8
!        length of tree array required
!    - itree: integer(ltree)
!        tree info
!    - iptr: integer *8 (8)
!        * iptr(1) - laddr
!        * iptr(2) - ilevel
!        * iptr(3) - iparent
!        * iptr(4) - nchild
!        * iptr(5) - ichild
!        * iptr(6) - ncoll
!        * iptr(7) - coll
!        * iptr(8) - ltree
!    - centers: double precision (3,nboxes)
!        xy coordinates of box centers in the oct tree
!    - boxsize: double precision (0:nlevels)
!        size of box at each of the levels
!
!  Output arguments:
!    - mnlist1: integer
!        max size of list1 array needed
!
      implicit none
      integer, intent(in) :: nlevels, nboxes
      integer *8, intent(in) :: ltree, iptr(8)
      integer, intent(in) :: itree(ltree)
      real *8, intent(in) :: centers(3,nboxes), boxsize(0:nlevels)
      integer, intent(out) :: mnlist1

      integer mnlist2, mnlist3, mnlist4, isep, mnbors, iper

      mnlist1 = 0
      mnlist2 = 0
      mnlist3 = 0
      mnlist4 = 0
      mnbors = 27

      isep = 1
      iper = 0
      
      call computemnlists(nlevels, nboxes, itree(iptr(1)), boxsize, &
        centers, itree(iptr(3)), itree(iptr(4)), itree(iptr(5)), &
        isep,itree(iptr(6)), mnbors, itree(iptr(7)), iper, mnlist1, &
        mnlist2, mnlist3, mnlist4)
      

      return 
      end

!
!
!  Compute tree lists
!
      subroutine compute_list1_tree(nlevels, nboxes, ltree, itree, &
         iptr, centers, boxsize, mnlist1, nlist1, list1)
!
!  Compute list1 for a given tree. 
!  This is packed and condensed version of computelists in the FMM
!  tree code, since none of the other lists are required we discard that
!  information
!
!  Input arguments:
!    - nlevels: integer
!        number of levels in the tree
!    - nboxes: integer
!        number of boxes in the tree
!    - ltree: integer *8
!        length of tree array required
!    - itree: integer(ltree)
!        tree info
!    - iptr: integer *8 (8)
!        * iptr(1) - laddr
!        * iptr(2) - ilevel
!        * iptr(3) - iparent
!        * iptr(4) - nchild
!        * iptr(5) - ichild
!        * iptr(6) - ncoll
!        * iptr(7) - coll
!        * iptr(8) - ltree
!    - centers: double precision (3,nboxes)
!        xy coordinates of box centers in the oct tree
!    - boxsize: double precision (0:nlevels)
!        size of box at each of the levels
!    - mnlist1: integer
!        max size of list1 array needed
!
!  Output arguments:
!    - nlist1: integer(nboxes)
!        number of boxes in list1 of a given box
!    - list1: integer(mnlist1, nboxes)
!        boxes in list1 of a given box
!
      implicit none
      integer, intent(in) :: nlevels, nboxes
      integer *8, intent(in) :: ltree, iptr(8)
      integer, intent(in) :: itree(ltree)
      real *8, intent(in) :: centers(3,nboxes), boxsize(0:nlevels)
      integer, intent(in) :: mnlist1
      integer, intent(out) :: nlist1(nboxes), list1(mnlist1, nboxes)

      integer mnlist2, mnlist3, mnlist4, isep, mnbors, iper
      integer mnlist1tmp
      integer, allocatable :: nlist2(:), nlist3(:), nlist4(:)
      integer, allocatable :: list2(:,:), list3(:,:), list4(:,:) 

      mnlist1tmp = 0
      mnlist2 = 0
      mnlist3 = 0
      mnlist4 = 0
      mnbors = 27

      isep = 1
      iper = 0
      
      call computemnlists(nlevels, nboxes, itree(iptr(1)), boxsize, &
        centers, itree(iptr(3)), itree(iptr(4)), itree(iptr(5)), &
        isep,itree(iptr(6)), mnbors, itree(iptr(7)), iper, mnlist1tmp, &
        mnlist2, mnlist3, mnlist4)

      allocate(nlist2(nboxes), nlist3(nboxes), nlist4(nboxes))
      allocate(list2(mnlist2,nboxes), list3(mnlist3,nboxes), &
        list4(mnlist4,nboxes))
      
      call computelists(nlevels, nboxes, itree(iptr(1)), boxsize, &
        centers, itree(iptr(3)), itree(iptr(4)), itree(iptr(5)), &
        isep,itree(iptr(6)), mnbors, itree(iptr(7)), iper, nlist1, &
        mnlist1, list1, nlist2, mnlist2, list2, nlist3, mnlist3, &
        list3, nlist4, mnlist4, list4)
      

      return 
      end





      subroutine compute_sigma(ncm, cms, rads, c0, rlam, nt, targs, &
         nlevels, nboxes, ltree, itree, iptr, centers, boxsize, &
         mnlist1, nlist1, list1, sigma, grad_sigma, ier)
!
!  Let x_{i} = targs_{i}, y_{j} = cms_{j}, and r_{j} = rads_{j}.
!  This routine computes
!  \sigma(x) = \sum_{j=1}^{ncm} \sigma_{j} \exp{-|x-y_{j}|^2/(2\sigma_{0}^2)}/
!               \sum_{j=1}^{ncm} \exp{-|x-y_{j}|^2/(\sigma_{0}^2)}
!
!  with \sigma_{j} = r_{j}/ rlam, and 
!  \sigma_{0} = c_{0} \max_{j} r_{j}, and its gradient 
!  at x_{i}. This routine uses a primitive version of a gauss transform
!  where the sources are bin sort on boxes of size 6 \sigma_{0}, 
!  and then doing a direct calculation with all nearest neighbors
!  
!  Input arguments
!    - ncm: integer
!        number of centroids
!    - cms: real *8 (3,ncm)
!        xyz coordinates of centroids
!    - rads: real *8 (ncm)
!        radii associated with the centroids
!    - c_{0}: real *8
!        scaling parameter for computing \sigma_{0}
!    - rlam: real *8
!        scaling parameter for defining \sigma_{j}
!    - nt: integer
!        number of targets
!    - targs: real *8 (3,nt)
!        xyz coordinates of the targets
!    - nlevels: integer
!        number of levels in the tree
!    - nboxes: integer
!        number of boxes in the tree
!    - ltree: integer *8
!        length of tree array required
!    - itree: integer(ltree)
!        tree info
!    - iptr: integer *8 (8)
!        * iptr(1) - laddr
!        * iptr(2) - ilevel
!        * iptr(3) - iparent
!        * iptr(4) - nchild
!        * iptr(5) - ichild
!        * iptr(6) - ncoll
!        * iptr(7) - coll
!        * iptr(8) - ltree
!    - centers: double precision (3,nboxes)
!        xy coordinates of box centers in the oct tree
!    - boxsize: double precision (0:nlevels)
!        size of box at each of the levels
!    - mnlist1: integer
!        max size of list1 array needed
!    - nlist1: integer(nboxes)
!        number of boxes in list1 of a given box
!    - list1: integer(mnlist1, nboxes)
!        boxes in list1 of a given box
!
!
!  Output arguments:
!    - sigma: real *8 (nt)
!        sigma at the target locations
!    - grad_sigma: real *8(3,nt)
!        gradient of sigma at target locations
!    - ier: integer
!        error code, ier = 0, implies successful execution
!                    ier = 2, targets outside bounding box
!     
      implicit none
      integer, intent(in) :: ncm, nt
      real *8, intent(in) :: c0, rlam
      real *8, intent(in) :: cms(3,ncm), rads(ncm), targs(3,nt)
      integer, intent(in) :: nlevels, nboxes
      integer *8, intent(in) :: ltree, iptr(8)
      integer, intent(in) :: itree(ltree)
      real *8, intent(in) :: centers(3,nboxes), boxsize(0:nlevels)
      integer, intent(in) :: mnlist1
      integer, intent(in) :: nlist1(nboxes), list1(mnlist1, nboxes)

      real *8, intent(out) :: sigma(nt), grad_sigma(3,nt)
      integer, intent(out) :: ier

!
!  Temporary variables
!
      real *8, allocatable :: rnum(:), rnum_grad(:,:)
      real *8, allocatable :: rden(:), rden_grad(:,:)
      real *8, allocatable :: charges(:)
      real *8 radmax, sigma0
      real *8, allocatable :: cmssort(:,:), targsort(:,:)
      real *8, allocatable :: radssort(:)
      real *8, allocatable :: sigmasort(:), grad_sigmasort(:,:)
      integer, allocatable :: isrcse(:,:), itargse(:,:)
      integer, allocatable :: isrc(:), itarg(:)
      integer, allocatable :: iboxtarg(:)
      integer *8, allocatable :: icosttarg(:)
      integer *8, allocatable :: icosttarg_cum(:)
      integer *8 ntarg8
      integer nthd, max_num_comp_threads, omp_get_max_threads

      integer i, j, k, l, ifout
      integer ibox, ilev, iss, istart, isend, itt, itstart, itend, ithd
      integer jbox, jlev, nchild, ncoll
      real *8 dx, dy, dz, rr2, dmax, dmax2, sigma02, rfac
      real *8 rexp, rinv, rinv2, rtmp
      integer, allocatable :: ibpts(:)


!
!  Compute sigma0, \sigma_{j} which is stored in charges,
!  and initialize the numerator and denominator of 
!  the sigma evaluator
!

      call get_sigma0(ncm, rads, c0, sigma0)

      allocate(charges(ncm))
      allocate(rnum(nt), rnum_grad(3,nt), rden(nt), rden_grad(3,nt))
      allocate(cmssort(3,ncm), radssort(ncm), targsort(3,nt))
      allocate(sigmasort(nt), grad_sigmasort(3,nt))
      allocate(isrcse(2,nboxes), itargse(2,nboxes))
      allocate(isrc(ncm), itarg(nt), iboxtarg(nt), icosttarg(nt))
      allocate(icosttarg_cum(nt))

      ifout = 0
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,dx,dy,dz)
      do i=1,nt
        dx = targs(1,i) - centers(1,1)
        dy = targs(2,i) - centers(2,1)
        dz = targs(3,i) - centers(3,1)

        if (abs(dx).gt.boxsize(0)/2) ifout = 1
        if (abs(dy).gt.boxsize(0)/2) ifout = 1
        if (abs(dz).gt.boxsize(0)/2) ifout = 1
      enddo
!$OMP END PARALLEL DO
      
      if (ifout.eq.1) then
        print *, "In compute_sigma: Targets outside bounding box"
        ier = 2
        sigma = 0
        grad_sigma = 0
        return
      endif



      call pts_tree_sort(ncm, cms, itree, ltree, nboxes, nlevels, &
        iptr, centers, isrc, isrcse)
      
      
      call pts_tree_sort(nt, targs, itree, ltree, nboxes, nlevels, &
        iptr, centers, itarg, itargse)

      call dreorderf(3, ncm, cms, cmssort, isrc)
      call dreorderf(1, ncm, rads, radssort, isrc)
      
      call dreorderf(3, nt, targs, targsort, itarg)

      
      
!$OMP PARALLEL DO DEFAULT(SHARED) 
      do i=1,ncm
         charges(i) = radssort(i)/rlam
      enddo
!$OMP END PARALLEL DO


!$OMP PARALLEL DO DEFAULT(SHARED)
      do i=1,nt
        rnum(i) = 0
        rnum_grad(1,i) = 0
        rnum_grad(2,i) = 0
        rnum_grad(3,i) = 0

        rden(i) = 0
        rden_grad(1,i) = 0
        rden_grad(2,i) = 0
        rden_grad(3,i) = 0
      enddo
!$OMP END PARALLEL DO
!
      sigma02 = sigma0**2
      dmax2 = sigma0**2*log(1.0d16)

      rfac = -2.0d0/sigma02
!
!
!  Better openmp partition possible and needed
!
!  step 1: determine a box id for each target
!  step 2: determine approx computational load for each target
!  step 3: compute cumulative sum of cost
!  step 4: split the target array into chunks of equal load, write
!          analog of lower_bound routine which does a binary
!          search
!  step 5: loop over number of threads with each thread responsible
!          for the current chunk of work


!  step 1: determine which box each target lives
!
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ibox, nchild, itstart, itend, itt)
      do ibox = 1,nboxes
         nchild = itree(iptr(4) + ibox-1)
         if (nchild.eq.0) then
           itstart = itargse(1,ibox)
           itend = itargse(2,ibox)
           do itt = itstart, itend
             iboxtarg(itt) = ibox
           enddo
         endif
      enddo
!$OMP END PARALLEL DO

!
!  step 2: determine approx computational load for each target
!
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i, ibox, ilev, ncoll, j, jbox) &
!$OMP PRIVATE(jlev)
      do i=1,nt
        ibox = iboxtarg(i)
        ilev = itree(iptr(2)+ibox-1)
        icosttarg(i) = 0
        ncoll = itree(iptr(6)+ibox-1)
        do j = 1,ncoll
          jbox = itree(iptr(7)+27*(ibox-1)+j-1)
          icosttarg(i) = icosttarg(i) + &
            isrcse(2,jbox) - isrcse(1,jbox) + 1
        enddo

        do j=1,nlist1(ibox)
          jbox = list1(j,ibox)
          jlev = itree(iptr(2)+jbox-1)
          if(jlev.lt.ilev) then
            icosttarg(i) = icosttarg(i) + &
              isrcse(2,jbox) - isrcse(1,jbox) + 1
          endif
        enddo
      enddo
!$OMP END PARALLEL DO
!
!  step 3: compute cumulative cost
!
      ntarg8 = nt
      call cumsum8(ntarg8, icosttarg, icosttarg_cum)

!
!  step 4: determine breakpoints of equal load
!
      nthd = 1
!$      nthd = omp_get_max_threads()
      allocate(ibpts(nthd+1))
      ibpts(1) = 0
      call get_break_pts(nt, icosttarg_cum, nthd, ibpts(2))
      

!
!  step 5: now start the load balanced computation
!
!
!$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(STATIC) PRIVATE(ithd, i, ibox) &
!$OMP PRIVATE(ilev, ncoll, j, jbox, jlev, iss, dx, dy, dz, rr2, rexp, rtmp)
      do ithd = 1,nthd
        do i = ibpts(ithd)+1,ibpts(ithd+1)
          ibox = iboxtarg(i)
          ilev = itree(iptr(2)+ibox-1)
          ncoll = itree(iptr(6)+ibox-1)
          do j = 1,ncoll
            jbox = itree(iptr(7)+27*(ibox-1)+j-1)
            do iss = isrcse(1,jbox),isrcse(2,jbox)
              dx = targsort(1,i) - cmssort(1,iss)
              dy = targsort(2,i) - cmssort(2,iss)
              dz = targsort(3,i) - cmssort(3,iss)
              rr2 = dx**2 + dy**2 + dz**2
              if (rr2.le.dmax2) then
                rexp = exp(-rr2/sigma02)
                rtmp = charges(iss)*rexp
                rnum(i) = rnum(i) + rtmp 
                rden(i) = rden(i) + rexp

                dx = dx*rfac
                dy = dy*rfac
                dz = dz*rfac
                rnum_grad(1,i) = rnum_grad(1,i) + rtmp*dx
                rnum_grad(2,i) = rnum_grad(2,i) + rtmp*dy
                rnum_grad(3,i) = rnum_grad(3,i) + rtmp*dz

                rden_grad(1,i) = rden_grad(1,i) + rexp*dx
                rden_grad(2,i) = rden_grad(2,i) + rexp*dy
                rden_grad(3,i) = rden_grad(3,i) + rexp*dz
              endif
            enddo
          enddo

          
          do j=1,nlist1(ibox)
            jbox = list1(j,ibox)
            jlev = itree(iptr(2)+jbox-1)
            if(jlev.lt.ilev) then
              do iss = isrcse(1,jbox),isrcse(2,jbox)
                dx = targsort(1,i) - cmssort(1,iss)
                dy = targsort(2,i) - cmssort(2,iss)
                dz = targsort(3,i) - cmssort(3,iss)
                rr2 = dx**2 + dy**2 + dz**2
                if (rr2.le.dmax2) then
                  rexp = exp(-rr2/sigma02)
                  rtmp = charges(iss)*rexp
                  rnum(i) = rnum(i) + rtmp 
                  rden(i) = rden(i) + rexp

                  dx = dx*rfac
                  dy = dy*rfac
                  dz = dz*rfac
                  rnum_grad(1,i) = rnum_grad(1,i) + rtmp*dx
                  rnum_grad(2,i) = rnum_grad(2,i) + rtmp*dy
                  rnum_grad(3,i) = rnum_grad(3,i) + rtmp*dz

                  rden_grad(1,i) = rden_grad(1,i) + rexp*dx
                  rden_grad(2,i) = rden_grad(2,i) + rexp*dy
                  rden_grad(3,i) = rden_grad(3,i) + rexp*dz
                endif
              enddo
            endif
          enddo
        enddo
      enddo
!$OMP END PARALLEL DO


!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i, rinv, rinv2)
      do i=1,nt
        rinv = 1.0d0/rden(i)
        rinv2 = rinv*rinv
        sigmasort(i) = rnum(i)*rinv
        grad_sigmasort(1,i) = (rden(i)*rnum_grad(1,i) -  &
                                rnum(i)*rden_grad(1,i))*rinv2
        grad_sigmasort(2,i) = (rden(i)*rnum_grad(2,i) -  &
                                rnum(i)*rden_grad(2,i))*rinv2
        grad_sigmasort(3,i) = (rden(i)*rnum_grad(3,i) -  &
                                rnum(i)*rden_grad(3,i))*rinv2
      enddo
!$OMP END PARALLEL DO

      call dreorderi(1, nt, sigmasort , sigma, itarg)
      call dreorderi(3, nt, grad_sigmasort, grad_sigma, itarg)

      return
      end




!
!
!  Auxilliary helper routines
!
!
      subroutine get_sigma0(ncm, rads, c0, sigma0)
!
!  Given bounding radii of spheres centered at centroids
!  of input mesh, compute $\sigma_{0}$, the variance
!  used to compute the target dependent mollifying width
!  $\sigma(x)$
!
!  Input arguments
!    - ncm: integer
!        number of centroids
!    - rads: real *8 (ncm)
!        radii associated with the centroids
!    - c0: real *8
!        scaling parameter for computing \sigma_{0}
!
!  Output arguments:
!    - sigma0: real *8 
!        \sigma_{0} = c_{0} \max_{j} rads_{j}.
!
      implicit none
      integer, intent(in) :: ncm
      real *8, intent(in) :: rads(ncm), c0
      real *8, intent(out) :: sigma0

      real *8 radmax

      radmax = maxval(rads)
      sigma0 = c0*radmax

      return
      end
!
!
!
!
!
      subroutine estimate_bounding_box_sigma(cms, ncm, sigma0, bs0, &
        cen0, nlmax)
!
!  This subroutine estimates the bounding box which contains
!  all the source points. The bounding box is then scaled by a factor of 2, 
!  and a further factor such that the leaf levels are always 
!  sqrt(1/eps)*sigma0 or a multiple of that
!
!  Input arguments
!    - ncm: integer
!        number of centroids
!    - cms: real *8 (3,ncm)
!        xyz coordinates of centroids
!    - sigma0: real *8
!        Variance of Gauss transform for computing $\sigma(x)$
!
!  Output arguments:
!    - bs0: real *8
!        size of bounding box containing the origin to be used
!    - cen0: real *8(3)
!        center of bounding box
!    - nlmax: integer
!        max number of levels for which tree should be refined
!    
      implicit none
      integer, intent(in) :: ncm
      real *8, intent(in) :: cms(3,ncm), sigma0
      real *8, intent(out) :: bs0, cen0(3)
      integer, intent(out) :: nlmax

      integer levcut, nt
      real *8 dc, dl, targ(3)

      nt = 0
      targ(1) = 0
      targ(2) = 0
      targ(3) = 0

!  Estimate bounding box without any understanding of \delta
!  and just extent of sources
      call estimate_bounding_box(cms, ncm, targ, nt, bs0, cen0)

!  Double boxsize to account for targets being possibly in a larger 
!  region in the future
      bs0 = 2*bs0
     
!
!  Now adjust boxsize to be consistent with the cutoff level
!
      dc = sigma0*sqrt(log(1.0d16))
      dl = log(bs0/dc)/log(2.0d0)
      levcut = int(dl)
      

      if (bs0.ge.dc) then
        levcut = levcut + 1
        bs0 = 2**levcut*dc
      endif

      if (levcut.ge.0) then
        nlmax = levcut 
      else
        nlmax = 0
      endif

      return
      end
!
!
!
!
!
!
      subroutine get_break_pts(n, icost_cum, nthd, ibpts)
!
!  Given a cumulative cost function in icost_sum, this routine
!  finds break points such that icost_cum(ibpts(i+1)) - icost_cum(ibpts(i)) 
!  is nearly constant
!
!  Input arguments:
!    - n: integer
!        size of cumulative cost array
!    - icost_cum: integer *8 (n)
!        cumulative cost
!    - nthd: integer
!        number of partitions
!
!  Output arguments:
!    - ibpts: integer (nthd)
!        break points of equal work.
!        ibpts(i) is such that icost_cum(ibpts(i)) = icost_cum(n)/nthd
!        
!
      implicit none
      integer, intent(in) :: n
      integer *8, intent(in) :: icost_cum(n)
      integer, intent(in) :: nthd
      integer, intent(out) :: ibpts(nthd)
      
      integer i, iuse, il, ir, niter, j
      integer *8 icost_tot, itest

      real *8 rtmp

      icost_tot = icost_cum(n)
      niter = log(n+0.0d0)/log(2.0d0)+2

!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(itest,il,ir,j,rtmp,iuse)
      do i=1,nthd
         itest = icost_tot*i/nthd

         il = 1
         ir = n
         ibpts(i) = 1
!
!  Start binary search now
!
         do j = 1, niter
           rtmp = (il+ir)/2.0d0
           iuse = ceiling(rtmp)
           if(iuse.eq.0) iuse = 1
           if (icost_cum(iuse).ge.itest) then
             ir = iuse
           else
             il = iuse
           endif
         enddo
         
         if(abs(il-ir).gt.1) then
           print *, "In get_break_pts"
           print *, "something bad happened"
         else
           ibpts(i) = ir
         endif
      enddo
!$OMP END PARALLEL DO
      return
      end
!
!
!
!
      subroutine cumsum8(n, a, b)
!
!  Integer *8 version of single thread version of cumsum
!
      implicit none
      integer *8 n, a(n), b(n), i, isum

      isum = 0
      do i = 1,n
        isum = isum + a(i)
        b(i) = isum
      enddo

      return
      end
