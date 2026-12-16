!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!                 INTERNAL MODULE                  !!
!!           Fortran Module: meshparams             !!
!!                                                  !!
!!  - Define mesh variables                         !!
!!  - Set the main functions for priority queues    !!
!!                                                  !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

module meshparams

  implicit none

  integer, dimension(:), allocatable :: FVnNb           ! Number of vertex neighbors
  integer, dimension(:), allocatable :: FVgnNb           ! Number of global vertex neighbors
  integer, dimension(:,:), allocatable :: FVnID          ! Index of vertex neighbors
  integer, dimension(:,:), allocatable :: FVgnID          ! Index of global vertex neighbors (neighbour, vertex)
  integer, dimension(:,:), allocatable :: FVnIDfNb         ! Index of vertex neighbors connected face nb  
  double precision, dimension(:), allocatable :: FVarea    ! Voronoi area
  double precision, dimension(:,:), allocatable :: FVeLgt   ! Length btw vertex
  double precision, dimension(:,:), allocatable :: FVvDist   ! Voronoi edge length
  double precision, dimension(:, :), allocatable :: lcoords     ! Vertex coordinates
  double precision, dimension(:, :, :), allocatable :: faceVec  ! Voronoi edge normal vector
  double precision, dimension(:, :, :), allocatable :: midFace  ! Voronoi edge mid face coordinates
  double precision, dimension(:, :), allocatable :: faceVel  ! Voronoi edge mid face velocity

  ! Flat-vs-curved geometry/velocity branch selector, set from Python via
  ! `setcurvedmesh` to a GLOBALLY consistent value (1 = curved/spherical,
  ! 0 = flat/euclidean — used for both a planar mesh AND an intrinsically-flat
  ! cylinder). -1 (default) falls back to the legacy per-rank inference from
  ! lcoords(1,3), which is partition-DEPENDENT and must not be relied on in
  ! parallel (it breaks cyclic/cylinder runs at MPIsize>1).
  integer :: curvedmesh = -1

  integer, dimension(:), allocatable :: stencilNb
  integer, dimension(:,:), allocatable :: stencilNgb      

  ! Queue node definition: index and elevation
  type node
    integer :: id
    double precision :: Z
  end type

  ! Simple queue node definition: index
  type snode
    integer :: id
  end type

  ! Pit queue node definition: index pit1 and pit2
  type pnode
    integer :: p1
    integer :: p2
  end type

  ! Watershed node definition: index of connected watersheds and lowest elevation
  type wnode
    integer :: id
    integer :: w1
    integer :: w2
    double precision :: Z
  end type

  ! Definition of plain queue (no priority)
  type queue
    type(node), allocatable :: buf(:)
    integer :: n = 0
  contains
    procedure :: pop
    procedure :: push
  end type
  type (queue) :: plainqueue

  ! Definition of simple plain queue (no priority)
  type squeue
    type(snode), allocatable :: buf(:)
    integer :: n = 0
  contains
    procedure :: spop
    procedure :: spush
  end type
  type (squeue) :: simplequeue

  ! Definition of pit plain queue (no priority)
  type ptqueue
    type(pnode), allocatable :: buf(:)
    integer :: n = 0
  contains
    procedure :: ppop
    procedure :: ppush
  end type
  type (ptqueue) :: pitqueue

  ! Definition of watershed queue (no priority)
  type wgraph
    type(wnode), allocatable :: buf(:)
    integer :: n = 0
  contains
    procedure :: wpop
    procedure :: wpush
  end type
  type (wgraph) :: graph
  ! Hash index of the watershed graph: slot -> position in graph%buf (0 =
  ! empty), keyed on the pair (w1, w2); open addressing, linear probing,
  ! power-of-two size. Rebuilt from graph%buf when invalid (after a wpop).
  integer, dimension(:), allocatable :: whash
  integer :: whsize = 0
  logical :: whvalid = .false.

  ! Definition of priority queue functions
  ! The priority is based on the mesh elevation
  type pqueue
    type(node), allocatable :: buf(:)
    integer :: n = 0
  contains
    procedure :: PQpop
    procedure :: PQpush
    procedure :: shiftdown
  end type pqueue
  type(pqueue) :: priorityqueue

  contains

    ! Move the new element down the priority queue
    subroutine shiftdown(this, a)
      class (pqueue)  :: this
      integer :: a, parent, child
      associate (x => this%buf)
      parent = a
      do while(parent*2 <= this%n)
        child = parent*2
        if (child + 1 <= this%n) then
          if (x(child+1)%Z < x(child)%Z ) then
            child = child +1
          end if
        end if
        if (x(parent)%Z > x(child)%Z) then
          x([child, parent]) = x([parent, child])
          parent = child
        else
          exit
        end if
      end do
      end associate
    end subroutine shiftdown
    ! Pop the top element in the priority queue
    function PQpop(this) result (res)
      class(pqueue) :: this
      type(node) :: res
      res = this%buf(1)
      this%buf(1) = this%buf(this%n)
      this%n = this%n - 1
      call this%shiftdown(1)
    end function PQpop
    ! Add a new element to the priority queue
    subroutine PQpush(this, Z, id)
      class(pqueue), intent(inout) :: this
      double precision :: Z
      integer  :: id
      type(node)  :: x
      type(node), allocatable  :: tmp(:)
      integer :: ii, parent
      x%Z = Z
      x%id = id
      this%n = this%n +1
      if (.not.allocated(this%buf)) allocate(this%buf(1))
      if (size(this%buf)<this%n) then
        allocate(tmp(2*size(this%buf)))
        tmp(1:this%n-1) = this%buf
        call move_alloc(tmp, this%buf)
      end if
      this%buf(this%n) = x
      ! Sift the new node UP toward the root while it is smaller than its
      ! parent: O(log n). Replaces the former loop that called shiftdown() on
      ! every ancestor (ii = n/2, n/4, ... 1), which was O(log^2 n) per push and
      ! dominated the serial priority-flood (fill_edges) at high rank counts.
      ! Same resulting min-heap; only the order of exactly-equal-key entries can
      ! differ (heap tie order is implementation-defined regardless).
      ii = this%n
      do while (ii > 1)
        parent = ii / 2
        if (this%buf(ii)%Z < this%buf(parent)%Z) then
          this%buf([ii, parent]) = this%buf([parent, ii])
          ii = parent
        else
          exit
        end if
      end do
    end subroutine PQpush

    ! Pops first values in the watershed graph
    function wpop(this) result (res)
      class(wgraph) :: this
      type(wnode)   :: res
      res = this%buf(1)
      this%buf(1) = this%buf(this%n)
      this%n = this%n - 1
      whvalid = .false.
    end function wpop

    ! Hash slot of a watershed pair (power-of-two table).
    integer function whslot(w1, w2)
      integer, intent(in) :: w1, w2
      integer(kind=8) :: key
      key = int(w1, 8) * 2654435761_8 + int(w2, 8) * 40503_8
      whslot = int(iand(key, int(whsize - 1, 8))) + 1
    end function whslot

    ! Position of the pair (w1, w2) in graph%buf, 0 if absent.
    integer function wfind(this, w1, w2)
      class(wgraph), intent(in) :: this
      integer, intent(in) :: w1, w2
      integer :: h, k
      wfind = 0
      h = whslot(w1, w2)
      do
        k = whash(h)
        if(k == 0) return
        if(this%buf(k)%w1 == w1 .and. this%buf(k)%w2 == w2)then
          wfind = k
          return
        endif
        h = h + 1
        if(h > whsize) h = 1
      enddo
    end function wfind

    ! Rebuild the hash index of graph%buf(1:n) with at least `req` slots.
    subroutine wrehash(this, req)
      class(wgraph), intent(in) :: this
      integer, intent(in) :: req
      integer :: k, h
      whsize = 1024
      do while(whsize < req)
        whsize = 2 * whsize
      enddo
      if(allocated(whash)) deallocate(whash)
      allocate(whash(whsize))
      whash = 0
      do k = 1, this%n
        h = whslot(this%buf(k)%w1, this%buf(k)%w2)
        do while(whash(h) /= 0)
          h = h + 1
          if(h > whsize) h = 1
        enddo
        whash(h) = k
      enddo
      whvalid = .true.
    end subroutine wrehash
    ! Pushes new values in the  watershed graph
    subroutine wpush(this, w1, w2, Z, id)
      ! A pair already in the graph keeps its position and takes the new
      ! (Z, id) only for a strictly lower Z; a new pair is appended. The
      ! pair is found through the hash index (`whash`) instead of a scan of
      ! the whole graph (quadratic in the number of watershed pairs: most of
      ! fill_tile's time on a dissected 500k mesh). Same result and order.
      class(wgraph), intent(inout) :: this
      double precision :: Z
      integer  :: w1, w2, id, k, h
      type(wnode)  :: x
      type(wnode), allocatable  :: tmp(:)
      logical :: add
      if (.not.allocated(this%buf)) allocate(this%buf(1))
      if (.not. whvalid) call wrehash(this, 4 * max(this%n, 1))
      add = .True.
      k = wfind(this, w1, w2)
      if(k > 0)then
        x = this%buf(k)
        if(Z < x%Z)then
          x%Z = Z
          x%id = id
          this%buf(k) = x
        endif
        add = .False.
      endif
      if(add .or. this%n == 0)then
        x%Z = Z
        x%id = id
        x%w1 = w1
        x%w2 = w2
        this%n = this%n+1
        if (size(this%buf)<this%n) then
          allocate(tmp(2*size(this%buf)))
          tmp(1:this%n-1) = this%buf
          call move_alloc(tmp, this%buf)
        end if
        this%buf(this%n) = x
        if(2 * this%n > whsize)then
          call wrehash(this, 4 * this%n)
        else
          h = whslot(w1, w2)
          do while(whash(h) /= 0)
            h = h + 1
            if(h > whsize) h = 1
          enddo
          whash(h) = this%n
        endif
      endif
    end subroutine wpush

    ! Pops first values in pit plain queue
    function ppop(this) result (res)
      class(ptqueue) :: this
      type(pnode)   :: res
      res = this%buf(1)
      this%buf(1) = this%buf(this%n)
      this%n = this%n - 1
    end function ppop
    ! Pushes new values in pit plain queue
    subroutine ppush(this, p1, p2)
      class(ptqueue), intent(inout) :: this
      integer  :: p1
      integer  :: p2
      type(pnode)  :: x
      type(pnode), allocatable  :: tmp(:)
      x%p1 = p1
      x%p2 = p2
      this%n = this%n +1
      if (.not.allocated(this%buf)) allocate(this%buf(1))
      if (size(this%buf)<this%n) then
        allocate(tmp(2*size(this%buf)))
        tmp(1:this%n-1) = this%buf
        call move_alloc(tmp, this%buf)
      end if
      this%buf(this%n) = x
    end subroutine ppush

    ! Pops first values in a simple plain queue
    function spop(this) result (res)
      class(squeue) :: this
      type(snode)   :: res
      res = this%buf(1)
      this%buf(1) = this%buf(this%n)
      this%n = this%n - 1
    end function spop
    ! Pushes new values in a simple plain queue
    subroutine spush(this, id)
      class(squeue), intent(inout) :: this
      integer  :: id
      type(snode)  :: x
      type(snode), allocatable  :: tmp(:)
      x%id = id
      this%n = this%n +1
      if (.not.allocated(this%buf)) allocate(this%buf(1))
      if (size(this%buf)<this%n) then
        allocate(tmp(2*size(this%buf)))
        tmp(1:this%n-1) = this%buf
        call move_alloc(tmp, this%buf)
      end if
      this%buf(this%n) = x
    end subroutine spush

    ! Pops first values in a plain queue
    function pop(this) result (res)
      class(queue) :: this
      type(node)   :: res
      res = this%buf(1)
      this%buf(1) = this%buf(this%n)
      this%n = this%n - 1
    end function pop
    ! Pushes new values in a plain queue
    subroutine push(this, Z, id)
      class(queue), intent(inout) :: this
      double precision :: Z
      integer  :: id
      type(node)  :: x
      type(node), allocatable  :: tmp(:)
      x%Z = Z
      x%id = id
      this%n = this%n +1
      if (.not.allocated(this%buf)) allocate(this%buf(1))
      if (size(this%buf)<this%n) then
        allocate(tmp(2*size(this%buf)))
        tmp(1:this%n-1) = this%buf
        call move_alloc(tmp, this%buf)
      end if
      this%buf(this%n) = x
    end subroutine push

end module meshparams

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!                                                  !!
!!               INTERNAL FUNCTIONS                 !!
!!                                                  !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine spherical2lonlat(xyz, long, lat) 

  double precision, intent(in) :: xyz(3)
  double precision, intent(out) :: long
  double precision, intent(out) :: lat

  double precision :: r
  double precision :: pi = 3.1415926535897932_8

  r = sqrt(xyz(1)*xyz(1) + xyz(2)*xyz(2) + xyz(3)*xyz(3))
  
  lat = asin(xyz(3)/r)*(180.0_8/pi)
  long = atan2(xyz(2),xyz(1))*(180.0_8/pi)

  lat = lat * pi / 180.0_8
  long = long * pi / 180.0_8

  return

end subroutine spherical2lonlat

subroutine great_circle_distance(long1, lat1, long2, lat2, radius, d) 
!*****************************************************************************
! Computes the great circle distance on a spherical body, using the 
! Vincenty algorithm.

  implicit none

  double precision, intent(in) :: long1    !! longitude of first site [rad]
  double precision, intent(in) :: lat1     !! latitude of the first site [rad]
  double precision, intent(in) :: long2    !! longitude of the second site [rad]
  double precision, intent(in) :: lat2     !! latitude of the second site [rad]
  double precision, intent(in) :: radius   !! radius sphere in meters
  double precision, intent(out) :: d       !! great circle distance from 1 to 2 [km]

  double precision :: c1,s1,c2,s2,dlon,clon,slon

  c1   = cos(lat1)
  s1   = sin(lat1)
  c2   = cos(lat2)
  s2   = sin(lat2)
  dlon = long1-long2
  clon = cos(dlon)
  slon = sin(dlon)
  
  d = radius*atan2(sqrt((c2*slon)**2+(c1*s2-s1*c2*clon)**2), &
      (s1*s2+c1*c2*clon))

  return

end subroutine great_circle_distance

subroutine distance(p1, p2, norm)
!*****************************************************************************
! Computes the distance between 2 points along the 2 or 3 dimensions.
  
  use meshparams
  implicit none

  double precision, intent(in) :: p1(3)
  double precision, intent(in) :: p2(3)
  double precision, intent(out) :: norm

  double precision :: vec(3), lon1, lon2, lat1, lat2, radius

  if(p2(3) == 0. .and. p1(3) == 0)then
    vec = p2 - p1
    norm = norm2(vec)
  else
    radius = norm2(p1)
    call spherical2lonlat(p1, lon1, lat1) 
    call spherical2lonlat(p2, lon2, lat2)
    call great_circle_distance(lon1, lat1, lon2, lat2, radius, norm)
  endif 

  return

end subroutine distance

subroutine projecttangentplane(p, v, pv)
!*****************************************************************************
! Project a vector v at point P onto the tangent plane of a sphere at P.
! Parameters:
!   p (array-like): The point on the sphere (x, y, z).
!   v (array-like): The vector to be projected (vx, vy, vz).
! Returns:
!   pv array: The projected vector on the tangent plane.

  implicit none

  double precision, intent(in) :: p(3)
  double precision, intent(in) :: v(3)
  double precision, intent(out) :: pv(3)

  double precision :: n(3), v_dot_n

  ! Calculate the normal vector n at point p (normalized P)
  n = p/norm2(p)
    
  ! Calculate the dot product of v and n
  v_dot_n = dot_product(v, n)
    
  ! Calculate the projection of v onto the tangent plane
  pv = v - v_dot_n * n
    
  return 

end subroutine projecttangentplane
  
subroutine slerpmidpt(p1, p2, mpt)
!*****************************************************************************
! Computes the mid point of an arc based on spherical linear interpolation 
! between 2 points along the 3 dimensions.
! see https://en.wikipedia.org/wiki/Slerp#Quaternion_slerp and 
! https://brsr.github.io/2021/05/01/vector-spherical-geometry.html

  implicit none

  double precision, intent(in) :: p1(3)
  double precision, intent(in) :: p2(3)
  double precision, intent(out) :: mpt(3)

  double precision :: v1(3), v2(3), pt(3), a

  ! Set on the unit sphere
  v1 = p1/norm2(p1)
  v2 = p2/norm2(p2)

  ! Angle subtended by the arc
  a = acos(dot_product(v1, v2))

  pt = sin(0.5*a)*v1/sin(a) + sin(0.5*a)*v2/sin(a)
  mpt = norm2(p1)*pt/norm2(pt)

  return

end subroutine slerpmidpt

subroutine parallel_transport(pt1, pt2, v1, v2)
!*****************************************************************************
! Performs parallel transport along the unique minimizing geodesic connecting p1 and p2, 
! if it exists, on the sphere.    
! pt1: A vector (or column matrix) representing a point on the manifold.
! pt2: A vector (or column matrix) representing a point on the manifold.
! v1: A vector (or column matrix) tangent to p1. 
! v2: A vector tangent to p2.
! Follows: https://rdrr.io/cran/GeodRegr/src/R/others.R

  implicit none

  double precision, intent(in) :: pt1(3)
  double precision, intent(in) :: pt2(3)
  double precision, intent(in) :: v1(3)
  double precision, intent(out) :: v2(3)

  double precision :: p1(3), p2(3), w(3), invar(3), pv1(3), theta
  double precision :: e1(3), e2(3), a, t, magp1, magp2, tang(3)

  call projecttangentplane(pt1, v1, pv1)

  ! Set on the unit sphere
  magp1 = norm2(pt1)
  magp2 = norm2(pt2)
  p1 = pt1/magp1
  p2 = pt2/magp2

  ! Log map
  a = max(min(dot_product(p1, p2), 1.0), -1.0)
  theta = acos(a)
  tang = p2 - a * p1
  t = norm2(tang)
  if(t == 0)then
    w(1:3) = 0
  else
    w = theta * (tang / t)
  endif

  t = norm2(w)
  if(t == 0)then
    v2 = pv1
  else
    e1 = p1
    e2 = w / t
    a = dot_product(pv1, e2)
    invar = pv1 - a * e2
    v2 = a * (cos(t) * e2 - sin(t) * e1) + invar
  endif

  return

end subroutine parallel_transport

subroutine slerpvec(p1, p2, t, vec)
!*****************************************************************************
! Computes the face vector direction based on spherical linear interpolation 
! between 2 points along the 3 dimensions.
! see https://en.wikipedia.org/wiki/Slerp#Quaternion_slerp and 
! https://brsr.github.io/2021/05/01/vector-spherical-geometry.html

  implicit none

  double precision, intent(in) :: p1(3)
  double precision, intent(in) :: p2(3)
  double precision, intent(in) :: t
  double precision, intent(out) :: vec(3)

  double precision :: v1(3), v2(3), newpt(3), a

  ! Set on the unit sphere
  v1 = p1/norm2(p1)
  v2 = p2/norm2(p2)

  ! Angle subtended by the arc
  a = acos(dot_product(v1, v2))

  newpt = sin((1.-t)*a)*v1/sin(a) + sin(t*a)*v2/sin(a)
  vec = (v2-newpt)/norm2(v2-newpt)

  return

end subroutine slerpvec

subroutine striarea( v1, v2, v3, area )
!*****************************************************************************
! Spherical triangle areas computation on the unit sphere.

  implicit none

  double precision, intent(in) :: v1(3)
  double precision, intent(in) :: v2(3)
  double precision, intent(in) :: v3(3)
  double precision, intent(out) :: area

  double precision :: lat1, lon1, lat2, lon2, lat3, lon3
  double precision :: a, b, c
  double precision :: alpha, beta, gamma, E
  double precision :: pi = 3.1415926535897932_8
  double precision :: r

  r = sqrt(v1(1)*v1(1) + v1(2)*v1(2) + v1(3)*v1(3))

  call spherical2lonlat(v1, lon1, lat1) 
  call spherical2lonlat(v2, lon2, lat2) 
  call spherical2lonlat(v3, lon3, lat3) 
  
  ! Calculate the sides of the spherical triangle (arc lengths). The cosines
  ! are clamped to [-1, 1]: round-off can push them just past 1 for a very
  ! short side, and acos then gives NaN (the clamp changes nothing else)
  a = acos(min(1.0_8, max(-1.0_8, sin(lat2)*sin(lat3) + cos(lat2)*cos(lat3)*cos(lon3-lon2))))
  b = acos(min(1.0_8, max(-1.0_8, sin(lat1)*sin(lat3) + cos(lat1)*cos(lat3)*cos(lon3-lon1))))
  c = acos(min(1.0_8, max(-1.0_8, sin(lat1)*sin(lat2) + cos(lat1)*cos(lat2)*cos(lon2-lon1))))

  ! A degenerate triangle (a side of zero length) has zero area. It occurs
  ! in definetin when a mesh triangle is right-angled: its circumcentre is
  ! the midpoint of the hypotenuse, so the sub-triangle (node, midpoint,
  ! circumcentre) is flat, and the angles below would be 0/0 = NaN, which
  ! made the whole Voronoi area of the node NaN (a locally square Fibonacci
  ! lattice, 2026-12-15)
  if(sin(a)*sin(b)*sin(c) <= 0.0_8)then
    area = 0.0_8
    return
  endif

  ! Calculate the angles of the spherical triangle
  alpha = acos(min(1.0_8, max(-1.0_8, (cos(a) - cos(b)*cos(c)) / (sin(b)*sin(c)))))
  beta  = acos(min(1.0_8, max(-1.0_8, (cos(b) - cos(a)*cos(c)) / (sin(a)*sin(c)))))
  gamma = acos(min(1.0_8, max(-1.0_8, (cos(c) - cos(a)*cos(b)) / (sin(a)*sin(b)))))

  ! Calculate the spherical excess
  E = alpha + beta + gamma - pi

  ! Calculate the area of the spherical triangle
  area = E * r**2

end subroutine striarea

subroutine gtriarea(p1, p2, p3, area)
!*****************************************************************************
! Heron's Formula for the area of the triangle

  implicit none

  double precision, intent(in) :: p1(3)
  double precision, intent(in) :: p2(3)
  double precision, intent(in) :: p3(3)
  double precision, intent(out) :: area

  double precision :: x1, x2, x3, y1, y2, y3
  double precision :: l1, l2, l3, p

  x1 = p1(1)
  x2 = p2(1)
  x3 = p3(1)
  y1 = p1(2)
  y2 = p2(2)
  y3 = p3(2)
  
  if(x1 == x2 .and. y1 == y2)then
    area = 0.0
  elseif(x1 == x3 .and. y1 == y3)then
    area = 0.0
  elseif(x2 == x3 .and. y2 == y3)then
    area = 0.0
  else
    l1 = sqrt((x1 - x2)**2 + (y1 - y2)**2)
    l2 = sqrt((x2 - x3)**2 + (y2 - y3)**2)
    l3 = sqrt((x3 - x1)**2 + (y3 - y1)**2)
    p = (l1 + l2 + l3)/2
    area = sqrt(p * (p - l1) * (p - l2) * (p - l3))
  endif

  return

end subroutine gtriarea

subroutine gtriareasphere(p1, p2, p3, area)
!*****************************************************************************
! Area of a triangle on the sphere

  implicit none

  double precision, intent(in) :: p1(3)
  double precision, intent(in) :: p2(3)
  double precision, intent(in) :: p3(3)
  double precision, intent(out) :: area

  double precision :: x1, x2, x3, y1, y2, y3, z1, z2, z3
  double precision :: v1x, v1y, v1z, v2x, v2y, v2z
  double precision :: cross_x, cross_y, cross_z

  x1 = p1(1)
  x2 = p2(1)
  x3 = p3(1)
  y1 = p1(2)
  y2 = p2(2)
  y3 = p3(2)
  z1 = p1(3)
  z2 = p2(3)
  z3 = p3(3)
  
  ! Compute the vectors v1 = P2 - P1 and v2 = P3 - P1
  v1x = x2 - x1
  v1y = y2 - y1
  v1z = z2 - z1

  v2x = x3 - x1
  v2y = y3 - y1
  v2z = z3 - z1

  ! Compute the cross product v1 x v2
  cross_x = v1y * v2z - v1z * v2y
  cross_y = v1z * v2x - v1x * v2z
  cross_z = v1x * v2y - v1y * v2x

  ! Compute the area of the triangle
  area = 0.5 * sqrt(cross_x**2 + cross_y**2 + cross_z**2)

  return

end subroutine gtriareasphere

subroutine euclid(p1, p2, norm)
!*****************************************************************************
! Computes the Euclidean vector norm between 2 points along the 3 dimensions
! based on fortran norm2 function.

  implicit none

  double precision, intent(in) :: p1(3)
  double precision, intent(in) :: p2(3)
  double precision, intent(out) :: norm
  double precision :: vec(3)

  vec = p2 - p1
  norm = norm2(vec)

  return

end subroutine euclid

recursive subroutine quicksort(array, first, last, indices)
!*****************************************************************************
! quicksort routine from http://www.cgd.ucar.edu/pubsoft/TestQuicksort.html
! Reference:
! Nyhoff & Leestma, Fortran 90 for Engineers & Scientists
! (New Jersey: Prentice Hall, 1997), pp 575-577.

  double precision, dimension(:), intent(inout) :: array
  integer, intent(in)  :: first, last
  integer, dimension(:), intent(inout) :: indices

  interface
       subroutine split(array, low, high, mid, indices)
          double precision, dimension(:), intent(inout) :: array
          integer, intent(in) :: low, high
          integer, intent(out) :: mid
          integer, dimension(:), intent(inout) :: indices
       end subroutine split
  end interface

  integer :: mid

  if(first < last)then
    call split(array, first, last, mid, indices)
    call quicksort(array, first, mid-1, indices)
    call quicksort(array, mid+1, last,  indices)
  endif

end subroutine quicksort

subroutine split(array, low, high, mid, indices)
!*****************************************************************************
! used by quicksort from http://www.cgd.ucar.edu/pubsoft/TestQuicksort.html
! Reference:
! Nyhoff & Leestma, Fortran 90 for Engineers & Scientists
! (New Jersey: Prentice Hall, 1997), pp 575-577.

  double precision, dimension(:), intent(inout) :: array
  integer, intent(in) :: low, high
  integer, intent(out) :: mid
  integer, dimension(:), intent(inout) :: indices

  integer :: left, right
  double precision ::  pivot, swap
  integer :: ipivot, iswap

  left = low
  right = high
  pivot = array(low)
  ipivot = indices(low)

  do
    if( left >= right ) exit
    do
      if( left >= right .or. array(right) < pivot ) exit
      right = right - 1
    enddo
    do
      if(left > 12) exit
      if(array(left) > pivot) exit
      left = left + 1
    enddo

    if( left < right )then
      swap  = array(left)
      array(left)  = array(right)
      array(right) = swap
      iswap = indices(left)
      indices(left)  = indices(right)
      indices(right) = iswap
    endif
  enddo

  array(low) = array(right)
  array(right) = pivot
  mid = right
  indices(low) = indices(right)
  indices(right) = ipivot

end subroutine split

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!                                                  !!
!!           GLACIAL FLOW MODEL FUNCTIONS           !!
!!                                                  !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine ice_velocity(nb, hice, zbed, as, glen, vel)
!*****************************************************************************
! Per-cell basal sliding speed magnitude for the SIA ice model.
!
! SIA ice flows down the surface (zbed+hice) gradient, so the basal sliding
! velocity is essentially along the steepest-descent direction; we return the
! magnitude of the largest down-edge sliding velocity at each cell. This is the
! driver for the velocity-based glacial abrasion law E = Kg*|u_b|^l.
!
! Only DOWNHILL edges (ice surface lower at the neighbour, s > 0) count. Until
! 2026-12 the largest |u| over all edges was taken, so a cell at the bottom of
! a hole slid at the speed set by the steep slope UP to its neighbours' ice
! (~s^3), abraded fastest where it was already deepest and dug itself down
! without bound (a 10 km global run: 28 km/yr of sliding, -22 km after 100 kyr
! on the Tibetan Plateau). A cell with no downhill edge has no sliding.

    use meshparams
    implicit none

    integer :: nb
    double precision, intent(in) :: hice(nb)
    double precision, intent(in) :: zbed(nb)
    double precision, intent(in) :: as
    double precision, intent(in) :: glen

    double precision, intent(out) :: vel(nb)

    integer :: k, p, i
    double precision :: hs, midh, nhs, s, us

    vel = 0.
    do k = 1, nb
      if(FVarea(k)>0)then
        hs = zbed(k) + hice(k)
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            i = FVnID(k,p)+1
            midh = 0.5*(hice(k)+hice(i))
            nhs = zbed(i) + hice(i)
            s = (hs-nhs)/FVeLgt(k,p)
            ! Downhill edges only (see the header).
            if(s <= 0.) cycle
            ! Sliding speed along this edge (same form as ice_flux).
            us = as*midh**(glen-1.)*abs(s)**(glen-1.)*s
            if(us > vel(k)) vel(k) = us
          endif
        enddo
      endif
    enddo

    return

end subroutine ice_velocity

subroutine ice_lateral_erosion(nb, hice, zbed, ub, kl, lexp, heps, elat)
!*****************************************************************************
! Lateral glacial erosion of valley WALLS by adjacent fast-sliding ice — the
! explicit term that widens glaciated valleys toward a U-profile (the per-cell
! vertical abrasion alone only deepens the trough).
!
! A 'wall' cell k (little ice of its own, hice(k) <= heps) is eroded by each
! neighbour i that carries ice (hice(i) > heps) and whose ice surface rises
! above the wall bed. The rate uses the neighbour's basal sliding speed ub(i),
! tapered by how much of the wall is in contact with that ice column:
!   taper = min( (zbed(i)+hice(i) - zbed(k)) / hice(i), 1 )   (0 above the ice top)
!   elat(k) = kl * ( max_i ub(i)*taper )^lexp                  (m/yr, >= 0)
! Marine cells are left to the caller to mask. Uses the finite-volume neighbour
! arrays (FVnNb/FVnID/FVvDist) so only true edges contribute.

    use meshparams
    implicit none

    integer :: nb
    double precision, intent(in) :: hice(nb)
    double precision, intent(in) :: zbed(nb)
    double precision, intent(in) :: ub(nb)
    double precision, intent(in) :: kl
    double precision, intent(in) :: lexp
    double precision, intent(in) :: heps
    double precision, intent(out) :: elat(nb)

    integer :: k, p, i
    double precision :: ub_eff, contact, taper, cand

    elat = 0.
    do k = 1, nb
      if(FVarea(k)>0 .and. hice(k)<=heps)then
        ub_eff = 0.
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            i = FVnID(k,p)+1
            if(hice(i)>heps)then
              contact = zbed(i) + hice(i) - zbed(k)
              if(contact>0.)then
                taper = min(contact/hice(i), 1.0)
                cand = ub(i)*taper
                if(cand>ub_eff) ub_eff = cand
              endif
            endif
          endif
        enddo
        if(ub_eff>0.) elat(k) = kl*ub_eff**lexp
      endif
    enddo

    return

end subroutine ice_lateral_erosion

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!                                                  !!
!!   HILLSLOPE AND ADVECTION PROCESSES FUNCTIONS    !!
!!                                                  !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine setmaxnb(nb, maxnb)
!*****************************************************************************
! Get the maximum number of neighbours for each mesh vertice.
! This function is called once during the initialisation phase.

    use meshparams
    implicit none

    integer :: nb

    integer, intent(out) :: maxnb

    integer :: k

    maxnb  = 0
    do k = 1, nb
      if(FVarea(k)>0)then
        maxnb = max(maxnb,FVnNb(k))
      endif
    enddo

    return

end subroutine setmaxnb

subroutine sethillslopecoeff(nb, Kd, dcoeff)
!*****************************************************************************
! Define hillslope coefficients based on a finite volume spatial
! discretisation as proposed in Tucker et al. (2001).

    use meshparams
    implicit none

    integer :: nb

    double precision, intent(in) :: Kd(nb)
    double precision, intent(out) :: dcoeff(nb,13)

    integer :: k, p, n
    double precision :: s1, c, ck, cn, v

    dcoeff = 0.
    do k = 1, nb
      s1 = 0.
      if(FVarea(k)>0)then
        ck = Kd(k)
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            n = FVnID(k,p)+1
            cn = Kd(n)
            c = 0.5*(ck+cn)/FVarea(k)
            v = c*FVvDist(k,p)/FVeLgt(k,p)
            s1 = s1 + v
            dcoeff(k,p+1) = -v
          endif
        enddo
        dcoeff(k,1) = 1.0 + s1
      endif
    enddo

    return

end subroutine sethillslopecoeff

subroutine cellslope(nb, elev, slp)
!*****************************************************************************
! Magnitude of the surface gradient per node, by Green-Gauss on the Voronoi
! cell: grad = (1/A) sum_p 0.5*(z_i - z_k) * n_p * l_p, with n_p the unit
! Delaunay-edge direction (normal to the Voronoi face) and l_p the face
! length. The difference form drops the closed-cell identity sum n_p l_p = 0,
! so open boundary cells are not biased. On a curved (spherical) mesh the
! radial component is removed. A ghost node's value uses a truncated
! neighbourhood: the caller must halo-sync `slp` before it is read across a
! face (see hillslope._form_residual_nl_hillslope).

    use meshparams
    implicit none

    integer :: nb

    double precision, intent(in) :: elev(nb)
    double precision, intent(out) :: slp(nb)

    integer :: k, p, i
    double precision :: g(3), nvec(3), rhat(3)

    slp = 0.
    do k = 1, nb
      if(FVarea(k)>0)then
        g = 0.
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0. .and. FVeLgt(k,p)>0.)then
            i = FVnID(k,p)+1
            nvec = (lcoords(i,1:3) - lcoords(k,1:3))/FVeLgt(k,p)
            g = g + 0.5*(elev(i) - elev(k))*nvec*FVvDist(k,p)
          endif
        enddo
        g = g/FVarea(k)
        if(curvedmesh == 1)then
          rhat = lcoords(k,1:3)/norm2(lcoords(k,1:3))
          g = g - dot_product(g, rhat)*rhat
        endif
        slp(k) = norm2(g)
      endif
    enddo

    return

end subroutine cellslope

subroutine hillslp_nl(nb, elev, kd, slp, exp, n, val)
!*****************************************************************************
! Define non-linear hillslope coefficients based on a finite volume spatial
! discretisation as proposed in Tucker et al. (2001).
!
! The face flux is the linear one, D*(dz/L), times the law's factor q/(D*S)
! evaluated on the face slope MAGNITUDE s = 0.5*(slp_k + slp_i), with `slp`
! the per-node gradient magnitude from `cellslope` (halo-synced). Using the
! edge slope |dz/L| instead (until 2026-11) under-estimates the slope on
! every edge not aligned with the gradient (S*cos(theta)), which raised a
! steady ridge by ~3 % (series) to ~9 % (power law, n=2) on any resolution.

    use meshparams
    implicit none

    integer :: nb

    double precision, intent(in) :: elev(nb)
    double precision, intent(in) :: kd(nb)
    double precision, intent(in) :: slp(nb)
    double precision, intent(in) :: exp
    integer, intent(in) :: n

    double precision, intent(out) :: val(nb)

    integer :: k, p, i, jn
    double precision :: s, c, ck, cn, v, dz, su, fval

    val = 0.
    do k = 1, nb
      if(FVarea(k)>0)then
        ck = kd(k)
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            i = FVnID(k,p)+1
            cn = kd(i)
            c = 0.5*(ck+cn)/FVarea(k)
            v = c*FVvDist(k,p)/FVeLgt(k,p)
            dz = elev(i) - elev(k)
            s = 0.5*(slp(k) + slp(i))
            ! v*dz is the linear face flux D*S (times face length / area);
            ! each law multiplies it by its flux factor q/(D*S). Until
            ! 2026-11 the factors were the slope derivatives dq/dS/D
            ! ((2j+1) series coefficients, n*S^(n-1), (1+f^2)/(1-f^2)^2),
            ! so no option solved its documented law.
            if(n .eq. -1)then
              ! Wang et al. (2024) power law: q = D S^p (p = exp)
              if(s > 0.)then
                val(k) = val(k) + v*dz*(s**(exp-1.))
              endif
            else
              if(n > 0)then
                ! Ganti et al. (2012) truncated series, Barnhart et al.
                ! (2019) Eq. 14: q = D S [1 + (S/Sc)^2 + ... + (S/Sc)^(2(n-1))]
                su = 1.
                fval = s/exp
                do jn = 1, n-1
                  su = su + fval**(2*jn)
                enddo
                val(k) = val(k) + v*dz*su
              else
                ! Andrews and Bucknam (1987) / Roering et al. (1999):
                ! q = D S / (1 - (S/Sc)^2), which diverges at Sc; S/Sc is
                ! capped at 0.8 so the flux stays finite (linear above it)
                fval = min(s/exp, 0.8)
                su = 1. / (1. - fval**2)
                val(k) = val(k) + v*dz*su
              endif
            endif
          endif
        enddo
      endif
    enddo

    return

end subroutine hillslp_nl

subroutine setcurvedmesh(flag)
!*****************************************************************************
! Set the globally-consistent flat-vs-curved branch selector (see the
! `curvedmesh` declaration in meshparams). Called once from Python with a value
! reduced across all ranks (0 = flat/euclidean, incl. the intrinsically-flat
! cylinder; 1 = curved/spherical) so the geometry/velocity discretisation is
! identical on every partition.

  use meshparams
  implicit none

  integer, intent(in) :: flag

  curvedmesh = flag

  return

end subroutine setcurvedmesh

subroutine getfacevelocity(nb, vel)
!*****************************************************************************
! Update the face velocity of each vertex-based voronoi and compute the dot product

  use meshparams
  implicit none

  integer :: nb
  double precision, intent(in) :: vel(nb, 3)

  integer :: k, p, n
  double precision :: v(3), v1(3), v2(3), radius

  if(.not. allocated(faceVel)) allocate(faceVel(nb,12))
  faceVel(:,:) = 0.0
  ! Branch selector: use the globally-consistent `curvedmesh` flag when set
  ! (parallel-safe); otherwise fall back to the legacy per-rank inference.
  radius = 0.
  if(curvedmesh == 1)then
    radius = norm2(lcoords(1,1:3))
  else if(curvedmesh == -1)then
    if(lcoords(1,3) .ne. 0) radius = norm2(lcoords(1,1:3))
  endif

  if(radius == 0.0)then
    do k = 1, nb
      if(FVarea(k)>0)then
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            n = FVnID(k,p)+1
            ! Velocity at the face is taken to be the linear interpolation for each vertex (in a vertex-centered discretisation the dual of the delaunay triangulation i.e. the voronoi mesh has its edges on the middle of the nodes edges)
            v = 0.5 * (vel(k, 1:3) + vel(n, 1:3))
            faceVel(k,p) = dot_product(v(1:3), faceVec(k,p,1:3))
          endif
        enddo
      endif
    enddo
  else
    do k = 1, nb
      if(FVarea(k)>0)then
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            ! Velocity at the face is based on parallel transport on the sphere from the vertex center to the middle of the voronoi edge.
            call parallel_transport(lcoords(k, 1:3), midFace(k,p,1:3), vel(k, 1:3), v1(1:3))
            n = FVnID(k,p)+1
            call parallel_transport(lcoords(n, 1:3), midFace(k,p,1:3), vel(n, 1:3), v2(1:3))
            v = 0.5 * (v1(1:3) + v2(1:3))
            faceVel(k,p) = dot_product(v(1:3), faceVec(k,p,1:3))
          endif
        enddo
      endif
    enddo

  endif

  return

end subroutine getfacevelocity

subroutine advecupwind(nb, dt, lcoeff)
!*****************************************************************************
! Define advection coefficients based on a finite volume spatial
! discretisation using first order upwind scheme solved implicitly.
! See https://link.springer.com/article/10.1007/s13344-016-0039-1

    use meshparams
    implicit none

    integer :: nb

    double precision, intent(in) :: dt
    double precision, intent(out) :: lcoeff(nb,13)

    integer :: k, p
    double precision :: dotv

    lcoeff = 0.

    ! Upwind Scheme for Solving Advection Equations
    do k = 1, nb
      if(FVarea(k)>0)then
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            dotv = faceVel(k,p)
            ! Matrix coefficients
            lcoeff(k,1) = lcoeff(k,1) - 0.5 * dt * (dotv - abs(dotv)) * FVvDist(k,p) / FVarea(k)
            lcoeff(k,p+1) = 0.5 * dt * (dotv - abs(dotv)) * FVvDist(k,p) / FVarea(k)
          endif
        enddo
      endif
      lcoeff(k,1) = 1.0 + lcoeff(k,1)
    enddo

    return

end subroutine advecupwind

subroutine getrange(nb, data, dmin, dmax)
!*****************************************************************************
! For a considered variable get its range based on its neighbors values.

    use meshparams
    implicit none

    integer :: nb
    double precision, intent(in) :: data(nb)

    double precision, intent(out) :: dmin(nb)
    double precision, intent(out) :: dmax(nb)

    integer :: k, p, n

    dmin(1:nb) = data(1:nb)
    dmax(1:nb) = data(1:nb)
    do k = 1, nb
      if(FVarea(k)>0)then
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            n = FVnID(k,p)+1
            dmin(k) = min(dmin(k),data(n))
            dmax(k) = max(dmax(k),data(n))
          endif
        enddo
      endif
    enddo

    return

end subroutine getrange

subroutine adveciioe(nb, dt, nbout, lcoeff, rcoeff)
!*****************************************************************************
! Define advection coefficients based on a finite volume spatial
! discretisation using the Inflow Implicit and Outflow Explicit scheme (I2EO).
! The approach is based on https://www.math.sk/mikula/mo-FVCA6.pdf

  use meshparams
  implicit none

  integer :: nb

  double precision, intent(in) :: dt

  integer, intent(out) :: nbout(nb)
  double precision, intent(out) :: lcoeff(nb,13)
  double precision, intent(out) :: rcoeff(nb,13)

  integer :: k, p
  double precision :: dotv, fluxin, fluxout

  lcoeff = 0.
  rcoeff = 0.
  nbout = 0
  
  ! The inflow implicit and outflow explicit approach is preferred for 2 main reasons: its application to bigger time steps and its non-dependence on the variables to advect in the matrix construction.

  ! Inflow-Implicit/Outflow-Explicit Scheme for Solving Advection Equations
  do k = 1, nb
    if(FVarea(k)>0)then
      do p = 1, FVnNb(k)
        if(FVvDist(k,p)>0.)then
          ! Defining the inward flux (inverse of the dot product btw face normal and velocity) 
          dotv = -faceVel(k,p)
          
          ! Number of nonzero outflows
          if(dotv < 0.) nbout(k) = nbout(k) + 1

          ! Similarly we consider that the advected variable at the face is defined by linear interpolation from each connected vertex.
          fluxin = 0.5 * dt * max(dotv, 0.) * FVvDist(k,p) / FVarea(k)
          fluxout = 0.5 * dt * min(dotv, 0.) * FVvDist(k,p) / FVarea(k)

          ! Left-hand side matrix coefficients (implicit solution)
          lcoeff(k,1) = lcoeff(k,1) + fluxin
          lcoeff(k,p+1) = -fluxin

          ! Right-hand side matrix coefficients (explicit solution)
          rcoeff(k,1) = rcoeff(k,1) - fluxout
          rcoeff(k,p+1) = fluxout
          
        endif
      enddo
    endif
    lcoeff(k,1) = 1.0 + lcoeff(k,1)
    rcoeff(k,1) = 1.0 + rcoeff(k,1)
  enddo

  return

end subroutine adveciioe

subroutine adveciioe2(nb, dt, nbout, var, vmin, vmax, area, lcoeff, rcoeff)
!*****************************************************************************
! Define advection coefficients based on a finite volume spatial
! discretisation using the Inflow Implicit and Outflow Explicit scheme (I2EO).
! The approach is based on https://www.sciencedirect.com/science/article/pii/S0168927414001032
!
! Partition invariance: an owned row's inflow weight thetain(k,p) is taken
! from its neighbour's outflow weight thetaout(n,q), and n may be a GHOST.
! thetaout(n,q) depends on the cell area, the neighbourhood bounds vmin/vmax
! and the outflow-face count nbout AT n; computed from a ghost's truncated
! local stencil they differ from the owner's values. The caller therefore
! passes owner-synced `area`, `vmin`, `vmax` and `nbout` (halo-exchanged),
! and this routine uses `area` instead of the module's local FVarea. The face
! geometry n-k itself is complete locally whenever k is owned.

  use meshparams
  implicit none

  integer :: nb

  double precision, intent(in) :: dt
  integer, intent(in) :: nbout(nb)
  double precision, intent(in) :: var(nb)
  double precision, intent(in) :: vmin(nb)
  double precision, intent(in) :: vmax(nb)
  double precision, intent(in) :: area(nb)
  double precision, intent(out) :: lcoeff(nb,13)
  double precision, intent(out) :: rcoeff(nb,13)

  integer :: k, p, n, q
  double precision :: thetain(nb,12), thetaout(nb,12)
  double precision :: aout, fluxin, fluxout
  double precision :: dotv, val

  lcoeff = 0.
  rcoeff = 0.

  ! Weighting parameter for flux-corrected transport for the stabilized IIOE scheme
  thetaout = 0.5
  do k = 1, nb
    if(area(k)>0)then
      do p = 1, FVnNb(k)
        n = FVnID(k,p)+1
        dotv = -faceVel(k,p)
        aout = min(dotv, 0.) * FVvDist(k,p) 
        if(aout*(var(n) - var(k))>0)then
          val = area(k) * (vmax(k) - var(k))
          val = val / (aout * dt * nbout(k) * (var(n) - var(k)))
          thetaout(k,p) = min(0.5, val)
        elseif(aout*(var(n) - var(k))<0)then
          val = area(k) * (vmin(k) - var(k))
          val = val / (dt * aout * nbout(k) * (var(n) - var(k)))
          thetaout(k,p) = min(0.5, val)
        else
          thetaout(k,p) = 0.5
        endif
      enddo
    endif
  enddo

  thetain = 0.5
  do k = 1, nb
    if(area(k)>0)then
      do p = 1, FVnNb(k)
        n = FVnID(k,p)+1
        q = FVnIDfNb(k,p)
        thetain(k,p) = 1.0 - thetaout(n,q)
      enddo
    endif
  enddo

  ! Inflow-Implicit/Outflow-Explicit Scheme for Solving Advection Equations
  do k = 1, nb
    if(area(k)>0)then
      do p = 1, FVnNb(k)
        if(FVvDist(k,p)>0.)then
          ! Defining the inward flux (inverse of the dot product btw face normal and velocity) 
          dotv = -faceVel(k,p)

          ! Similarly we consider that the advected variable at the face is defined by linear interpolation from each connected vertex.
          fluxin = dt * thetain(k,p) * max(dotv, 0.) * FVvDist(k,p) / area(k)
          fluxout = dt * thetaout(k,p) * min(dotv, 0.) * FVvDist(k,p) / area(k)

          ! Left-hand side matrix coefficients (implicit solution)
          lcoeff(k,1) = lcoeff(k,1) + fluxin
          lcoeff(k,p+1) = -fluxin

          ! Right-hand side matrix coefficients (explicit solution)
          rcoeff(k,1) = rcoeff(k,1) - fluxout
          rcoeff(k,p+1) = fluxout
          
        endif
      enddo
    endif
    lcoeff(k,1) = 1.0 + lcoeff(k,1)
    rcoeff(k,1) = 1.0 + rcoeff(k,1)
  enddo

  return

end subroutine adveciioe2

subroutine fitedges(h, nh, nb)
!*****************************************************************************
! Set edges elevations based on local neighbours.

  use meshparams
  implicit none

  integer :: nb
  double precision, intent(in) :: h(nb)
  double precision, intent(out) :: nh(nb)

  integer :: f, k, p, n, m, t, l, id(nb), id2(nb)
  double precision :: s, val

  nh = 0.0

  id = -1
  m = 1
  do k = 1, nb
    if(h(k) <= -1.e7)then
      s = 0.0
      val = 0.0
      do p = 1, FVnNb(k)
        n = FVnID(k,p)+1
        if(h(n)>-1.e7)then
          s = s + FVeLgt(k,p)
          val = val + FVeLgt(k,p) * h(n)
        endif
      enddo
      if(s > 0.0)then
        nh(k) = val/s
      else
        id(m) = k
        m = m + 1
        nh(k) = -1.e7
      endif
    else
      nh(k) = h(k)
    endif
  enddo

  f = 1
  if(m == 1) f = 0
  
  do while(f == 1)
    l = 1
    id2 = -1
    do t = 1, m
      k = id(t)
      if(k>0)then
        s = 0.0
        val = 0.0
        do p = 1, FVnNb(k)
          n = FVnID(k,p)+1
          if(nh(n)>-1.e7)then
            s = s + FVeLgt(k,p)
            val = val + FVeLgt(k,p) * nh(n)
          endif
        enddo
        if(s > 0.0)then
          nh(k) = val/s
        else
          id2(l) = k
          l = l + 1
        endif
      endif
    enddo

    if(l == 1)then
      f = 0
    else
      m = l
      l = 1
      id = id2
    endif
  enddo

  return
  
end subroutine fitedges

subroutine fctcoeff(h, Kd, dcoeff, nb)
!*****************************************************************************
! Define the nonlinear diffusion coefficients based on a finite volume spatial
! discretisation as proposed in Tucker et al. (2001).

    use meshparams
    implicit none

    integer :: nb
    double precision, intent(in) :: h(nb)
    double precision, intent(in) :: Kd(nb)
    double precision, intent(out) :: dcoeff(nb)

    integer :: k, p, n
    double precision :: c, ck, cn, v

    dcoeff = 0.
    do k = 1, nb
      if(FVarea(k)>0)then
        ck = Kd(k)
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            n = FVnID(k,p)+1
            cn = Kd(n)
            ! No flux across faces where either side has zero diffusivity
            ! (e.g. marine/land interface for the marine-only diffusion).
            if(ck>0.d0 .and. cn>0.d0)then
              c = 0.5*(ck+cn)/FVarea(k)
              v = c*FVvDist(k,p)/FVeLgt(k,p)
              dcoeff(k) = dcoeff(k) - v*h(n)
              dcoeff(k) = dcoeff(k) + v*h(k)
            endif
          endif
        enddo
      endif
    enddo

    return

end subroutine fctcoeff

subroutine jacobiancoeff(h, Kd, Kp, dcoeff, nb)
!*****************************************************************************
! Define the nonlinear jacobian coefficients based on a finite volume spatial
! discretisation as proposed in Tucker et al. (2001).

    use meshparams
    implicit none

    integer :: nb
    double precision, intent(in) :: h(nb)
    double precision, intent(in) :: Kd(nb)
    double precision, intent(in) :: Kp(nb)
    double precision, intent(out) :: dcoeff(nb,13)

    integer :: k, p, n
    double precision :: c, ck, cn, cpk, cpn, v

    dcoeff = 0.
    do k = 1, nb
      if(FVarea(k)>0)then
        ck = Kd(k)
        cpk = Kp(k)
        do p = 1, FVnNb(k)
          if(FVvDist(k,p)>0.)then
            n = FVnID(k,p)+1
            cn = Kd(n)
            cpn = Kp(n)
            ! No flux across faces where either side has zero diffusivity,
            ! matching the gating in fctcoeff so the Jacobian stays consistent.
            if(ck>0.d0 .and. cn>0.d0)then
              c = 0.5*(ck+cn+cpk*(h(k)-h(n)))/FVarea(k)
              v = c*FVvDist(k,p)/FVeLgt(k,p)
              dcoeff(k,1) = dcoeff(k,1) + v
              c = 0.5*(ck+cn+cpn*(h(n)-h(k)))/FVarea(k)
              v = c*FVvDist(k,p)/FVeLgt(k,p)
              dcoeff(k,p+1) = -v
            endif
          endif
        enddo
      endif
    enddo

    return

end subroutine jacobiancoeff

subroutine local_spl(nRcv, elev, rcv, dist, wgt, slp, nb)
!*****************************************************************************
! Compute local slope based on weights and receivers values and ids.

  use meshparams
  implicit none

  integer :: nb

  integer, intent(in) :: nRcv

  integer, intent(in) :: rcv(nb,nRcv)
  double precision, intent(in) :: dist(nb,nRcv)
  double precision, intent(in) :: wgt(nb,nRcv)
  double precision, intent(in) :: elev(nb)

  double precision, intent(out) :: slp(nb)

  integer :: k, p, kk

  slp = 0.

  do k = 1, nb
    do p = 1, nRcv
      if(wgt(k,p)>0)then
        kk = rcv(k,p)+1
        if(elev(k) > elev(kk))then
          slp(k) = slp(k) + wgt(k,p)*(elev(k) - elev(kk))/dist(k,p)
        endif
      endif
    enddo
  enddo

end subroutine local_spl

subroutine local_spl_coeff(nRcv, elev, rcv, dist, wgt, slp, coeffs, nb)
!*****************************************************************************
! Compute local slope based on weights and receivers values and ids as well as
! Jacobian coefficients.

  use meshparams
  implicit none

  integer :: nb

  integer, intent(in) :: nRcv

  integer, intent(in) :: rcv(nb,nRcv)
  double precision, intent(in) :: dist(nb,nRcv)
  double precision, intent(in) :: wgt(nb,nRcv)
  double precision, intent(in) :: elev(nb)

  double precision, intent(out) :: slp(nb)
  double precision, intent(out) :: coeffs(nb, nRcv+1)
  
  integer :: k, p, kk

  slp = 0.
  coeffs = 0.

  do k = 1, nb
    do p = 1, nRcv
      if(wgt(k,p)>0)then  
        kk = rcv(k,p)+1
        if(elev(k) > elev(kk))then
          slp(k) = slp(k) + wgt(k,p)*(elev(k) - elev(kk))/dist(k,p)
          coeffs(k,p+1) = -wgt(k,p)/dist(k,p)
          coeffs(k,1) = coeffs(k,1) + wgt(k,p)/dist(k,p)
        endif
        endif
    enddo
  enddo

end subroutine local_spl_coeff

subroutine mfdreceivers(nRcv, exp, elev, sl, gid, rcv, dist, wgt, nb)
!*****************************************************************************
! Compute receiver characteristics based on multiple flow direction algorithm.
! The exponent is referred to as the flow‐partition exponent following: Quin et al., 2007
! An adaptive approach to selecting a flow‐partition exponent for a multiple‐flow‐direction algorithm
! The larger the value of the exponent, the more similar MFD is to SFD.
! The smaller the value of the exponent, the more spread is the distribution of water across downstream nodes.
!
! The `gid` input is the per-node global ID (consistent across MPI
! decompositions). It is used only to deterministically break EXACT
! ties between equal-slope receivers: the stored slope is perturbed by
! a magnitude-1e-15 multiplicative offset keyed on gid so that quicksort
! produces a reproducible order regardless of how PETSc partitioned
! the mesh. The perturbation is well below KSP-solver precision and
! does not affect physical results. See AGENTS.md > CI contract.

  use meshparams
  implicit none

  interface
    recursive subroutine quicksort(array, first, last, indices)
      double precision, dimension(:), intent(inout) :: array
      integer, intent(in)  :: first, last
      integer, dimension(:), intent(inout) :: indices
    end subroutine quicksort
  end interface

  integer :: nb

  integer, intent(in) :: nRcv
  double precision, intent(in) :: exp
  double precision,intent(in) :: sl
  double precision, intent(in) :: elev(nb)
  integer, intent(in) :: gid(nb)

  integer, intent(out) :: rcv(nb,nRcv)
  double precision, intent(out) :: dist(nb,nRcv)
  double precision, intent(out) :: wgt(nb,nRcv)

  integer :: k, n, p, kk, pb, cnt
  double precision :: slp(12),dst(12),val,slope(12)
  double precision :: e, fexp, lv, b1, b2, dz
  integer :: id(12), pos(12)
  logical :: done

  rcv = -1
  dist = 0.
  wgt = 0.

  do k = 1, nb
    if(elev(k)<=sl)then
      rcv(k,1:nRcv) = k-1
    else
      ! Determination of flow-partition exponent using the maximum downslope gradient (Qin et al. 2007)
      e = 0.
      do p = 1, FVnNb(k)
        n = FVnID(k,p)+1
        if(n>0 .and. FVeLgt(k,p)>0.)then
          val = (elev(k) - elev(n))/FVeLgt(k,p) 
          e = max(val,e) 
        endif
      enddo
      if(e>0)then
        fexp = 5.0 * min(e,1.0) + exp
      else
        fexp = 1.0
      endif
      ! fexp = exp
      ! Single flow direction: the receiver is the neighbour with the largest
      ! dz**fexp / L and its weight is exactly 1. Rank on the logarithm
      ! fexp*log(dz) - log(L) (one log instead of a pow per neighbour). When
      ! the two best are within 1e-9 (relative) of each other, or dz**fexp
      ! could underflow, the exact path below decides, with its gid
      ! tie-break, so the receivers are the same bit for bit.
      done = .false.
      if(nRcv == 1)then
        cnt = 0
        pb = 0
        b1 = -huge(1.d0)
        b2 = -huge(1.d0)
        done = .true.
        do p = 1, FVnNb(k)
          n = FVnID(k,p)+1
          if(n>0 .and. FVeLgt(k,p)>0.)then
            dz = elev(k) - elev(n)
            if(dz>0.)then
              lv = fexp * log(dz)
              if(lv < -700.d0)then
                done = .false.
              endif
              lv = lv - log(FVeLgt(k,p))
              cnt = cnt + 1
              if(lv > b1)then
                b2 = b1
                b1 = lv
                pb = p
              elseif(lv > b2)then
                b2 = lv
              endif
            endif
          endif
        enddo
        if(cnt >= 2 .and. b1 - b2 < 1.d-9) done = .false.
        if(done)then
          if(cnt == 0)then
            rcv(k,1) = k-1
          else
            rcv(k,1) = FVnID(k,pb)
            dist(k,1) = FVeLgt(k,pb)
            wgt(k,1) = 1.d0
          endif
        endif
      endif
      if(done) cycle
      slp = 0.
      id = 0
      val = 0.
      kk = 0
      do p = 1, FVnNb(k)
        n = FVnID(k,p)+1
        if(n>0 .and. FVeLgt(k,p)>0.)then
          val = (elev(k) - elev(n))**fexp/FVeLgt(k,p)
          if(val>0.)then
            kk = kk + 1
            ! Deterministic exact-tie break for parallel reproducibility:
            ! perturb val by a magnitude-1e-15 multiplicative offset keyed
            ! on the neighbour's GLOBAL id (consistent across decompositions).
            ! Lower gid -> larger stored slope, so the lower-gid neighbour
            ! wins when two slopes are exactly equal. The relative magnitude
            ! is well below KSP precision so real slope differences still
            ! dominate the ordering. Fixes EXACT ties only; near-ties from
            ! KSP-solver noise remain a separate question (see AGENTS.md).
            slp(kk) = val * (1.0d0 - 1.0d-15 * dble(gid(n)))
            id(kk) = n-1
            dst(kk) = FVeLgt(k,p)
          endif
        endif
      enddo

      if(kk == 0)then
        rcv(k,1:nRcv) = k-1
      elseif(kk <= nRcv)then
        val = 0.
        rcv(k,1:nRcv) = k-1
        do p = 1, kk
          rcv(k,p) = id(p)
          dist(k,p) = dst(p)
          val = val + slp(p)
        enddo
        do p = 1, nRcv
          wgt(k,p) = slp(p) / val
        enddo
      else
        rcv(k,1:nRcv) = k-1
        ! Sort the slopes carrying the ORIGINAL SLOT of each neighbour, then
        ! read both the receiver id and its edge length through it. Sorting
        ! `id` alone (as before 2026-10) left `dst` in FVnID order, so each
        ! receiver got the distance of whichever neighbour sat in that slot
        ! (sometimes not a receiver): a wrong slope in every SPL eroder,
        ! partition-dependent because FVnID order is per-rank.
        do p = 1, kk
          pos(p) = p
        enddo
        call quicksort(slp,1,kk,pos)
        n = 0
        val = 0.
        slope = 0.
        do p = kk,kk-nRcv+1,-1
          n = n + 1
          slope(n) = slp(p)
          rcv(k,n) = id(pos(p))
          dist(k,n) = dst(pos(p))
          val = val + slp(p)
        enddo
        do p = 1, nRcv
          wgt(k,p) = slope(p)/val
        enddo
      endif
    endif
  enddo

  return

end subroutine mfdreceivers

subroutine mfdrcvrs(nRcv, exp, elev, sl, gid, rcv, dist, wgt, nb)
!*****************************************************************************
! Compute receiver characteristics based on multiple flow direction algorithm for marine environment.
! The exponent is referred to as the flow‐partition exponent following: Quin et al., 2007
! An adaptive approach to selecting a flow‐partition exponent for a multiple‐flow‐direction algorithm
! The larger the value of the exponent, the more similar MFD is to SFD.
! The smaller the value of the exponent, the more spread is the distribution of water across downstream nodes.
!
! The `gid` input is the per-node global ID (consistent across MPI
! decompositions). See `mfdreceivers` above for the exact-tie-break rationale.

  use meshparams
  implicit none

  interface
    recursive subroutine quicksort(array, first, last, indices)
      double precision, dimension(:), intent(inout) :: array
      integer, intent(in)  :: first, last
      integer, dimension(:), intent(inout) :: indices
    end subroutine quicksort
  end interface

  integer :: nb

  integer, intent(in) :: nRcv
  double precision, intent(in) :: exp
  double precision,intent(in) :: sl
  double precision, intent(in) :: elev(nb)
  integer, intent(in) :: gid(nb)

  integer, intent(out) :: rcv(nb,12)
  double precision, intent(out) :: dist(nb,12)
  double precision, intent(out) :: wgt(nb,12)

  integer :: k, n, p, kk, ngbs
  double precision :: fexp,slp(12),dst(12),val,slope(12)
  integer :: id(12), pos(12)

  rcv = -1
  dist = 0.
  wgt = 0.

  do k = 1, nb
    if(elev(k)>sl)then
      ngbs = nRcv
      fexp = exp
    else
      ngbs = 12
      fexp = 0.01
    endif
    slp = 0.
    id = 0
    val = 0.
    kk = 0
    do p = 1, FVnNb(k)
      n = FVnID(k,p)+1
      if(n>0 .and. FVeLgt(k,p)>0.)then
        val = (elev(k) - elev(n))**fexp/FVeLgt(k,p)
        if(val>0.)then
          kk = kk + 1
          ! Deterministic exact-tie break — see `mfdreceivers` for rationale.
          slp(kk) = val * (1.0d0 - 1.0d-15 * dble(gid(n)))
          id(kk) = n-1
          dst(kk) = FVeLgt(k,p)
        endif
      endif
    enddo

    if(kk == 0)then
      rcv(k,1:12) = k-1
    elseif(kk <= ngbs)then
      val = 0.
      rcv(k,1:ngbs) = k-1
      do p = 1, kk
        rcv(k,p) = id(p)
        dist(k,p) = dst(p)
        val = val + slp(p)
      enddo
      ! For marine deposition we don't scale the flow direction distribution
      ! based on slope, rather everything downstream will get an equal proportion
      do p = 1, ngbs
        ! wgt(k,p) = slp(p) / val
        if(slp(p) > 0.)then
          wgt(k,p) = 1. / kk
        endif
      enddo
    else
      rcv(k,1:ngbs) = k-1
      ! Same receiver-distance alignment as mfdreceivers.
      do p = 1, kk
        pos(p) = p
      enddo
      call quicksort(slp,1,kk,pos)
      n = 0
      val = 0.
      slope = 0.
      do p = kk,kk-ngbs+1,-1
        n = n + 1
        slope(n) = slp(p)
        rcv(k,n) = id(pos(p))
        dist(k,n) = dst(pos(p))
        val = val + slp(p)
      enddo
      ! For marine deposition we don't scale the flow direction distribution
      ! based on slope, rather eberything downstream will get an equal proportion
      do p = 1, ngbs
        ! wgt(k,p) = slope(p)/val
        if(slp(p) > 0.)then
          wgt(k,p) = 1. / kk
        endif
      enddo
    endif
  enddo

  return

end subroutine mfdrcvrs

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!                                                  !!
!!            STRATIGRAPHIC FUNCTIONS               !!
!!                                                  !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine strataonesed(n, stratnb, ids, weights, strath, stratz, phis, &
                        nstrath, nstratz, nphis, nb)
!*****************************************************************************
! Record stratigraphic layers through time.

  implicit none

  integer :: nb
  integer, intent(in) :: n
  integer, intent(in) :: stratnb

  integer, intent(in) :: ids(nb,3)
  double precision,intent(in) :: weights(nb,3)

  double precision, intent(in) :: stratz(n,stratnb)
  double precision, intent(in) :: strath(n,stratnb)
  double precision, intent(in) :: phis(n,stratnb)

  double precision, intent(out) :: nstratz(nb,stratnb)
  double precision, intent(out) :: nstrath(nb,stratnb)
  double precision, intent(out) :: nphis(nb,stratnb)

  integer :: k, p, kk
  double precision :: tmp1, tmp2, tmp3, sum_weight

  do k = 1, nb
    sum_weight = weights(k,1) + weights(k,2) + weights(k,3)
    do kk = 1, stratnb
      tmp1 = 0.0
      tmp2 = 0.0
      tmp3 = 0.0
      do p = 1, 3
        tmp1 = tmp1 + weights(k,p)*stratz(ids(k,p)+1,kk)
        tmp2 = tmp2 + weights(k,p)*strath(ids(k,p)+1,kk)
        tmp3 = tmp3 + weights(k,p)*phis(ids(k,p)+1,kk)
      enddo
      nstratz(k,kk) = tmp1/sum_weight
      nstrath(k,kk) = tmp2/sum_weight
      nphis(k,kk) = tmp3/sum_weight
    enddo
  enddo

  return

end subroutine strataonesed

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!                                                  !!
!!             PIT FILLING FUNCTIONS                !!
!!                                                  !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine fill_dir(spill, pitids, h, ptdir, m, n)
!*****************************************************************************
! Perform pit filling on each depression.

  use meshparams
  implicit none

  integer :: m
  integer :: n
  integer, intent(in) :: spill(m)
  integer, intent(in) :: pitids(n)
  double precision, intent(in) :: h(n)
  integer, intent(out) :: ptdir(n)

  integer :: i, k, c
  type (node)  :: ptID
  logical :: flag(n)

  double precision :: one

  one = 1.
  ptdir = -1

  ! Push depression spill over nodes to priority queue
  flag = .False.
  do c = 1, m
    i = spill(c)+1
    flag(i) = .True.
    ptdir(i) = 1
    call priorityqueue%PQpush(one, i)
  enddo

  ! Find closest neighbours to available priority queue node id
  do while(priorityqueue%n>0)
    ptID = priorityqueue%PQpop()
    i = ptID%id
    do k = 1, FVnNb(i)
      c = FVnID(i,k)+1
      if(c>0)then
        if(.not.flag(c) .and. pitids(c) > -1)then
          if(h(c)>=h(i))then
            flag(c) = .True.
            if(ptdir(c)<ptdir(i)+1)then
              ptdir(c) = ptdir(i) + 1
              call priorityqueue%PQpush(ptID%Z+one, c)
            endif
          endif
        endif
      endif
    enddo
  enddo

  return

end subroutine fill_dir

subroutine nghb_dir(pitids, h, ptdir, nptdir, n)
!*****************************************************************************
! Propagate flat-region distance-to-spill across a depression as a RELAXING
! (label-correcting) shortest-path solve. Edges run only toward not-lower flat
! cells (h(c) >= h(i)); every directed node seeds the queue at its current
! distance and a neighbour's distance is LOWERED whenever a shorter path is
! found.
!
! The previous version assigned each node's distance exactly once (a `flag`
! gate) and never revised it. Because the outer driver re-invokes this kernel
! once per pass, re-seeding from the prior `ptdir` plus a one-cell halo, a node
! near a partition boundary could be assigned a distance via a longer
! within-partition path BEFORE the shorter cross-partition distance arrived
! through the halo -- and then keep that stale value forever. So `ptdir` (and
! the flat receivers derived from it in _dirFlats) depended on the MPI cut:
! ~0.17% of nodes on a 5.9M global mesh, which made the assembled (I - W^T)
! flow operator partition-dependent and the flow KSP's "un-drained region"
! vary with rank count. Relaxation removes the set-once freeze: cross-partition
! shortcuts arriving in later passes lower the affected distances, so the
! kernel converges to the true graph distance -- a partition-invariant fixed
! point.

  use meshparams
  implicit none

  integer :: n
  integer, intent(in) :: pitids(n)
  integer,intent(in) :: ptdir(n)
  double precision, intent(in) :: h(n)

  integer, intent(out) :: nptdir(n)

  integer :: i, k, c, di
  type (node)  :: ptID

  ! Start from the current distances (the relaxation base) and seed the queue
  ! with every already-directed node.
  nptdir = ptdir
  do c = 1, n
    if(nptdir(c) > -1)then
      call priorityqueue%PQpush(dble(nptdir(c)), c)
    endif
  enddo

  ! Label-correcting Dijkstra with lazy deletion: skip a popped entry whose
  ! stored priority is staler (larger) than the node's current distance.
  do while(priorityqueue%n>0)
    ptID = priorityqueue%PQpop()
    i = ptID%id
    di = nptdir(i)
    if(int(ptID%Z) > di) cycle
    do k = 1, FVnNb(i)
      c = FVnID(i,k)+1
      if(c>0)then
        if(pitids(c) > -1)then
          if(h(c)>=h(i))then
            if(nptdir(c) < 0 .or. di+1 < nptdir(c))then
              nptdir(c) = di+1
              call priorityqueue%PQpush(dble(di+1), c)
            endif
          endif
        endif
      endif
    enddo
  enddo

  return

end subroutine nghb_dir

subroutine getpitvol(hlvl,elev,pit,id,vol,m,n)
!*****************************************************************************
! Compute the volume of the depressions at different elevations.

  use meshparams
  implicit none

  integer :: m
  integer :: n
  double precision,intent(in) :: hlvl(n,4)
  double precision,intent(in) :: elev(m)
  integer,intent(in) :: pit(m)
  integer,intent(in) :: id(m)
  double precision,intent(out) :: vol(n,4)

  integer :: i, p, k

  vol = 0.

  do i = 1, m
    p = pit(i)
    if(p>-1 .and. id(i)>0)then
      do k = 1, 4
        if(hlvl(p+1,k)>elev(i))then
          vol(p+1,k) = vol(p+1,k)+(hlvl(p+1,k)-elev(i))*FVarea(i)
        endif
      enddo
    endif
  enddo

  return

end subroutine getpitvol

subroutine pits_cons(pitids, pitnb, npitids, m, n)
!*****************************************************************************
! Define consecutive indices for each pits.

  use meshparams
  implicit none

  integer :: m
  integer :: n
  integer,intent(in) :: pitids(m)
  integer,intent(in) :: pitnb(n)
  integer,intent(out) :: npitids(m)

  integer :: i, k

  npitids = pitids
  do i = 1, m
    if(pitids(i)>-1)then
      lp: do k = 1, n
        if(pitids(i)==pitnb(k))then
          npitids(i) = k
          exit lp
        endif
      enddo lp
    endif
  enddo

  return

end subroutine pits_cons

subroutine edge_tile(lvl,border,elev,ledge,nb)
!*****************************************************************************
! Define edges of tile based on provided level, elevation and borders.

  use meshparams
  implicit none

  integer :: nb
  double precision,intent(in) :: lvl
  integer,intent(in) :: border(nb, 2)
  double precision,intent(in) :: elev(nb)
  integer,intent(out) :: ledge(nb)

  integer :: c, p, nc
  double precision :: maxe
  ledge = -1

  ! Local edges
  do c = 1, nb
    if(elev(c) < lvl)then
      maxe = lvl - 1
      lp: do p = 1, FVnNb(c)
        nc = FVnID(c,p)+1
        if(nc > 0)then
          maxe = max(elev(nc),maxe)
          if(maxe >= lvl)then
            exit lp
          endif
        endif
      enddo lp
      if(maxe >= lvl .and. border(c,2) > -1)then
        ledge(c) = border(c,2)+1
      elseif(maxe >= lvl)then
        ledge(c) = 0
      else
        ledge(c) = -2
      endif
    elseif(border(c, 2) > -1)then
      ledge(c) = border(c,2)+1
    endif
  enddo

  return

end subroutine edge_tile

subroutine fill_tile(edge, elev, inids, fillz, labels, graphnb, m, nb)
!*****************************************************************************
! Perform pit filling using a priority queue approach following Barnes (2015).
! This algorithm is ran on each mesh belonging to a single processor.

  use meshparams
  implicit none

  integer :: m
  integer :: nb
  integer,intent(in) :: edge(m,2)
  double precision,intent(in) :: elev(nb)
  integer,intent(in) :: inids(nb)
  double precision,intent(out) :: fillz(nb)
  integer,intent(out) :: labels(nb)
  integer, intent(out) :: graphnb

  integer :: i, k, c, lb1, lb2, nblab
  type (node)  :: ptID

  labels = -1
  fillz = elev

  ! Push edge nodes
  do i = 1, m
    c = edge(i,1) +  1
    call priorityqueue%PQpush(fillz(c), c)
  enddo

  nblab = 1
  do while(priorityqueue%n>0 .or. plainqueue%n>0)

    if(plainqueue%n>0)then
      ptID = plainqueue%pop()
    else
      ptID = priorityqueue%PQpop()
    endif

    i = ptID%id
    if(labels(i)<=0)then
      do k = 1, FVnNb(i)
        c = FVnID(i,k)+1
        if(c>0 .and. inids(c)>0)then
          if(labels(c)>0 .and. fillz(c) <= fillz(i))then
            labels(i) = labels(c)
          endif
        endif
      enddo
      if(labels(i) <= 0)then
        labels(i) = nblab
        nblab = nblab + 1
      endif
    endif

    do k = 1, FVnNb(i)
      c = FVnID(i,k)+1
      if(c>0 .and. inids(c)>0)then
        if(labels(c)>0)then
          if(labels(c) .ne. labels(i))then
            lb1 = labels(c)
            lb2 = labels(i)
            if(labels(c)>labels(i))then
              lb1 = labels(i)
              lb2 = labels(c)
            endif
            if(fillz(c)>fillz(i))then
              call graph%wpush(lb1, lb2, fillz(c), c)
            else
              call graph%wpush(lb1, lb2, fillz(i), i)
            endif
          endif
        else
          labels(c) = labels(i)
          if(fillz(c) <= fillz(i))then
            fillz(c) = fillz(i)
            call plainqueue%push(fillz(c), c)
          else
            call priorityqueue%PQpush(fillz(c), c)
          endif
        endif
      endif
    enddo
  enddo

  ! Push border nodes
  do i = 1, m
    if(edge(i,2) == 0 .or. edge(i,2) == 2 )then
      c = edge(i,1) +  1
      call graph%wpush(labels(c), 0, elev(c), c)
    endif
  enddo

  graphnb = graph%n

  return

end subroutine fill_tile

subroutine fill_edges(nb, cgraph, maxnghbs, nelev, spillrank, spillnodes, spillid, m)
!*****************************************************************************
! This function returns filled graph based on priority flood algorithm.

  use meshparams
  implicit none

  integer :: m
  integer, intent(in) :: nb, maxnghbs
  double precision,intent(in) :: cgraph(m,5)

  integer,intent(out) :: spillrank(nb)
  integer,intent(out) :: spillnodes(nb)
  integer,intent(out) :: spillid(nb)
  double precision,intent(out) :: nelev(nb)

  integer :: k, c, nc, n1, n2, p
  logical :: inFlag(nb)
  integer :: ngbNb(nb)
  type (node)  :: ptID

  integer :: rank(nb,maxnghbs)
  integer :: ranknode(nb)
  integer :: tmp(nb)
  integer :: ngbhArr(nb,maxnghbs)
  integer :: spillnode(nb,maxnghbs)
  double precision :: spill(nb,maxnghbs)
  double precision :: spillz(nb)

  ! Initialise graph as a mesh.
  ! NB: the dense (nb x maxnghbs) arrays ngbhArr/spill/spillnode/rank are NOT
  ! pre-filled. The build loop below populates entries (c, 1..ngbNb(c)) and the
  ! priority-flood only ever reads those same entries (do k = 1, ngbNb(c)), so a
  ! full init is dead work. At high rank counts these fills are O(nb*maxnghbs)
  ! and grow with the number of partition boundaries, so skipping them matters.
  ! Only the O(nb) vectors are initialised — ranknode/spillz/inFlag/nelev and the
  ! spill* outputs are read at indices the build loop may not populate, so they
  ! must stay. tmp is written before read, so it needs no init either.
  inFlag = .False.
  ngbNb = 0
  spillnodes = -1
  spillrank = -1
  nelev = 1.e8
  nelev(1) = -1.e8
  spillz = 1.e8
  ranknode = -1
  spillid = -1
  do k = 1, m
    n1 = int(cgraph(k,1))+1
    n2 = int(cgraph(k,2))+1
    ranknode(n1) = int(cgraph(k,5))
    ngbNb(n1) = ngbNb(n1)+1
    ngbNb(n2) = ngbNb(n2)+1
    ngbhArr(n1,ngbNb(n1)) = n2
    ngbhArr(n2,ngbNb(n2)) = n1
    spill(n1,ngbNb(n1)) = cgraph(k,3)
    spill(n2,ngbNb(n2)) = cgraph(k,3)
    spillnode(n1,ngbNb(n1)) = int(cgraph(k,4))
    spillnode(n2,ngbNb(n2)) = int(cgraph(k,4))
    rank(n1,ngbNb(n1)) = int(cgraph(k,5))
    rank(n2,ngbNb(n2)) = int(cgraph(k,5))
  enddo

  ! Perform pit filling using priority flood algorithm
  inFlag = .False.
  call priorityqueue%PQpush(nelev(1), 1)
  p = 0
  do while(priorityqueue%n > 0)
    ptID = priorityqueue%PQpop()
    c = ptID%id
    if(.not.inFlag(c))then
      p = p+1
      tmp(p) = c
      nelev(c) = ptID%Z
      inFlag(c) = .True.
      do k = 1, ngbNb(c)
        nc = ngbhArr(c,k)
        if(nc>0)then
          if(.not.inFlag(nc))then
            call priorityqueue%PQpush(max(spill(c,k),nelev(c)), nc)
            if(spillid(nc)>=0 .and. max(spill(c,k),nelev(c))<spillz(nc))then
              if(ranknode(c)==rank(c,k))then
                spillnodes(nc) = spillnode(c,k)
                spillid(nc) = c-1
                spillrank(nc) = rank(c,k)
                spillz(nc) = max(spill(c,k),nelev(c))
              endif
            elseif(spillid(nc)<0)then
              if(c==1)then
                spillnodes(nc) = spillnode(c,k)
                spillid(nc) = c-1
                spillrank(nc) = rank(c,k)
                spillz(nc) = max(spill(c,k),nelev(c))
              elseif(ranknode(c)==rank(c,k))then
                spillnodes(nc) = spillnode(c,k)
                spillid(nc) = c-1
                spillrank(nc) = rank(c,k)
                spillz(nc) = max(spill(c,k),nelev(c))
              endif
            endif
          endif
        endif
      enddo
    endif
  enddo

  return

end subroutine fill_edges

subroutine fill_depressions(lvl, dem, fillp, wsh, ggraph, elev, m, nb)
!*****************************************************************************
! Find the fill elevation for each depressions per processors, returning the
! global mesh solution.

  use meshparams
  implicit none

  integer :: m, nb
  integer, intent(in) :: wsh(m)
  double precision, intent(in) :: lvl
  double precision, intent(in) :: dem(m)
  double precision, intent(in) :: fillp(m)
  double precision, intent(in) :: ggraph(nb)

  double precision, intent(out) :: elev(m)

  integer :: k, n

  elev = dem

  do k = 1, m
    if(dem(k)>lvl)then
      n = wsh(k)+1
      ! wsh(k) == -1 (n == 0) means the cell has no assigned watershed/spill,
      ! so it gets no depression fill (elev stays dem, set above). Guard the
      ! 1-indexed ggraph access against that below-bounds read.
      if(n >= 1)then
        if(dem(k) < fillp(k) .and. fillp(k) > ggraph(n))then
          elev(k) = fillp(k)
        elseif(dem(k) <= ggraph(n))then
          elev(k) = ggraph(n)
        endif
      endif
    endif
  enddo

  return

end subroutine fill_depressions

subroutine combine_edges(elev, labels, ins, outs, newgraph, graphnb, m, n)
!*****************************************************************************
! Combine unstructured grids along each edges based on watershed numbers and elevations

  use meshparams
  implicit none

  integer :: m, n
  double precision, intent(in) :: elev(m)
  integer, intent(in) :: labels(m)
  integer, intent(in) :: ins(n)
  integer, intent(in) :: outs(m)

  integer,intent(out) :: graphnb
  double precision,intent(out) :: newgraph(n*12,4)

  integer :: i, c, p, nc, lb1, lb2

  type(wnode)  :: wID
  double precision :: eo

  ! Local edges
  do i = 1, n
    c = ins(i)+1
    do p = 1, FVnNb(c)
      nc = FVnID(c,p)+1
      if(nc > 0)then
        if(outs(nc) > 0)then
          if(labels(c) .ne. labels(nc))then
            eo = max(elev(c),elev(nc))
            if(labels(c)<labels(nc))then
              lb1 = labels(c)
              lb2 = labels(nc)
            else
              lb2 = labels(nc)
              lb1 = labels(c)
            endif
            if(elev(c)>elev(nc))then
              call graph%wpush(lb1, lb2, eo, c)
            else
              call graph%wpush(lb1, lb2, eo, nc)
            endif
          endif
        endif
      endif
    enddo
  enddo

  i = 1
  graphnb = graph%n
  do while(graph%n >0)
    wID = graph%wpop()
    newgraph(i,1) = wID%w1
    newgraph(i,2) = wID%w2
    newgraph(i,3) = wID%Z
    newgraph(i,4) = wID%id-1
    i = i+1
  enddo

  return

end subroutine combine_edges

subroutine graph_nodes(graphnb, newwgraph)
!*****************************************************************************
! This function returns local pit/depression graph.

  use meshparams
  implicit none

  integer,intent(in) :: graphnb
  double precision,intent(out) :: newwgraph(graphnb,4)
  type(wnode)  :: wID
  integer :: p

  p = 1
  do while(graph%n >0)
    wID = graph%wpop()
    newwgraph(p,1) = wID%w1
    newwgraph(p,2) = wID%w2
    newwgraph(p,3) = wID%Z
    newwgraph(p,4) = wID%id-1
    p = p+1
  enddo

  return

end subroutine graph_nodes

subroutine label_pits(lvl, fill, label, nb)
!*****************************************************************************
! This function finds local depression ids based on neighbors elevation.

  use meshparams
  implicit none

  integer :: nb
  double precision,intent(in) :: lvl
  double precision,intent(in) :: fill(nb)

  integer, intent(out) :: label(nb)

  integer :: i, k, c, p, lbl
  logical :: noflow, flag(nb)
  type (snode)  :: ptID

  ! noflows = 0
  label = -1
  flag = .False.
  lbl = 0

  ! Label each depression (lake) as a connected component of equal-fill cells
  ! that contains a depression bottom (a cell with no strictly-lower neighbour).
  ! This labelling is PARTITION-INVARIANT by construction: a cell is labelled iff
  ! it is reachable from a bottom seed through equal-fill connectivity, which
  ! depends only on the (invariant) filled surface, not on the local node order.
  !
  ! Two flag operations were removed from the old version because both made
  ! membership depend on the visit order (= the MPI partition), flipping ~150
  ! rim cells between rank counts on a 5.9M global mesh:
  !  (1) flagging EVERY node on first visit — a flat rim cell visited before its
  !      depression's seed was frozen unlabelled and the later flood skipped it.
  !      Now only seeds and flooded cells are flagged, so a flood always reaches
  !      a rim cell whatever order it is visited in.
  !  (2) flagging a strictly-HIGHER neighbour during the flood — such a cell can
  !      never be a seed (it has the lower flooded cell as a neighbour) and is
  !      never flooded (the flood is equal-fill only), so the flag did nothing
  !      but block that cell from its OWN (higher) lake's flood order-dependently.
  do i = 1, nb
    if(fill(i)>lvl .and. .not. flag(i))then
      noflow = .True.
      lp: do k = 1, FVnNb(i)
        c = FVnID(i,k)+1
        if(c>0)then
          if(fill(i)>fill(c))then
            noflow = .False.
            exit lp
          endif
        endif
      enddo lp
      if(noflow)then
        flag(i) = .True.
        lbl = lbl+1
        label(i) = lbl
        call simplequeue%spush(i)
        do while(simplequeue%n>0)

          ptID = simplequeue%spop()
          p = ptID%id
          do k = 1, FVnNb(p)
            c = FVnID(p,k)+1
            if(c>0)then
              if(fill(c)==fill(p) .and. .not. flag(c))then
                call simplequeue%spush(c)
                label(c) = lbl
                flag(c) = .True.
              endif
            endif
          enddo
        enddo
      endif
    else
      flag(i) = .True.
    endif
  enddo

  return

end subroutine label_pits

subroutine sort_ids(df1, df2, id2, m)
!*****************************************************************************
! Sort pit ids.

  use meshparams
  implicit none

  integer :: m
  integer,intent(in) :: df1(m)
  integer,intent(in) :: df2(m)

  integer, intent(out) :: id2(m)
  integer :: k

  id2 = -1

  do k = 1, m
    if(k == 1)then
      id2(k) = df2(1)
    else
      if(df2(k) == df2(k-1))then
        id2(k) = df1(k-1)
      else
        id2(k) = df2(k)
      endif
    endif
  enddo

  return

end subroutine sort_ids

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!                                                  !!
!!          MESH DECLARATION FUNCTIONS              !!
!!                                                  !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine globalngbhs(nt, cells, nover, n)
!*****************************************************************************
! Build the global vertex-neighbour table (FVgnNb/FVgnID) walked by epsfill.
! FVgnID is stored (neighbour, vertex) so a vertex's neighbours are contiguous
! (epsfill walks them in its inner loop; 2026-11-28).
!
! The table is fixed at maxngbhs slots per vertex, so a vertex of higher degree
! cannot be stored. The excess connections are DROPPED (never written past the
! end of FVgnID, which used to corrupt the heap) and `nover` returns how many
! vertices overflowed; the caller is expected to treat nover > 0 as a fatal
! input-mesh error. FVgnNb is clamped to maxngbhs on exit so a caller that
! ignores nover still cannot walk FVgnID out of bounds.

  use meshparams
  implicit none

  integer :: n
  integer, intent(in) :: nt
  integer, intent(in) :: cells(n, 3)
  ! Number of vertices whose degree exceeds the maxngbhs slots available
  integer, intent(out) :: nover

  integer, parameter :: maxngbhs = 12

  integer :: i, j, q, k, nb, nid, ngb
  integer :: nc(3)

  logical :: newngb

  ! Define mesh parameters
  if(allocated(FVgnID)) deallocate(FVgnID)
  if(allocated(FVgnNb)) deallocate(FVgnNb)
  allocate(FVgnID(maxngbhs,nt))
  allocate(FVgnNb(nt))

  FVgnID = -1
  FVgnNb = 0
  nover = 0

  ! Find all cells surrounding a given vertice
  do i = 1, n
    nc = cells(i,1:3)+1

    ! Each of the 3 vertices of the triangle gets the other 2 as neighbours;
    ! the (j, q/=j) order matches the former unrolled form exactly, so the
    ! stored neighbour order is unchanged.
    do j = 1, 3
      nid = nc(j)
      do q = 1, 3
        if(q == j) cycle
        ngb = nc(q)

        newngb = .True.
        do k = 1, min(FVgnNb(nid), maxngbhs)
          if(FVgnID(k,nid) == ngb) newngb = .False.
        enddo

        if(newngb)then
          nb = FVgnNb(nid) + 1
          FVgnNb(nid) = nb
          ! Out of slots: drop the connection rather than writing past the end
          ! of FVgnID. The count still grows so the overflow can be reported.
          if(nb <= maxngbhs) FVgnID(nb, nid) = ngb
        endif

      enddo
    enddo
  enddo

  ! Report the over-degree vertices, then clamp the counts back into the table
  nover = count(FVgnNb > maxngbhs)
  FVgnNb = min(FVgnNb, maxngbhs)

  return

end subroutine globalngbhs

subroutine freeglobalngbhs()
!*****************************************************************************
! Free the global vertex-neighbour table built by globalngbhs (13 integers per
! MESH node on rank 0). Only the serial marine fill (epsfill, the
! GOSPL_MARINE_FILL=serial fallback) reads it, and it rebuilds the table first
! (2026-11-30).

  use meshparams
  implicit none

  if(allocated(FVgnID)) deallocate(FVgnID)
  if(allocated(FVgnNb)) deallocate(FVgnNb)

  return

end subroutine freeglobalngbhs

subroutine epsfill(sl, elev, fillz, nb)
!*****************************************************************************
! Perform pit filling using a priority queue approach following Barnes (2015).
! This function is done on a single processors.

  use meshparams
  implicit none

  integer :: nb
  double precision,intent(in) :: sl
  double precision,intent(in) :: elev(nb)
  double precision,intent(out) :: fillz(nb)

  logical :: flag(nb)

  integer :: i, k, c

  type (node)  :: ptID
  double precision :: h

  fillz = elev

  ! Push marine edges nodes to priority queue
  flag = .False.
  do i = 1, nb
    if(fillz(i)<sl)then
      flag(i) = .True.
      lp: do k = 1, FVgnNb(i)
        c = FVgnID(k,i)
        if(c>0)then
          if(fillz(c)>=sl)then
            call priorityqueue%PQpush(fillz(i), i)
            exit lp
          endif
        endif
      enddo lp
    endif
  enddo

  ! Perform pit filling using priority total queue
  do while(priorityqueue%n>0)
    ptID = priorityqueue%PQpop()
    i = ptID%id
    do k = 1, FVgnNb(i)
      c = FVgnID(k,i)
      if(c>0)then
        if(.not.flag(c))then
          flag(c) = .True.
          h = nearest(fillz(i), 1.0)
          ! Not a depression
          if(fillz(c)>h)then
            call priorityqueue%PQpush(fillz(c), c)
          ! Find a depression
          else
            fillz(c) = h
            call priorityqueue%PQpush(fillz(c), c)
          endif
        endif
      endif
    enddo
  enddo

  return

end subroutine epsfill

subroutine epsfillpass(sl, elev, own, seed, ngb, fillz, nb, nk)
!*****************************************************************************
! One local pass of the parallel eps-fill (seaplex._epsfillParallel). Each
! owned cell at or above `sl` takes max(elev, nearest(lowest neighbour fill)),
! cells below `sl` keep their elevation, the same rule and the same floating-
! point operations as the serial `epsfill`, whose result is the unique fixed
! point of that rule (every step strictly increases the value). The priority
! flood starts from the `seed` cells with their current `fillz` (the sea cells
! next to land on the first pass, then the ghost cells whose value changed in
! the exchange) and only lowers values (stale heap entries are skipped), so
! repeating it with halo exchanges converges to the serial result exactly.
! Ghost cells (own = 0) are sources only. `ngb` is (neighbour, vertex) with
! 0-based local ids, -1 for no neighbour.

  use meshparams
  implicit none

  integer :: nb, nk
  double precision, intent(in) :: sl
  double precision, intent(in) :: elev(nb)
  integer, intent(in) :: own(nb)
  integer, intent(in) :: seed(nb)
  integer, intent(in) :: ngb(nk, nb)
  double precision, intent(inout) :: fillz(nb)

  integer :: i, k, c
  type (node)  :: ptID
  double precision :: h, cand

  priorityqueue%n = 0
  do i = 1, nb
    if(seed(i) == 1) call priorityqueue%PQpush(fillz(i), i)
  enddo

  do while(priorityqueue%n > 0)
    ptID = priorityqueue%PQpop()
    i = ptID%id
    if(ptID%Z > fillz(i)) cycle
    h = nearest(fillz(i), 1.0)
    do k = 1, nk
      c = ngb(k, i) + 1
      if(c < 1 .or. c > nb) cycle
      if(own(c) == 0) cycle
      if(elev(c) < sl) cycle
      if(elev(c) > h)then
        cand = elev(c)
      else
        cand = h
      endif
      if(cand < fillz(c))then
        fillz(c) = cand
        call priorityqueue%PQpush(cand, c)
      endif
    enddo
  enddo

  return

end subroutine epsfillpass

subroutine updatearea(narea, nb)
!*****************************************************************************
! Update voronoi areas.

  use meshparams
  implicit none

  integer :: nb
  double precision, intent(in) :: narea(nb)

  FVarea = narea

  return

end subroutine updatearea 

subroutine definetin( coords, cells_nodes, cells_edges, edges_nodes, &
                      circumcenter, ngbID, narea, n, nb, m)
!*****************************************************************************
! Compute for a specific triangulation the characteristics of each node and
! associated voronoi for finite volume discretizations

  use meshparams
  implicit none

  integer :: m, n, nb
  integer, intent(in) :: cells_nodes(n, 3)
  integer, intent(in) :: cells_edges(n,3)
  integer, intent(in) :: edges_nodes(m, 2)

  double precision, intent(in) :: coords(nb,3)
  double precision, intent(in) :: circumcenter(3,n)

  integer, intent(out) :: ngbID(nb, 12)
  double precision, intent(out) :: narea(nb)

  integer :: i, n1, n2, k, l, p, eid, cid
  integer :: e, id, nbngbs, ngbIDv
  integer :: nid(2), nc(3), edge(nb, 12)
  integer :: edgeNb(3), edges(3,2), cell_ids(nb, 12)

  double precision :: coords0(3), coordsID(3), cc(3), triarea
  double precision :: midpoint(3), dist, vnorm, radius

  logical :: inside

  ! Define mesh parameters
  if(allocated(FVarea)) deallocate(FVarea)
  if(allocated(FVnID)) deallocate(FVnID)
  if(allocated(FVnNb)) deallocate(FVnNb)
  if(allocated(FVeLgt)) deallocate(FVeLgt)
  if(allocated(FVvDist)) deallocate(FVvDist)
  if(allocated(lcoords)) deallocate(lcoords)
  if(allocated(faceVec)) deallocate(faceVec)
  if(allocated(FVnIDfNb)) deallocate(FVnIDfNb)
  if(allocated(midFace)) deallocate(midFace)
  ! faceVel is allocated lazily in getfacevelocity (guarded by .not.allocated)
  ! and was the ONE FV array never freed here, so it kept the first model's nb
  ! across model instantiations. A later, larger mesh (e.g. orography's 8100
  ! nodes) then overflowed it in getfacevelocity -> heap corruption (ubuntu CI
  ! SIGABRT, silent on macOS). Free it here so it is reallocated at the new nb.
  if(allocated(faceVel)) deallocate(faceVel)

  allocate(FVarea(nb))
  allocate(FVnNb(nb))
  allocate(FVnID(nb,12))
  allocate(FVeLgt(nb,12))
  allocate(FVvDist(nb,12))
  allocate(lcoords(nb,3))
  allocate(faceVec(nb,12,3))
  allocate(FVnIDfNb(nb,12))

  cell_ids = -1
  edge = -1
  FVnNb = 0
  ngbID = -1
  FVeLgt = 0.
  FVvDist = 0.
  FVarea = 0.
  FVnIDfNb = -1

  lcoords = coords
  ! Branch selector: use the globally-consistent `curvedmesh` flag when set
  ! (parallel-safe); otherwise fall back to the legacy per-rank inference. A
  ! cylinder is intrinsically flat, so it MUST take the euclidean branch
  ! (curvedmesh == 0) consistently on every partition.
  radius = 0.
  if(curvedmesh == 1)then
    radius = norm2(lcoords(1,1:3))
  else if(curvedmesh == -1)then
    if(lcoords(1,3) .ne. 0.0) radius = norm2(lcoords(1,1:3))
  endif
  if(radius > 0.)then
    allocate(midFace(nb,12,3))
    midFace = -1.0
  endif

  ! Find all cells surrounding a given vertice
  do i = 1, n
    nc = cells_nodes(i,1:3)+1
    do p = 1, 3
      inside = .False.
      lp: do k = 1, 12
        if( cell_ids(nc(p),k) == i-1 )then
          exit lp
        elseif( cell_ids(nc(p),k) == -1 )then
          inside = .True.
          exit lp
        endif
      enddo lp
      if( inside )then
        cell_ids(nc(p),k)  = i-1
      endif
    enddo
  enddo

  ! Find all edges connected to a given vertice
  do i = 1, m
    n1 = edges_nodes(i,1)+1
    n2 = edges_nodes(i,2)+1
    inside = .False.
    lp0: do k = 1, 12
      if(edge(n1,k) == i-1)then
        exit lp0
      elseif(edge(n1,k) == -1)then
        inside = .True.
        exit lp0
      endif
    enddo lp0
    if( inside )then
      edge(n1,k)  = i-1
      FVnNb(n1) = FVnNb(n1) + 1
    endif
    inside = .False.
    lp1: do k = 1, 12
      if(edge(n2,k) == i-1)then
        exit lp1
      elseif(edge(n2,k) == -1)then
        inside = .True.
        exit lp1
      endif
    enddo lp1
    if( inside )then
      edge(n2,k)  = i-1
      FVnNb(n2) = FVnNb(n2) + 1
    endif
  enddo
  
  do k = 1, nb
    ! Get triangulation edge lengths
    coords0 = coords(k,1:3)
    l = 0
    nbngbs = FVnNb(k)

    do eid = 1, nbngbs
      nid = edges_nodes(edge(k,eid)+1,1:2)
      if( nid(1) == k-1)then
        l = l + 1
        ngbID(k,l) = nid(2)
        coordsID = coords(nid(2)+1,1:3)
      else
        l = l + 1
        ngbID(k,l) = nid(1)
        coordsID = coords(nid(1)+1,1:3)
      endif
      call distance(coords0, coordsID, FVeLgt(k,l))
    enddo

    ! Get voronoi edge lengths
    lp2: do cid = 1, 12
      if( cell_ids(k,cid) == -1 ) exit lp2
      edgeNb(1:3) = cells_edges( cell_ids(k,cid)+1,1:3 )
      do e = 1, 3
        edges(e,1:2) = edges_nodes(edgeNb(e)+1,1:2)
        if( k-1 == edges(e,1) .or. k-1 == edges(e,2))then
          ! Midpoint on an arc of the sphere or on flat mesh
          if(radius > 0)then 
            call slerpmidpt(coords(edges(e,1)+1,1:3), coords(edges(e,2)+1,1:3), &
                    midpoint(1:3))
          else
            midpoint(1:3) = 0.5 * (coords(edges(e,1)+1,1:3)+coords(edges(e,2)+1,1:3))
          endif
          id = -1
          if( edges(e,1) == k-1 )then
            lp3: do i = 1, nbngbs
              ngbIDv = ngbID(k,i)
              if(ngbIDv == edges(e,2))then
                id = i
                exit lp3
              endif
            enddo lp3
          else
            lp4: do i = 1, nbngbs
              ngbIDv = ngbID(k,i)
              if(ngbIDv == edges(e,1))then
                id = i
                exit lp4
              endif
            enddo lp4
          endif
          cc = circumcenter(1:3, cell_ids(k,cid)+1)
          call distance(midpoint(1:3), cc,  dist)
          FVvDist(k,id) = FVvDist(k,id) + dist
          ! Get the tangent vector either from euclidian or spherical formula
          if(radius == 0.0)then
            call euclid(coords0(1:3), midpoint(1:3),  vnorm)
            faceVec(k,id,1:3) = (midpoint(1:3) - coords0(1:3)) / vnorm
            call gtriarea(coords0(1:3), midpoint(1:3), cc, triarea)
            FVarea(k) = FVarea(k) + triarea
          else
            call slerpvec(coords0(1:3), midpoint(1:3), 0.9_8, faceVec(k,id,1:3))
            ! call gtriareasphere(coords0(1:3), midpoint(1:3), cc, triarea)
            call striarea(coords0(1:3), midpoint(1:3), cc, triarea)
            FVarea(k) = FVarea(k) + triarea
            midFace(k,id,1:3) = midpoint(1:3) / norm2(midpoint(1:3))
          endif
        endif
      enddo
    enddo lp2
  enddo

  FVnID = ngbID
  narea = FVarea

  do k = 1, nb
    if(isnan(FVarea(k))) FVarea(k) = 0.0
    if(FVarea(k)>0)then
      do p = 1, FVnNb(k)
        n = FVnID(k,p)+1
        inner: do l = 1, FVnNb(n)
          if(k == FVnID(n,l)+1)then
            FVnIDfNb(k,p) = l
            exit inner
          endif
        enddo inner
      enddo
    endif
  enddo

  return

end subroutine definetin

subroutine filllabel(sl, elev, ngbid, fillz, labels, nb)
!*****************************************************************************
! Perform pit filling and watershed labeling using a variant of the priority
! queue approach following Barnes (2015).

  use meshparams
  implicit none

  integer :: nb
  double precision,intent(in) :: sl
  double precision,intent(in) :: elev(nb)
  integer,intent(in) :: ngbid(nb, 12)
  double precision,intent(out) :: fillz(nb)
  ! Pit number and overspilling point ID
  integer,intent(out) :: labels(nb)
  logical :: flag(nb)

  integer :: i, k, c, label

  type (node)  :: ptID
  double precision :: h

  fillz = elev
  labels = -1

  ! Push marine edges nodes to priority queue
  flag = .False.
  do i = 1, nb
    if(fillz(i)<sl)then
      flag(i) = .True.
      labels(i) = 0
      lp: do k = 1, 6
        c = ngbid(i,k)+1
        if(c>0)then
          if(fillz(c)>=sl)then
            call priorityqueue%PQpush(fillz(i), i)
            exit lp
          endif
        endif
      enddo lp
    endif
  enddo

  ! Perform pit filling using priority total queue
  label = 0
  do while(priorityqueue%n>0)
    ptID = priorityqueue%PQpop()
    i = ptID%id
    if(labels(i)==0)then
      label = label + 1
      labels(i) = label
    endif
    do k = 1, 6
      c = ngbid(i,k)+1
      if(c>0)then
        if(.not.flag(c))then
          flag(c) = .True.
          h = nearest(fillz(i), 1.0)
          ! Not a depression
          if(fillz(c)>h)then
            call priorityqueue%PQpush(fillz(c), c)
          ! Find a depression
          else
            ! This is a new one update information
            fillz(c) = h
            call priorityqueue%PQpush(fillz(c), c)
          endif
          labels(c) = labels(i)
        endif
      endif
    enddo
  enddo

  return

end subroutine filllabel

subroutine dagorder(ia, ja, aa, order, nord, n, nnz)
!*****************************************************************************
! Drainage order of a sparse matrix whose off-diagonal graph is acyclic
! (docs/DESIGN_DAG_SOLVER.md): row r can be solved once every row j of its
! non-zero off-diagonal entries a(r,j) is (Kahn's algorithm). The matrix is in
! CSR form with 0-based row pointers `ia` and column indices `ja` (as SciPy and
! PETSc give them). Zero-valued entries are not dependencies.
!
! order: 0-based row ids in solving order (first `nord` entries, -1 after).
! nord:  number of rows ordered; nord < n means a cycle (rows left out).

  implicit none

  integer :: n
  integer :: nnz
  integer,intent(in) :: ia(n+1)
  integer,intent(in) :: ja(nnz)
  double precision,intent(in) :: aa(nnz)
  integer,intent(out) :: order(n)
  integer,intent(out) :: nord

  integer :: r, j, k, p, head, tail
  integer, dimension(:), allocatable :: deg, tptr, tfill, tlist

  allocate(deg(n), tptr(n+1), tfill(n), tlist(max(nnz,1)))
  deg = 0
  tfill = 0
  ! Dependencies of each row, and how many rows wait for each column.
  do r = 1, n
    do k = ia(r)+1, ia(r+1)
      j = ja(k) + 1
      if(j /= r .and. j >= 1 .and. j <= n .and. aa(k) /= 0.d0)then
        deg(r) = deg(r) + 1
        tfill(j) = tfill(j) + 1
      endif
    enddo
  enddo
  ! Counting sort: tlist(tptr(j):tptr(j+1)-1) = rows waiting for row j.
  tptr(1) = 1
  do j = 1, n
    tptr(j+1) = tptr(j) + tfill(j)
  enddo
  tfill = 0
  do r = 1, n
    do k = ia(r)+1, ia(r+1)
      j = ja(k) + 1
      if(j /= r .and. j >= 1 .and. j <= n .and. aa(k) /= 0.d0)then
        tlist(tptr(j)+tfill(j)) = r
        tfill(j) = tfill(j) + 1
      endif
    enddo
  enddo
  ! FIFO queue held in `order`.
  order = -1
  tail = 0
  do r = 1, n
    if(deg(r) == 0)then
      tail = tail + 1
      order(tail) = r
    endif
  enddo
  head = 1
  do while(head <= tail)
    j = order(head)
    head = head + 1
    do p = tptr(j), tptr(j+1)-1
      r = tlist(p)
      deg(r) = deg(r) - 1
      if(deg(r) == 0)then
        tail = tail + 1
        order(tail) = r
      endif
    enddo
  enddo
  nord = tail
  do p = 1, nord
    order(p) = order(p) - 1
  enddo
  deallocate(deg, tptr, tfill, tlist)

  return

end subroutine dagorder

subroutine dagsweep(ia, ja, aa, order, nord, b, x, n, nnz)
!*****************************************************************************
! Solve A x = b in one pass along `order` (from dagorder): row r gives
! x(r) = (b(r) - sum_{j /= r} a(r,j) x(j)) / sum a(r,r). Exact when the
! off-diagonal graph is acyclic (nord = n). Rows left out by a cycle get
! b(r) / a(r,r) (the caller does not use this path on a cyclic block).

  implicit none

  integer :: n
  integer :: nnz
  integer :: nord
  integer,intent(in) :: ia(n+1)
  integer,intent(in) :: ja(nnz)
  double precision,intent(in) :: aa(nnz)
  integer,intent(in) :: order(n)
  double precision,intent(in) :: b(n)
  double precision,intent(out) :: x(n)

  integer :: r, j, k, p
  double precision :: s, d
  logical, dimension(:), allocatable :: done

  allocate(done(n))
  done = .false.
  x = 0.d0
  do p = 1, min(nord, n)
    r = order(p) + 1
    s = b(r)
    d = 0.d0
    do k = ia(r)+1, ia(r+1)
      j = ja(k) + 1
      if(j == r)then
        d = d + aa(k)
      elseif(j >= 1 .and. j <= n)then
        s = s - aa(k) * x(j)
      endif
    enddo
    if(d /= 0.d0)then
      x(r) = s / d
    endif
    done(r) = .true.
  enddo
  do r = 1, n
    if(.not. done(r))then
      d = 0.d0
      do k = ia(r)+1, ia(r+1)
        if(ja(k)+1 == r) d = d + aa(k)
      enddo
      if(d /= 0.d0) x(r) = b(r) / d
    endif
  enddo
  deallocate(done)

  return

end subroutine dagsweep

subroutine jacobidiff(c, ngb, b, x, rows, xn, dmax, n, k, m)
!*****************************************************************************
! One Jacobi sweep of M x = b for a finite-volume stencil matrix given row by
! row (hillslope._diffuseJacobi): c(1,i) the diagonal, c(1+j,i) the entry of
! neighbour ngb(j,i) (0-based, -1 padding). Arrays are (faces, nodes), the
! NumPy (nodes, faces) row-major layout. Only the listed rows (0-based owned
! rows with off-diagonal entries) are updated,
!   xn(i) = (b(i) - sum_j c(1+j,i) x(ngb(j,i))) / c(1,i),
! the faces added in order; the others keep x. dmax = max |xn - x| over them.

  implicit none

  integer :: n, k, m
  double precision, intent(in) :: c(k+1,n), b(n), x(n)
  integer, intent(in) :: ngb(k,n), rows(m)
  double precision, intent(out) :: xn(n), dmax

  integer :: p, i, j, nb
  double precision :: s

  xn = x
  dmax = 0.d0
  do p = 1, m
    i = rows(p) + 1
    s = b(i)
    do j = 1, k
      nb = ngb(j,i)
      if(nb >= 0 .and. c(1+j,i) /= 0.d0)then
        s = s - c(1+j,i) * x(nb+1)
      endif
    enddo
    xn(i) = s / c(1,i)
    dmax = max(dmax, abs(xn(i) - x(i)))
  enddo

  return

end subroutine jacobidiff

subroutine donordiff(h, cd, w, ngb, rlim, dtl, uselim, coeffs, outf, n, k)
!*****************************************************************************
! Coefficients of the deposit diffusion with an upslope (donor) face
! diffusivity (hillslope._donorDiffCoeffs without the Jacobian term and the
! residual): the same operations, in the same order, as the NumPy code, so
! the coefficients are identical. Rows with cd <= 0 (or NaN) are zero.
! Arrays are (faces, nodes), the NumPy (nodes, faces) row-major layout.
!
! For row i and face j: valid = w(j,i) > 0 and ngb(j,i) >= 0; the neighbour
! is ngb(j,i) when valid, else node 0 (NumPy `np.where(valid, ngb, 0)`);
! gate = valid, cd(i) > 0, cd(nb) > 0; donor = h(i) > h(nb) or (h(i) == h(nb)
! and cd(i) >= cd(nb)); v = gate ? (donor ? cd(i) : cd(nb)) * w : 0.
! outf(i) = dtl * sum_j (donor ? v * max(dz, 0) : 0), the supply limiter's
! outflow. With uselim, v is scaled by rlim(i) (donor) or rlim(nb).
! coeffs(1,i) = sum_j v, coeffs(1+j,i) = -v; sums add the faces in order.

  implicit none

  integer :: n, k
  double precision, intent(in) :: h(n), cd(n), w(k,n), rlim(n)
  integer, intent(in) :: ngb(k,n)
  double precision, intent(in) :: dtl
  integer, intent(in) :: uselim
  double precision, intent(out) :: coeffs(k+1,n), outf(n)

  integer :: i, j, nb(k)
  logical :: valid, gate, donor(k)
  double precision :: v(k), dz, s, so, t

  coeffs = 0.d0
  outf = 0.d0
  do i = 1, n
    if(.not. (cd(i) > 0.d0)) cycle
    so = 0.d0
    do j = 1, k
      valid = (w(j,i) > 0.d0) .and. (ngb(j,i) >= 0)
      if(valid)then
        nb(j) = ngb(j,i) + 1
      else
        nb(j) = 1
      endif
      gate = valid .and. (cd(i) > 0.d0) .and. (cd(nb(j)) > 0.d0)
      donor(j) = (h(i) > h(nb(j))) .or. ((h(i) == h(nb(j))) .and. (cd(i) >= cd(nb(j))))
      if(gate)then
        if(donor(j))then
          v(j) = cd(i) * w(j,i)
        else
          v(j) = cd(nb(j)) * w(j,i)
        endif
      else
        v(j) = 0.d0
      endif
      dz = h(i) - h(nb(j))
      if(donor(j))then
        t = v(j) * max(dz, 0.d0)
      else
        t = 0.d0
      endif
      if(j == 1)then
        so = t
      else
        so = so + t
      endif
    enddo
    outf(i) = dtl * so
    if(uselim == 1)then
      do j = 1, k
        if(donor(j))then
          v(j) = v(j) * rlim(i)
        else
          v(j) = v(j) * rlim(nb(j))
        endif
      enddo
    endif
    s = v(1)
    do j = 2, k
      s = s + v(j)
    enddo
    coeffs(1,i) = s
    do j = 1, k
      coeffs(1+j,i) = -v(j)
    enddo
  enddo

  return

end subroutine donordiff

subroutine oceansweep(ia, ja, aa, order, nord, init, cap, ext, issink, isout, dep, out, n, nnz)
!*****************************************************************************
! Marine sediment cascade in one pass along the drainage order
! (seaplex._distOceanSweep): the converged result of the iterative cascade of
! seaplex._distOcean. The cascade matrix (rows = receivers, entries a(r,j) =
! the share of donor j's outflow reaching r) is given as the rank's diagonal
! block in CSR form (0-based ia/ja), `order` from dagorder (donors first).
! For row r, the arrival is ext(r) (from donors on other ranks) plus
! sum_j a(r,j) out(j); then
!   outlet: dep = 0, out = 0 (leaves the domain);
!   terminal sink: dep = init + arrival, out = 0;
!   other: dep = min(arrival, cap), out = init + arrival - dep.

  implicit none

  integer :: n, nnz, nord
  integer, intent(in) :: ia(n+1), ja(nnz), order(n), issink(n), isout(n)
  double precision, intent(in) :: aa(nnz), init(n), cap(n), ext(n)
  double precision, intent(out) :: dep(n), out(n)

  integer :: p, r, k, j
  double precision :: arr

  dep = 0.d0
  out = 0.d0
  do p = 1, min(nord, n)
    r = order(p) + 1
    arr = ext(r)
    do k = ia(r)+1, ia(r+1)
      j = ja(k) + 1
      if(j /= r .and. j >= 1 .and. j <= n) arr = arr + aa(k) * out(j)
    enddo
    if(isout(r) == 1)then
      dep(r) = 0.d0
      out(r) = 0.d0
    elseif(issink(r) == 1)then
      dep(r) = init(r) + arr
      out(r) = 0.d0
    else
      dep(r) = min(arr, cap(r))
      out(r) = init(r) + arr - dep(r)
    endif
  enddo

  return

end subroutine oceansweep

subroutine sedsweep(ia, ja, aa, order, nord, ext, extf, fst, fstf, cap, arr, arrf, &
                    dep, depf, out, outf, n, nnz)
!*****************************************************************************
! Continental sediment cascade through depressions in one pass along the
! drainage order (sedplex._distributeSedimentSweep). Rows are the rank's
! owned nodes followed by one capacity node per depression; the matrix
! (CSR, 0-based) holds a(r,j) = share of j's outflow reaching r, `order`
! from dagorder (donors first). For row r the arrival is
!   arr(r) = ext(r) + sum_j a(r,j) out(j)
! (and the same for the fine part arrf with outf). A row keeps
! dep = min(arr, cap) (cap = 0 except on the depression nodes) and passes
! out = arr - dep. Within what it keeps, the fine part settles last (coarse
! first), first for the part fst/fstf of ext (the load of the depression's
! own catchment), then for the rest, as the rounds of the iterative cascade.

  implicit none

  integer :: n, nnz, nord
  integer, intent(in) :: ia(n+1), ja(nnz), order(n)
  double precision, intent(in) :: aa(nnz), ext(n), extf(n), fst(n), fstf(n), cap(n)
  double precision, intent(out) :: arr(n), arrf(n), dep(n), depf(n)
  double precision, intent(out) :: out(n), outf(n)

  integer :: p, r, k, j
  double precision :: a, af, b, bf, d1, d2, c1, c2

  arr = 0.d0
  arrf = 0.d0
  dep = 0.d0
  depf = 0.d0
  out = 0.d0
  outf = 0.d0
  do p = 1, min(nord, n)
    r = order(p) + 1
    a = ext(r)
    af = extf(r)
    do k = ia(r)+1, ia(r+1)
      j = ja(k) + 1
      if(j /= r .and. j >= 1 .and. j <= n)then
        a = a + aa(k) * out(j)
        af = af + aa(k) * outf(j)
      endif
    enddo
    af = min(max(af, 0.d0), a)
    arr(r) = a
    arrf(r) = af
    if(cap(r) > 0.d0)then
      b = min(max(fst(r), 0.d0), a)
      bf = min(max(fstf(r), 0.d0), b, af)
      d1 = min(b, cap(r))
      c1 = min(b - bf, d1)
      d2 = min(a - b, cap(r) - d1)
      c2 = min((a - b) - (af - bf), d2)
      dep(r) = d1 + d2
      depf(r) = (d1 - c1) + (d2 - c2)
      out(r) = a - dep(r)
      outf(r) = af - depf(r)
    else
      out(r) = a
      outf(r) = af
    endif
  enddo

  return

end subroutine sedsweep

subroutine oceansweepc(ia, ja, aa, order, nord, init, cap, ext, issink, isout, &
                       initc, extc, dep, out, depc, arrc, outc, n, nnz, nc)
!*****************************************************************************
! oceansweep with nc passive columns (provenance classes, lithologies) carried
! along (seaplex._distOceanSweep): a column arriving at a cell is kept in the
! proportion the cell keeps of its total arrival, the rest passes on with the
! cell's own columns (initc); terminal sinks keep everything, outlets nothing.
! arrc returns each column's arrival (for through-flux diagnostics), outc its
! outflow (for the passes across ranks).

  implicit none

  integer :: n, nnz, nord, nc
  integer, intent(in) :: ia(n+1), ja(nnz), order(n), issink(n), isout(n)
  double precision, intent(in) :: aa(nnz), init(n), cap(n), ext(n)
  double precision, intent(in) :: initc(nc, n), extc(nc, n)
  double precision, intent(out) :: dep(n), out(n), depc(nc, n), arrc(nc, n)
  double precision, intent(out) :: outc(nc, n)

  integer :: p, r, k, j
  double precision :: arr, f
  dep = 0.d0
  out = 0.d0
  depc = 0.d0
  arrc = 0.d0
  outc = 0.d0
  do p = 1, min(nord, n)
    r = order(p) + 1
    arr = ext(r)
    arrc(:, r) = extc(:, r)
    do k = ia(r)+1, ia(r+1)
      j = ja(k) + 1
      if(j /= r .and. j >= 1 .and. j <= n)then
        arr = arr + aa(k) * out(j)
        arrc(:, r) = arrc(:, r) + aa(k) * outc(:, j)
      endif
    enddo
    if(isout(r) == 1)then
      dep(r) = 0.d0
      out(r) = 0.d0
    elseif(issink(r) == 1)then
      dep(r) = init(r) + arr
      out(r) = 0.d0
      depc(:, r) = initc(:, r) + arrc(:, r)
    else
      dep(r) = min(arr, cap(r))
      out(r) = init(r) + arr - dep(r)
      f = 0.d0
      if(arr > 1.d-12) f = dep(r) / arr
      depc(:, r) = f * arrc(:, r)
      outc(:, r) = initc(:, r) + (1.d0 - f) * arrc(:, r)
    endif
  enddo
  return

end subroutine oceansweepc

subroutine sedsweepc(ia, ja, aa, order, nord, arr, arrf, dep, depf, fst, fstf, &
                     extc, fstc, grp, arrc, depc, outc, n, nnz, nc)
!*****************************************************************************
! Passive columns (provenance classes, lithologies) through the continental
! sweep (sedplex._distributeSedimentSweep), after sedsweep has set the
! arrivals and kept volumes of the total (arr, dep) and fine part (arrf,
! depf). A column of group grp = 0 (follows the total), 1 (the fine part) or
! 2 (the coarse part) is kept at a depression node as its group is, in two
! stages like sedsweep: what the group keeps of the depression's own
! catchment load (fst, fstf; the columns' part fstc), then what it keeps of
! the rest. extc includes fstc. outc = arrc - depc.

  implicit none

  integer :: n, nnz, nord, nc
  integer, intent(in) :: ia(n+1), ja(nnz), order(n), grp(nc)
  double precision, intent(in) :: aa(nnz), arr(n), arrf(n), dep(n), depf(n)
  double precision, intent(in) :: fst(n), fstf(n)
  double precision, intent(in) :: extc(nc, n), fstc(nc, n)
  double precision, intent(out) :: arrc(nc, n), depc(nc, n), outc(nc, n)

  integer :: p, r, k, j, c, g
  double precision :: b(0:2), ar(0:2), d1(0:2), d2(0:2), f1, f2, bf, cf

  arrc = 0.d0
  depc = 0.d0
  outc = 0.d0
  do p = 1, min(nord, n)
    r = order(p) + 1
    arrc(:, r) = extc(:, r)
    do k = ia(r)+1, ia(r+1)
      j = ja(k) + 1
      if(j /= r .and. j >= 1 .and. j <= n) arrc(:, r) = arrc(:, r) + aa(k) * outc(:, j)
    enddo
    if(dep(r) > 0.d0)then
      ! stage volumes per group: 0 total, 1 fine, 2 coarse
      b(0) = min(max(fst(r), 0.d0), arr(r))
      b(1) = min(max(fstf(r), 0.d0), b(0), arrf(r))
      b(2) = b(0) - b(1)
      ar(0) = arr(r)
      ar(1) = arrf(r)
      ar(2) = arr(r) - arrf(r)
      d1(0) = min(b(0), dep(r))
      d1(1) = d1(0) - min(b(0) - b(1), d1(0))
      d1(2) = d1(0) - d1(1)
      d2(0) = dep(r) - d1(0)
      d2(1) = depf(r) - d1(1)
      d2(2) = d2(0) - d2(1)
      do c = 1, nc
        g = grp(c)
        f1 = 0.d0
        f2 = 0.d0
        if(b(g) > 0.d0) f1 = max(d1(g), 0.d0) / b(g)
        if(ar(g) - b(g) > 0.d0) f2 = max(d2(g), 0.d0) / (ar(g) - b(g))
        bf = min(fstc(c, r), arrc(c, r))
        cf = arrc(c, r) - bf
        depc(c, r) = min(f1, 1.d0) * bf + min(f2, 1.d0) * cf
      enddo
    endif
    outc(:, r) = arrc(:, r) - depc(:, r)
  enddo

  return

end subroutine sedsweepc

subroutine fracsweep(ia, ja, aa, order, nord, ext, lam, cap, usecap, dep, out, &
                     n, nnz, nc)
!*****************************************************************************
! Routing with a kept fraction in one pass along the drainage order (gravity
! currents, seaplex._gravRoute): row r receives ext(:, r) plus a(r,j) out(:, j)
! from its donors, keeps d0 = lam(r) * arrival of column 1 (capped at cap(r)
! when usecap = 1) and the same fraction of every other column, and passes the
! rest (out = arrival - dep). Equal to the converged room-capping iteration
! of (I - W^T (1 - lam)) q = s solves on an acyclic network.

  implicit none

  integer :: n, nnz, nord, nc, usecap
  integer, intent(in) :: ia(n+1), ja(nnz), order(n)
  double precision, intent(in) :: aa(nnz), ext(nc, n), lam(n), cap(n)
  double precision, intent(out) :: dep(nc, n), out(nc, n)

  integer :: p, r, k, j
  double precision :: a(nc), d0, f

  dep = 0.d0
  out = 0.d0
  do p = 1, min(nord, n)
    r = order(p) + 1
    a = ext(:, r)
    do k = ia(r)+1, ia(r+1)
      j = ja(k) + 1
      if(j /= r .and. j >= 1 .and. j <= n) a = a + aa(k) * out(:, j)
    enddo
    d0 = lam(r) * a(1)
    if(usecap == 1) d0 = min(d0, max(cap(r), 0.d0))
    f = 0.d0
    if(a(1) > 0.d0) f = d0 / a(1)
    if(a(1) <= 0.d0) f = lam(r)
    dep(:, r) = f * a
    out(:, r) = a - dep(:, r)
  enddo

  return

end subroutine fracsweep

subroutine stencilmvm(c, ngb, x, rows, y, k1, kn, m, nr, nc)
!*****************************************************************************
! Batched stencil product for the owned rows (hillslope._diffuseColumns):
! y(:, i) = c(1, r) x(:, r) + sum_k c(k+1, r) x(:, ngb(k, r)) with r = rows(i)
! (0-based local ids; neighbours < 0 or zero coefficients skipped). x holds
! nc columns on the local nodes (ghosts synced).

  implicit none

  integer :: k1, kn, m, nr, nc
  double precision, intent(in) :: c(k1, m), x(nc, m)
  integer, intent(in) :: ngb(kn, m), rows(nr)
  double precision, intent(out) :: y(nc, nr)

  integer :: i, r, k, j

  do i = 1, nr
    r = rows(i) + 1
    y(:, i) = c(1, r) * x(:, r)
    do k = 1, min(kn, k1 - 1)
      j = ngb(k, r) + 1
      if(j >= 1 .and. j <= m .and. c(k+1, r) /= 0.d0) y(:, i) = y(:, i) + c(k+1, r) * x(:, j)
    enddo
  enddo

  return

end subroutine stencilmvm

subroutine ilu0fact(ia, ja, aa, lu, dptr, ok, n, nnz)
!*****************************************************************************
! ILU(0) of a CSR matrix with sorted column indices in every row (0-based
! ia/ja), natural ordering (the factor of PETSc's ILU(0) on the same block):
! lu holds L (unit diagonal, strictly lower part) and U; dptr(i) the 1-based
! position of the diagonal of row i. ok = 0 if a pivot is zero.

  implicit none

  integer :: n, nnz
  integer, intent(in) :: ia(n+1), ja(nnz)
  double precision, intent(in) :: aa(nnz)
  double precision, intent(out) :: lu(nnz)
  integer, intent(out) :: dptr(n), ok

  integer :: i, k, kk, j, jj, p
  integer, dimension(:), allocatable :: iw

  allocate(iw(n))
  lu = aa
  ok = 1
  dptr = 0
  do i = 1, n
    do k = ia(i)+1, ia(i+1)
      if(ja(k)+1 == i) dptr(i) = k
    enddo
    if(dptr(i) == 0)then
      ok = 0
      deallocate(iw)
      return
    endif
  enddo
  iw = 0
  do i = 1, n
    do k = ia(i)+1, ia(i+1)
      iw(ja(k)+1) = k
    enddo
    do k = ia(i)+1, ia(i+1)
      j = ja(k) + 1
      if(j >= i) exit
      if(lu(dptr(j)) == 0.d0)then
        ok = 0
        exit
      endif
      lu(k) = lu(k) / lu(dptr(j))
      do kk = dptr(j)+1, ia(j+1)
        jj = ja(kk) + 1
        p = iw(jj)
        if(p /= 0) lu(p) = lu(p) - lu(k) * lu(kk)
      enddo
    enddo
    do k = ia(i)+1, ia(i+1)
      iw(ja(k)+1) = 0
    enddo
    if(lu(dptr(i)) == 0.d0) ok = 0
  enddo
  deallocate(iw)

  return

end subroutine ilu0fact

subroutine ilu0solvem(ia, ja, lu, dptr, r, z, n, nnz, nc)
!*****************************************************************************
! Batched ILU(0) solve z = (LU)^-1 r for nc columns (ilu0fact factors).

  implicit none

  integer :: n, nnz, nc
  integer, intent(in) :: ia(n+1), ja(nnz), dptr(n)
  double precision, intent(in) :: lu(nnz), r(nc, n)
  double precision, intent(out) :: z(nc, n)

  integer :: i, k

  do i = 1, n
    z(:, i) = r(:, i)
    do k = ia(i)+1, dptr(i)-1
      z(:, i) = z(:, i) - lu(k) * z(:, ja(k)+1)
    enddo
  enddo
  do i = n, 1, -1
    do k = dptr(i)+1, ia(i+1)
      z(:, i) = z(:, i) - lu(k) * z(:, ja(k)+1)
    enddo
    z(:, i) = z(:, i) / lu(dptr(i))
  enddo

  return

end subroutine ilu0solvem

subroutine richilu0(c, ngb, rows, x, b, ia, ja, lu, dptr, zn, z, k1, kn, m, nr, nnz, nc)
!*****************************************************************************
! One Richardson iteration with an ILU(0) preconditioner on nc columns at once
! (hillslope._diffuseColumns): z = (LU)^-1 (b - M x) on the owned rows, then
! x(owned) += z; zn(c) = sum of z(c, :)^2. M is the stencil (c, ngb) of the
! owned rows (0-based local ids in rows; x on the local nodes, ghosts synced
! by the caller); LU from ilu0fact on the owned block.

  implicit none

  integer :: k1, kn, m, nr, nnz, nc
  double precision, intent(in) :: c(k1, m), b(nc, nr), lu(nnz)
  integer, intent(in) :: ngb(kn, m), rows(nr), ia(nr+1), ja(nnz), dptr(nr)
  double precision, intent(inout) :: x(nc, m)
  double precision, intent(out) :: zn(nc), z(nc, nr)

  integer :: i, r, k, j, q
  double precision :: d

  do i = 1, nr
    r = rows(i) + 1
    d = c(1, r)
    do q = 1, nc
      z(q, i) = b(q, i) - d * x(q, r)
    enddo
    do k = 1, min(kn, k1 - 1)
      j = ngb(k, r) + 1
      d = c(k+1, r)
      if(j >= 1 .and. j <= m .and. d /= 0.d0)then
        do q = 1, nc
          z(q, i) = z(q, i) - d * x(q, j)
        enddo
      endif
    enddo
  enddo
  do i = 1, nr
    do k = ia(i)+1, dptr(i)-1
      j = ja(k) + 1
      d = lu(k)
      do q = 1, nc
        z(q, i) = z(q, i) - d * z(q, j)
      enddo
    enddo
  enddo
  zn = 0.d0
  do i = nr, 1, -1
    do k = dptr(i)+1, ia(i+1)
      j = ja(k) + 1
      d = lu(k)
      do q = 1, nc
        z(q, i) = z(q, i) - d * z(q, j)
      enddo
    enddo
    d = 1.d0 / lu(dptr(i))
    r = rows(i) + 1
    do q = 1, nc
      z(q, i) = z(q, i) * d
      zn(q) = zn(q) + z(q, i) * z(q, i)
      x(q, r) = x(q, r) + z(q, i)
    enddo
  enddo

  return

end subroutine richilu0

subroutine pitslopeexc(h, d, same, ngb, dist, s, tol, t, esum, n, k)
!*****************************************************************************
! Lake-front slope limit (sedplex._pitSlopeLimit), first half of a pass: on
! the surface z = h + d, the excess of node i over neighbour j of the same
! pit is e_ij = z_i - z_j - s dist_ij (kept when > 0); node i moves
! t_i = min(d_i, 0.5 max_j e_ij) (0 below tol) and esum_i = sum_j e_ij.
! ngb is 0-based (-1: no neighbour), same(i,j) = 1 for a neighbour of the
! same pit.

  implicit none

  integer :: n, k
  integer, intent(in) :: ngb(n,k), same(n,k)
  double precision, intent(in) :: h(n), d(n), dist(n,k), s, tol
  double precision, intent(out) :: t(n), esum(n)

  integer :: i, j, q
  double precision :: zi, e, em, es

  t = 0.d0
  esum = 0.d0
  do i = 1, n
    if(d(i) <= 0.d0) cycle
    zi = h(i) + d(i)
    em = 0.d0
    es = 0.d0
    do j = 1, k
      if(same(i,j) == 0) cycle
      q = ngb(i,j) + 1
      if(q < 1 .or. q > n) cycle
      e = zi - h(q) - d(q) - s * dist(i,j)
      if(e > 0.d0)then
        es = es + e
        if(e > em) em = e
      endif
    enddo
    esum(i) = es
    t(i) = min(d(i), 0.5d0 * em)
    if(t(i) < tol) t(i) = 0.d0
  enddo

  return

end subroutine pitslopeexc

subroutine pitslopepull(h, d, same, ngb, dist, area, s, t, esum, dn, n, k)
!*****************************************************************************
! Lake-front slope limit, second half of a pass: node i keeps d_i - t_i and
! receives from each neighbour q of the same pit t_q area_q e_qi / esum_q,
! with e_qi = z_q - z_i - s dist_iq > 0 (z, t, esum as the owners computed
! them: the caller syncs t and esum to the ghosts first).

  implicit none

  integer :: n, k
  integer, intent(in) :: ngb(n,k), same(n,k)
  double precision, intent(in) :: h(n), d(n), dist(n,k), area(n), s, t(n), esum(n)
  double precision, intent(out) :: dn(n)

  integer :: i, j, q
  double precision :: zi, e, acc

  do i = 1, n
    zi = h(i) + d(i)
    acc = 0.d0
    do j = 1, k
      if(same(i,j) == 0) cycle
      q = ngb(i,j) + 1
      if(q < 1 .or. q > n) cycle
      if(t(q) <= 0.d0 .or. esum(q) <= 0.d0) cycle
      e = h(q) + d(q) - zi - s * dist(i,j)
      if(e > 0.d0) acc = acc + t(q) * area(q) * e / esum(q)
    enddo
    dn(i) = d(i) - t(i) + acc / area(i)
  enddo

  return

end subroutine pitslopepull

subroutine pitslopeloop(h, d, same, ngb, dist, area, s, tol, maxp, dout, npass, moved, n, k)
!*****************************************************************************
! Lake-front slope limit on one rank (no ghosts): passes of pitslopeexc and
! pitslopepull until no node moves (or maxp passes). npass: the number of
! passes that moved something; moved: the volume moved (sum of t area).

  implicit none

  integer :: n, k
  integer, intent(in) :: ngb(n,k), same(n,k), maxp
  double precision, intent(in) :: h(n), d(n), dist(n,k), area(n), s, tol
  double precision, intent(out) :: dout(n), moved
  integer, intent(out) :: npass

  integer :: p, i
  double precision, allocatable :: t(:), esum(:), dn(:)
  logical :: any_

  allocate(t(n), esum(n), dn(n))
  dout = d
  moved = 0.d0
  npass = 0
  do p = 1, maxp
    call pitslopeexc(h, dout, same, ngb, dist, s, tol, t, esum, n, k)
    any_ = .false.
    do i = 1, n
      if(t(i) > 0.d0)then
        any_ = .true.
        moved = moved + t(i) * area(i)
      endif
    enddo
    if(.not. any_) exit
    npass = p
    call pitslopepull(h, dout, same, ngb, dist, area, s, t, esum, dn, n, k)
    dout = dn
  enddo
  deallocate(t, esum, dn)

  return

end subroutine pitslopeloop
