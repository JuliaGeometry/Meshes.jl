@testitem "TriRefinement" setup = [Setup] begin
  # CRS propagation
  grid = CartesianGrid(merc(0, 0), merc(3, 3))
  rgrid = refine(grid, TriRefinement())
  @test crs(rgrid) === crs(grid)

  # quadrangles are divided into 4 triangles
  grid = cartgrid(10, 10)
  rgrid = refine(grid, TriRefinement())
  @test nelements(rgrid) == 4 * nelements(grid)

  # predicate
  points = cart.([(0, 0), (4, 0), (8, 0), (3, 1), (5, 1), (2, 2), (4, 2), (6, 2), (4, 4)])
  connec = connect.([(1, 2, 6), (2, 3, 8), (6, 8, 9), (2, 5, 4), (4, 5, 7), (4, 7, 6), (5, 8, 7)])
  mesh = SimpleMesh(points, connec)
  rmesh = refine(mesh, TriRefinement(e -> measure(e) > T(1) * u"m^2"))
  @test nelements(rmesh) == 13
  @test nvertices(rmesh) == 12
  rmesh = refine(mesh, TriRefinement(e -> measure(e) ≤ T(1) * u"m^2"))
  @test nelements(rmesh) == 15
  @test nvertices(rmesh) == 13

  # elements that do not satisfy the predicate are triangulated
  grid = cartgrid(4, 4)
  @test refine(grid, TriRefinement(e -> false)) == simplexify(grid)
  rgrid = refine(grid, TriRefinement(e -> to(centroid(e))[1] < T(2) * u"m"))
  @test eltype(rgrid) <: Triangle
  @test nelements(rgrid) == 48

  # latlon
  points = latlon.([(0, 0), (0, 4), (0, 8), (1, 3), (1, 5), (2, 2), (2, 4), (2, 6), (4, 4)])
  connec = connect.([(1, 2, 6), (2, 3, 8), (6, 8, 9), (2, 5, 4), (4, 5, 7), (4, 7, 6), (5, 8, 7)])
  mesh = SimpleMesh(points, connec)
  rmesh = refine(mesh, TriRefinement())
  @test nelements(rmesh) == 21
  @test nvertices(rmesh) == 16
end

@testitem "QuadRefinement" setup = [Setup] begin
  # CRS propagation
  points = merc.([(0, 0), (1, 0), (0, 1), (1, 1), (0.25, 0.25), (0.75, 0.25), (0.5, 0.75)])
  connec = connect.([(1, 2, 6, 5), (1, 5, 7, 3), (2, 4, 7, 6), (3, 7, 4)])
  mesh = SimpleMesh(points, connec)
  ref = refine(mesh, QuadRefinement())
  @test crs(ref) === crs(mesh)

  # latlon
  points = latlon.([(0, 0), (0, 1), (1, 0), (1, 1), (0.25, 0.25), (0.25, 0.75), (0.75, 0.5)])
  connec = connect.([(1, 2, 6, 5), (1, 5, 7, 3), (2, 4, 7, 6), (3, 7, 4)])
  mesh = SimpleMesh(points, connec)
  ref = refine(mesh, QuadRefinement())
  @test nelements(ref) == 15
  @test nvertices(ref) == 22
end

@testitem "EdgeRefinement" setup = [Setup] begin
  # CRS propagation
  grid = CartesianGrid(merc(0, 0), merc(3, 3))
  rgrid = refine(grid, EdgeRefinement(e -> true))
  @test crs(rgrid) === crs(grid)

  # elements without split edges are preserved
  grid = cartgrid(10, 10)
  rgrid = refine(grid, EdgeRefinement(e -> false))
  @test nvertices(rgrid) == nvertices(grid)
  @test nelements(rgrid) == nelements(grid)
  @test all(e -> e isa Quadrangle, rgrid)
  rgrid = refine(grid, EdgeRefinement(e -> to(centroid(e))[1] < T(5) * u"m"))
  @test count(e -> e isa Quadrangle, rgrid) == 50

  # two triangles sharing a diagonal
  points = cart.([(0, 0), (1, 0), (0, 1), (1, 1)])
  connec = connect.([(1, 2, 3), (2, 4, 3)])
  mesh = SimpleMesh(points, connec)

  # no edge is split
  rmesh = refine(mesh, EdgeRefinement(e -> false))
  @test nvertices(rmesh) == 4
  @test nelements(rmesh) == 2

  # all five edges are split
  rmesh = refine(mesh, EdgeRefinement(e -> true))
  @test nvertices(rmesh) == 9
  @test nelements(rmesh) == 8

  # only the diagonal is split
  rmesh = refine(mesh, EdgeRefinement(e -> measure(e) > T(1.2) * u"m"))
  @test nvertices(rmesh) == 5
  @test nelements(rmesh) == 4

  # a triangle is split into two, three or four triangles
  points = cart.([(0, 0), (1, 0), (0, 1)])
  mesh = SimpleMesh(points, connect.([(1, 2, 3)]))
  mids = cart.([(0.5, 0), (0.5, 0.5), (0, 0.5)])
  for (inds, n) in (([], 1), ([1], 2), ([2], 2), ([3], 2), ([1, 2], 3), ([2, 3], 3), ([3, 1], 3), ([1, 2, 3], 4))
    pred(e) = any(i -> centroid(e) ≈ mids[i], inds)
    @test nelements(refine(mesh, EdgeRefinement(pred))) == n
  end

  # other n-gons are split around their centroid
  points = cart.([(0, 0), (2, 0), (3, 1), (1, 2), (-1, 1)])
  mesh = SimpleMesh(points, connect.([(1, 2, 3, 4, 5)]))
  rmesh = refine(mesh, EdgeRefinement(e -> measure(e) > T(2) * u"m"))
  @test nvertices(rmesh) == 8
  @test nelements(rmesh) == 7

  # the predicate can bound the length of all edges
  mesh = convert(SimpleMesh, cartgrid(2, 2))
  len = T(0.5) * u"m"
  islong(s) = measure(s) > len
  rmesh = refine(refine(mesh, EdgeRefinement(islong)), EdgeRefinement(islong))
  @test nelements(rmesh) == 64
  @test !any(islong, segments(rmesh))

  # adjacent elements share the split edges
  topo = convert(HalfEdgeTopology, topology(rmesh))
  @test nvertices(rmesh) - nfacets(topo) + nelements(rmesh) == 1

  # midpoints are on the geodesic over the ellipsoid
  points = latlon.([(0, 0), (0, 10), (10, 0)])
  mesh = SimpleMesh(points, connect.([(1, 2, 3)]))
  rmesh = refine(mesh, EdgeRefinement(e -> true))
  @test crs(rmesh) === crs(mesh)
  @test nelements(rmesh) == 4
  for (i, j) in ((1, 2), (2, 3), (3, 1))
    @test any(p -> p ≈ centroid(Segment(points[i], points[j])), vertices(rmesh))
  end

  # meshes of segments
  points = cart.([(0, 0), (1, 0), (1, 1)])
  mesh = SimpleMesh(points, connect.([(1, 2), (2, 3)]))
  rmesh = refine(mesh, EdgeRefinement(e -> true))
  @test nvertices(rmesh) == 5
  @test nelements(rmesh) == 4

  # meshes of segments with grid topology
  points = cart.([(0, 0), (1, 0), (1, 1)])
  mesh = SimpleMesh(points, GridTopology((2,), (false,)))
  rmesh = refine(mesh, EdgeRefinement(e -> true))
  @test topology(rmesh) == GridTopology((4,), (false,))
  @test nvertices(rmesh) == 5
  @test nelements(rmesh) == 4

  # meshes of segments with periodic grid topology
  points = cart.([(0, 0), (1, 0), (1, 1)])
  mesh = SimpleMesh(points, GridTopology((3,), (true,)))
  rmesh = refine(mesh, EdgeRefinement(e -> true))
  @test topology(rmesh) == GridTopology((6,), (true,))
  @test nvertices(rmesh) == 6
  @test nelements(rmesh) == 6
end

@testitem "TriSubdivision" setup = [Setup] begin
  # CRS propagation
  points = merc.([(0, 0), (1, 0), (0, 1), (1, 1), (0.5, 0.5)])
  connec = connect.([(1, 2, 5), (2, 4, 5), (4, 3, 5), (3, 1, 5)])
  mesh = SimpleMesh(points, connec)
  ref = refine(mesh, TriSubdivision())
  @test crs(ref) === crs(mesh)
end

@testitem "CatmullClark" setup = [Setup] begin
  # CRS propagation
  points = merc.([(0, 0), (1, 0), (0, 1), (1, 1), (0.5, 0.5)])
  connec = connect.([(1, 2, 5), (2, 4, 5), (4, 3, 5), (3, 1, 5)])
  mesh = SimpleMesh(points, connec)
  ref = refine(mesh, CatmullClarkRefinement())
  @test crs(ref) === crs(mesh)
end

@testitem "RegularRefinement" setup = [Setup] begin
  # 2D grids
  grid = CartesianGrid(cart(0, 0), cart(10, 10), dims=(10, 10))
  tgrid = CartesianGrid(cart(0, 0), cart(10, 10), dims=(20, 20))
  @test refine(grid, RegularRefinement(2)) == tgrid
  rgrid = convert(RectilinearGrid, grid)
  trgrid = convert(RectilinearGrid, tgrid)
  @test refine(rgrid, RegularRefinement(2)) == trgrid
  sgrid = convert(StructuredGrid, grid)
  tsgrid = convert(StructuredGrid, tgrid)
  @test refine(sgrid, RegularRefinement(2)) == tsgrid
  tfgrid = TransformedGrid(grid, Identity())
  @test refine(tfgrid, RegularRefinement(2)) == refine(grid, RegularRefinement(2))

  # 3D grids
  grid = cartgrid(10, 10, 10)
  tgrid = CartesianGrid(minimum(grid), maximum(grid), dims=(20, 20, 20))
  @test refine(grid, RegularRefinement(2)) == tgrid
  rgrid = convert(RectilinearGrid, grid)
  trgrid = convert(RectilinearGrid, tgrid)
  @test refine(rgrid, RegularRefinement(2)) == trgrid
  sgrid = convert(StructuredGrid, grid)
  tsgrid = convert(StructuredGrid, tgrid)
  @test refine(sgrid, RegularRefinement(2)) == tsgrid
  tfgrid = TransformedGrid(grid, Identity())
  @test refine(tfgrid, RegularRefinement(2)) == refine(grid, RegularRefinement(2))

  # non-multiple dimensions (2D grids)
  grid = CartesianGrid(cart(0, 0), cart(13, 17), dims=(13, 17))
  tgrid = CartesianGrid(cart(0, 0), cart(13, 17), dims=(65, 51))
  @test refine(grid, RegularRefinement(5, 3)) == tgrid
  rgrid = convert(RectilinearGrid, grid)
  @test size(refine(rgrid, RegularRefinement(5, 3))) == (65, 51)
  sgrid = convert(StructuredGrid, grid)
  @test size(refine(sgrid, RegularRefinement(5, 3))) == (65, 51)
  tfgrid = TransformedGrid(grid, Identity())
  @test size(refine(tfgrid, RegularRefinement(5, 3))) == (65, 51)

  # non-multiple dimensions (3D grids)
  grid = CartesianGrid(cart(0, 0, 0), cart(13, 17, 23), dims=(13, 17, 23))
  tgrid = CartesianGrid(cart(0, 0, 0), cart(13, 17, 23), dims=(91, 85, 69))
  @test refine(grid, RegularRefinement(7, 5, 3)) == tgrid
  rgrid = convert(RectilinearGrid, grid)
  @test size(refine(rgrid, RegularRefinement(7, 5, 3))) == (91, 85, 69)
  sgrid = convert(StructuredGrid, grid)
  @test size(refine(sgrid, RegularRefinement(7, 5, 3))) == (91, 85, 69)
  tfgrid = TransformedGrid(grid, Identity())
  @test size(refine(tfgrid, RegularRefinement(7, 5, 3))) == (91, 85, 69)

  # preserve topology
  topo = GridTopology((50, 50), (true, false))
  ttopo = GridTopology((100, 100), (true, false))
  grid = CartesianGrid(cart(0, 0), T.((1, 1)), topo)
  @test topology(refine(grid, RegularRefinement(2))) == ttopo
  rgrid = convert(RectilinearGrid, grid)
  @test topology(refine(rgrid, RegularRefinement(2))) == ttopo
  sgrid = convert(StructuredGrid, grid)
  @test topology(refine(sgrid, RegularRefinement(2))) == ttopo
  tfgrid = TransformedGrid(grid, Identity())
  @test topology(refine(tfgrid, RegularRefinement(2))) == ttopo

  # large 2D grid
  grid = CartesianGrid(cart(0, 0), cart(16200, 8100), dims=(203, 203))
  tgrid = CartesianGrid(cart(0, 0), cart(16200, 8100), dims=(16240, 8120))
  @test refine(grid, RegularRefinement(80, 40)) == tgrid

  # LatLon grid
  grid = RegularGrid(latlon(0, 0), latlon(45, 45), dims=(5, 5))
  tgrid = RegularGrid(latlon(0, 0), latlon(45, 45), dims=(10, 10))
  @test refine(grid, RegularRefinement(2)) == tgrid
end

@testitem "MaxLengthRefinement" setup = [Setup] begin
  # 2D grids
  grid = CartesianGrid(cart(0, 0), cart(10, 10), dims=(10, 10))
  tgrid = CartesianGrid(cart(0, 0), cart(10, 10), dims=(20, 20))
  method = MaxLengthRefinement(T(0.5) * u"m")
  @test refine(grid, method) == tgrid
  rgrid = convert(RectilinearGrid, grid)
  trgrid = convert(RectilinearGrid, tgrid)
  @test refine(rgrid, method) == trgrid
  sgrid = convert(StructuredGrid, grid)
  tsgrid = convert(StructuredGrid, tgrid)
  @test refine(sgrid, method) == tsgrid

  # general meshes
  mesh = convert(SimpleMesh, cartgrid(2, 2))
  rmesh = refine(mesh, MaxLengthRefinement(T(0.5) * u"m"))
  @test all(g -> perimeter(g) / 4 ≤ T(0.5) * u"m", rmesh)
end

@testitem "DelaunayRefinement" setup = [Setup] begin
  # polygon with a hole
  poly = Pgon(cart.([(0, 0), (10, 0), (10, 10), (0, 10)]), cart.([(3, 3), (3, 7), (7, 7), (7, 3)]))
  mesh = discretize(poly)
  rmesh = refine(mesh, DelaunayRefinement(StableRNG(123), maxarea=T(1)))
  @test eltype(rmesh) <: Triangle
  @test all(t -> minimum(innerangles(t)) ≥ T(29.9) * u"°", rmesh)
  @test all(t -> area(t) ≤ T(1) * u"m^2", rmesh)
  @test sum(area, rmesh) ≈ area(poly)
  @test vertices(mesh) ⊆ vertices(rmesh)

  # quadrangles of a grid
  grid = cartgrid(3, 3)
  rgrid = refine(grid, DelaunayRefinement(StableRNG(123), maxarea=T(0.25)))
  @test eltype(rgrid) <: Triangle
  @test all(t -> minimum(innerangles(t)) ≥ T(29.9) * u"°", rgrid)
  @test all(t -> area(t) ≤ T(0.25) * u"m^2", rgrid)
  @test sum(area, rgrid) ≈ sum(area, grid)

  # triangles in clockwise order
  cwmesh = SimpleMesh(vertices(mesh), [connect(reverse(indices(e))) for e in elements(topology(mesh))])
  rmesh = refine(cwmesh, DelaunayRefinement(StableRNG(123), maxarea=T(1)))
  @test all(t -> minimum(innerangles(t)) ≥ T(29.9) * u"°", rmesh)
  @test sum(area, rmesh) ≈ area(poly)

  # merged meshes repaired from repeated vertices
  quad1 = Quadrangle(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  quad2 = Quadrangle(cart(1, 0), cart(2, 0), cart(2, 1), cart(1, 1))
  mesh = merge(discretize(quad1), discretize(quad2)) |> Repair(0)
  rmesh = refine(mesh, DelaunayRefinement(StableRNG(123), maxarea=T(0.05)))
  @test all(t -> area(t) ≤ T(0.05) * u"m^2", rmesh)
  @test sum(area, rmesh) ≈ T(2) * u"m^2"

  # the boundary must not touch itself
  quad3 = Quadrangle(cart(1, 1), cart(2, 1), cart(2, 2), cart(1, 2))
  mesh = merge(discretize(quad1), discretize(quad3)) |> Repair(0)
  @test_throws AssertionError refine(mesh, DelaunayRefinement())
  points = cart.([(0, 0), (2, 0), (4, 0), (4, 4), (0, 4), (1, 2), (3, 2)])
  connec = connect.([(1, 2, 6), (2, 3, 7), (3, 4, 7), (4, 5, 6), (4, 6, 7), (5, 1, 6)])
  @test_throws AssertionError refine(SimpleMesh(points, connec), DelaunayRefinement())

  # separate pieces with different orientations
  points = cart.([(0, 0), (1, 0), (0, 1), (5, 5), (7, 5), (5, 7)])
  mesh = SimpleMesh(points, connect.([(1, 2, 3), (4, 6, 5)]))
  rmesh = refine(mesh, DelaunayRefinement(StableRNG(123), maxarea=T(0.1)))
  @test all(t -> area(t) ≤ T(0.1) * u"m^2", rmesh)
  @test sum(area, rmesh) ≈ sum(area, mesh)

  # the mesh must have a boundary
  points = vec([cart(i, j) for i in 0:2, j in 0:2])
  mesh = SimpleMesh(points, GridTopology((3, 3), (true, true)))
  @test_throws AssertionError refine(mesh, DelaunayRefinement())

  # units of the constraints
  method = DelaunayRefinement(minangle=T(20), maxarea=T(2))
  @test method.minangle == T(20) * u"°"
  @test method.maxarea == T(2) * u"m^2"
  @test_throws ArgumentError DelaunayRefinement(maxarea=T(2) * u"m")

  # only 2D meshes
  @test_throws AssertionError refine(cartgrid(2, 2, 2), DelaunayRefinement())
end

@testitem "Refine" setup = [Setup] begin
  # 2D grids
  grid = cartgrid(10, 10)
  rgrid = refine(grid)
  @test size(rgrid) == (20, 20)

  # general meshes
  grid = cartgrid(10, 10)
  mesh = topoconvert(SimpleTopology, grid)
  rmesh = refine(mesh)
  @test nelements(rmesh) == 400
end
