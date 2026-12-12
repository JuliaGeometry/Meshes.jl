@testitem "FanTriangulation" setup = [Setup] begin
  pts = cart.([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.75, 1.5), (0.25, 1.5), (0.0, 1.0)])
  tris = [Triangle(pts[1], pts[i], pts[i + 1]) for i in 2:(length(pts) - 1)]
  hex = Hexagon(pts...)
  mesh = discretize(hex, FanTriangulation())
  @test nvertices(mesh) == 6
  @test nelements(mesh) == 4
  @test eltype(mesh) <: Triangle
  @test vertices(mesh) == pts
  @test collect(elements(mesh)) == tris

  # type stability tests
  poly = Pgon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  @inferred discretize(poly, FanTriangulation())
end

@testitem "DehnTriangulation" setup = [Setup] begin
  octa = Octagon(
    cart(0.2, 0.2),
    cart(0.5, -0.5),
    cart(0.8, 0.2),
    cart(1.5, 0.5),
    cart(0.8, 0.8),
    cart(0.5, 1.5),
    cart(0.2, 0.8),
    cart(-0.5, 0.5)
  )
  mesh = discretize(octa, DehnTriangulation())
  @test nvertices(mesh) == 8
  @test nelements(mesh) == 6
  @test eltype(mesh) <: Triangle

  octa = Octagon(
    cart(0.2, 0.2, 0.0),
    cart(0.5, -0.5, 0.0),
    cart(0.8, 0.2, 0.0),
    cart(1.5, 0.5, 0.0),
    cart(0.8, 0.8, 0.0),
    cart(0.5, 1.5, 0.0),
    cart(0.2, 0.8, 0.0),
    cart(-0.5, 0.5, 0.0)
  )
  mesh = discretize(octa, DehnTriangulation())
  @test nvertices(mesh) == 8
  @test nelements(mesh) == 6
  @test eltype(mesh) <: Triangle

  # type stability tests
  poly = Pgon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  @inferred discretize(poly, DehnTriangulation())
end

@testitem "HeldTriangulation" setup = [Setup] begin
  𝒫 = Ring(cart.([(0, 0), (1, 0), (1, 1), (2, 1), (2, 2), (1, 2)]))
  @test Meshes.earsccw(𝒫) == [2, 4, 5]

  𝒫 = Ring(cart.([(0, 0), (1, 0), (1, 1), (2, 1), (1, 2)]))
  @test Meshes.earsccw(𝒫) == [2, 4]

  𝒫 = Ring(cart.([(0, 0), (1, 0), (1, 1), (1, 2)]))
  @test Meshes.earsccw(𝒫) == [2, 4]

  𝒫 = Ring(cart.([(0, 0), (1, 1), (1, 2)]))
  @test Meshes.earsccw(𝒫) == []

  𝒫 = Ring(
    cart.([
      (0.443339268495331, 0.283757618605357),
      (0.497822414616971, 0.398142813114205),
      (0.770343126156527, 0.201815462842808),
      (0.761236456732531, 0.330085709922366),
      (0.985658085510286, 0.221530395507904),
      (0.877899962498139, 0.325516131702896),
      (0.561404274882782, 0.540334008885703),
      (0.949459768187313, 0.396227653478068),
      (0.594962560615951, 0.584927547374551),
      (0.324208409133154, 0.607290684450708),
      (0.424085089823892, 0.493532112641353),
      (0.209843417261654, 0.590030658255966),
      (0.27993878548962, 0.525162463476181),
      (0.385557753911967, 0.322338556632868)
    ])
  )
  @test Meshes.earsccw(𝒫) == [1, 3, 5, 6, 8, 10, 12, 14]

  points = cart.([(0, 0), (1, 0), (1, 1), (2, 1), (2, 2), (1, 2)])
  connec = connect.([(4, 5, 6), (3, 4, 6), (3, 6, 1), (1, 2, 3)], Triangle)
  target = SimpleMesh(points, connec)
  poly = Pgon(points)
  mesh = discretize(poly, HeldTriangulation(shuffle=false))
  @test mesh == target
  @test Set(vertices(poly)) == Set(vertices(mesh))
  @test nelements(mesh) == length(vertices(mesh)) - 2

  # https://github.com/JuliaGeometry/Meshes.jl/issues/675
  poly = Pgon(
    cart.([
      (1.1794224993e7, 1.7289506814e7),
      (1.1794045018e7, 1.7289446822e7),
      (1.1793985026e7, 1.7289486817e7),
      (1.1793965029e7, 1.7289586803e7),
      (1.1794105009e7, 1.7289766778e7),
      (1.1794184998e7, 1.7289866764e7),
      (1.179424499e7, 1.728996675e7),
      (1.179424499e7, 1.7290106731e7),
      (1.1794344976e7, 1.7290246711e7),
      (1.1794364973e7, 1.7290386692e7),
      (1.1794504954e7, 1.7290406689e7),
      (1.1794724923e7, 1.729018672e7),
      (1.1794624937e7, 1.7289946753e7),
      (1.1794624937e7, 1.7289806772e7),
      (1.1794564946e7, 1.7289706786e7),
      (1.1794424965e7, 1.7289626797e7)
    ])
  )
  rng = StableRNG(123)
  mesh = discretize(poly, HeldTriangulation(rng))
  @test nvertices(mesh) == 16
  @test nelements(mesh) == 14

  # https://github.com/JuliaGeometry/Meshes.jl/issues/738
  poly = Pgon(
    cart.([
      (-0.5, 0.3296139),
      (-0.19128194, -0.5),
      (-0.37872985, 0.29592824),
      (0.21377224, -0.0076110554),
      (-0.20127837, 0.24671146)
    ])
  )
  rng = StableRNG(123)
  mesh = discretize(poly, HeldTriangulation(rng))
  @test nvertices(mesh) == 5
  @test nelements(mesh) == 3

  # type stability tests
  poly = Pgon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  @inferred discretize(poly, HeldTriangulation())
end

@testitem "DelaunayTriangulation" setup = [Setup] begin
  rng = StableRNG(123)
  poly = Pentagon(cart(0, 0), cart(1, 0), cart(1, 1), cart(0.5, 2), cart(0, 1))
  mesh = discretize(poly, DelaunayTriangulation(rng))
  @test Set(vertices(poly)) == Set(vertices(mesh))
  @test nelements(mesh) == length(vertices(mesh)) - 2

  # rings in any orientation
  outer = cart.([(0, 0), (10, 0), (10, 10), (0, 10)])
  inner = cart.([(3, 3), (3, 7), (7, 7), (7, 3)])
  poly = Pgon(outer, inner)
  mesh = discretize(Pgon(reverse(outer), reverse(inner)), DelaunayTriangulation(rng))
  @test sum(area, mesh) ≈ area(poly)
  @test nelements(mesh) == 8

  # hole touching the outer ring
  touch = Pgon(cart.([(0, 0), (10, 0), (10, 10), (0, 10), (0, 5)]), cart.([(0, 5), (3, 6), (3, 4)]))
  mesh = discretize(touch, DelaunayTriangulation(rng))
  @test sum(area, mesh) ≈ T(97) * u"m^2"
  @test all(t -> area(t) > zero(ℳ)^2, mesh)

  # minimum angle and maximum area
  mesh = discretize(poly, DelaunayTriangulation(rng, minangle=T(30), maxarea=T(1)))
  @test eltype(mesh) <: Triangle
  @test all(t -> minimum(innerangles(t)) ≥ T(29.9) * u"°", mesh)
  @test all(t -> area(t) ≤ T(1) * u"m^2", mesh)
  @test sum(area, mesh) ≈ area(poly)
  @test vertices(poly) ⊆ vertices(mesh)

  # maximum area only
  mesh = discretize(poly, DelaunayTriangulation(rng, maxarea=T(1)))
  @test all(t -> area(t) ≤ T(1) * u"m^2", mesh)
  @test sum(area, mesh) ≈ area(poly)

  # units of the options
  method = DelaunayTriangulation(minangle=T(20), maxarea=T(2))
  @test method.minangle == T(20) * u"°"
  @test method.maxarea == T(2) * u"m^2"
  method = DelaunayTriangulation()
  @test method.minangle == 0u"°"
  @test method.maxarea == Inf * u"m^2"
  @test_throws ArgumentError DelaunayTriangulation(maxarea=T(2) * u"m")

  # options only for 2D polygons
  @test_throws AssertionError discretize(
    Pgon(latlon(0, 0), latlon(0, 1), latlon(1, 1)),
    DelaunayTriangulation(maxarea=T(1))
  )
  @test_throws AssertionError discretize(
    Pgon(cart.([(0, 0, 0), (1, 0, 0), (0, 1, 1)])),
    DelaunayTriangulation(maxarea=T(1))
  )
end

@testitem "Misc triangulations" setup = [Setup] begin
  rng = StableRNG(123)
  for method in [DehnTriangulation(), HeldTriangulation(rng), DelaunayTriangulation(rng)]
    triangle = Triangle(cart(0, 0), cart(1, 0), cart(0, 1))
    mesh = discretize(triangle, method)
    @test vertices(mesh) == [cart(0, 0), cart(1, 0), cart(0, 1)]
    @test nelements(mesh) == 1
    @test mesh[1] ≗ triangle

    quadrangle = Quadrangle(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
    mesh = discretize(quadrangle, method)
    elms = collect(elements(mesh))
    @test vertices(mesh) == [cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1)]
    @test eltype(elms) <: Triangle
    @test length(elms) == 2

    q = Quadrangle(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
    t = Triangle(cart(1, 0), cart(2, 1), cart(1, 1))
    m = Multi([q, t])
    mesh = discretize(m, method)
    elms = collect(elements(mesh))
    @test vertices(mesh) == [collect(eachvertex(q)); collect(eachvertex(t))]
    @test vertices(elms[1]) ⊆ vertices(q)
    @test vertices(elms[2]) ⊆ vertices(q)
    @test vertices(elms[3]) ⊆ vertices(t)
    @test eltype(elms) <: Triangle
    @test length(elms) == 3

    outer = Ring(cart.([(0, 0), (1, 0), (1, 1), (0, 1)]))
    hole1 = Ring(cart.([(0.2, 0.2), (0.4, 0.2), (0.4, 0.4), (0.2, 0.4)]))
    hole2 = Ring(cart.([(0.6, 0.2), (0.8, 0.2), (0.8, 0.4), (0.6, 0.4)]))
    poly = Pgon([outer, reverse(hole1), reverse(hole2)])
    mesh = discretize(poly, method)
    @test nvertices(mesh) == 12
    @test nelements(mesh) == 14
    @test sum(area, mesh) ≈ area(poly)

    # 3D polygons
    poly = Pgon(cart.([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 1)]))
    mesh = discretize(poly, method)
    @test vertices(mesh) == vertices(poly)
    @test eltype(mesh) <: Triangle
    @test nelements(mesh) == 2

    # latlon coordinates
    poly = Pgon(latlon(0, 0), latlon(0, 1), latlon(1, 1), latlon(1, 0))
    mesh = discretize(poly, method)
    @test vertices(mesh) == vertices(poly)
    @test eltype(mesh) <: Triangle
    @test nelements(mesh) == 2

    # preserves order of vertices
    quad = Quadrangle(cart(0, 1, 0), cart(1, 1, 0), cart(1, 0, 0), cart(0, 0, 0))
    mesh = simplexify(quad)
    @test vertices(mesh) == collect(eachvertex(quad))
  end

  for method in [DehnTriangulation(), HeldTriangulation(rng)]
    outer = Ring(cart.([(0, 0), (1, 0), (1, 1), (0, 1)]))
    hole1 = Ring(cart.([(0.2, 0.2), (0.4, 0.2), (0.4, 0.4), (0.2, 0.4)]))
    hole2 = Ring(cart.([(0.6, 0.2), (0.8, 0.2), (0.8, 0.4), (0.6, 0.4)]))
    poly = Pgon([outer, reverse(hole1), reverse(hole2)])
    bpoly = poly |> Bridge(T(0.01))
    mesh = discretizewithin(boundary(bpoly), method)
    @test nvertices(mesh) == 16
    @test nelements(mesh) == 14
    @test all(t -> area(t) > zero(ℳ)^2, mesh)

    # 3D chains
    chain = Ring(cart.([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 1)]))
    mesh = discretizewithin(chain, method)
    @test vertices(mesh) == vertices(chain)
    @test eltype(mesh) <: Triangle
    @test nelements(mesh) == 2
  end
end

@testitem "Difficult triangulations" setup = [Setup] begin
  rng = StableRNG(123)
  for method in [DehnTriangulation(), HeldTriangulation(rng)]
    poly = readpoly(T, joinpath(datadir, "taubin.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "poly1.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "poly2.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "poly3.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "poly4.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "poly5.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "smooth1.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "smooth2.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "smooth3.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "smooth4.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    poly = readpoly(T, joinpath(datadir, "smooth5.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2

    # https://github.com/JuliaGeometry/Meshes.jl/issues/738
    poly = readpoly(T, joinpath(datadir, "hole1.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == 32

    poly = readpoly(T, joinpath(datadir, "hole2.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == 30

    poly = readpoly(T, joinpath(datadir, "hole3.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == 32

    poly = readpoly(T, joinpath(datadir, "hole4.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == 30

    poly = readpoly(T, joinpath(datadir, "hole5.line"))
    mesh = discretize(poly, method)
    @test Set(vertices(poly)) == Set(vertices(mesh))
    @test nelements(mesh) == 32

    # https://github.com/JuliaGeometry/Meshes.jl/issues/1465
    outer = cart.([(0, 2), (0, 0), (10, 0), (10, 10), (0, 10), (0, 8), (3, 8), (3, 2)])
    inner = cart.([(3, 3), (3, 7), (7, 7), (7, 3)])
    poly = Pgon(outer, inner)
    mesh = discretize(poly, method)
    @test area(mesh) ≈ area(poly)
  end

  if T === Float64
    poly = Pgon(
      cart.([
        (-48.03012478813999, -18.323912004531923),
        (-48.030125176275845, -18.323904748608573),
        (-48.03017873307118, -18.323925747019675),
        (-48.03017945243984, -18.32393728592407),
        (-48.030185785831904, -18.32394021501982),
        (-48.03017951837907, -18.323938343610457),
        (-48.030124261780436, -18.32392184444903),
        (-48.0301218833633, -18.323910661117687)
      ])
    )
    mesh = discretize(poly)
    @test nvertices(mesh) == 8
    @test nelements(mesh) == 6
  end

  # degenerate triangle
  poly = Pgon(cart.([(0, 0), (1, 1), (1, 1)]))
  mesh = discretize(poly)
  @test nvertices(mesh) == 3
  @test nelements(mesh) == 1
  @test vertices(mesh) == [cart(0, 0), cart(0, 0), cart(0, 0)]
  @test mesh[1] == Triangle(cart(0, 0), cart(0, 0), cart(0, 0))

  # https://github.com/JuliaGeometry/Meshes.jl/issues/629
  outer = Ring(cart.([(0, 0), (0, 3), (2, 3), (2, 2), (3, 2), (3, 0)]))
  inner = Ring(cart.([(1, 1), (1, 2), (2, 2), (2, 1)]))
  poly = Pgon(outer, inner)
  mesh = discretize(poly)
  @test all(v -> !any(isnan, to(v)), vertices(mesh))
  @test Set(vertices(poly)) ⊆ Set(vertices(mesh))
  @test sum(measure, mesh) ≈ measure(poly)
end

@testitem "ManualSimplexification" setup = [Setup] begin
  box = Box(cart(0), cart(1))
  mesh = discretize(box, ManualSimplexification())
  @test nvertices(mesh) == 2
  @test nelements(mesh) == 1
  @test eltype(mesh) <: Segment

  box = Box(cart(0, 0), cart(1, 1))
  mesh = discretize(box, ManualSimplexification())
  @test nvertices(mesh) == 4
  @test nelements(mesh) == 2
  @test eltype(mesh) <: Triangle

  box = Box(cart(0, 0, 0), cart(1, 1, 1))
  mesh = discretize(box, ManualSimplexification())
  @test nvertices(mesh) == 8
  @test nelements(mesh) == 5
  @test eltype(mesh) <: Tetrahedron

  box = Box(latlon(0, 0), latlon(45, 45))
  mesh = discretize(box, ManualSimplexification())
  @test nvertices(mesh) == 4
  @test nelements(mesh) == 2
  @test eltype(mesh) <: Triangle

  tetra = Tetrahedron(cart(0, 0, 0), cart(1, 0, 0), cart(0, 1, 0), cart(0, 0, 1))
  mesh = discretize(tetra, ManualSimplexification())
  @test nvertices(mesh) == 4
  @test nelements(mesh) == 1
  @test eltype(mesh) <: Tetrahedron
  @test measure(mesh) ≈ measure(tetra)

  wedge = Wedge(cart(0, 0, 0), cart(1, 0, 0), cart(0, 1, 0), cart(0, 0, 1), cart(0.5, 0, 1), cart(0, 0.5, 1))
  mesh = discretize(wedge, ManualSimplexification())
  @test nvertices(mesh) == 6
  @test nelements(mesh) == 3
  @test eltype(mesh) <: Tetrahedron
  @test measure(mesh) ≈ T(7 / 24) * u"m^3"

  box = Box(cart(0, 0, 0), cart(1, 1, 1))
  hexa = Hexahedron(
    cart(0, 0, 0),
    cart(1, 0, 0),
    cart(1, 1, 0),
    cart(0, 1, 0),
    cart(0, 0, 1),
    cart(1, 0, 1),
    cart(1, 1, 1),
    cart(0, 1, 1)
  )
  bmesh = discretize(box, ManualSimplexification())
  hmesh = discretize(hexa, ManualSimplexification())
  @test bmesh == hmesh

  # tetrahedra follow the VTK orientation
  for tetra in elements(hmesh)
    a, b, c, d = vertices(tetra)
    @test (b - a) ⋅ ((c - a) × (d - a)) > zero(T) * u"m^3"
  end
end

@testitem "RegularDiscretization" setup = [Setup] begin
  bezier = BezierCurve([cart(0, 0), cart(1, 0), cart(1, 1)])
  mesh = discretize(bezier, RegularDiscretization(10))
  @test nvertices(mesh) == 11
  @test nelements(mesh) == 10
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  curve = ParametrizedCurve(t -> cart(cos(t), sin(t)), (T(0), T(2π)))
  mesh = discretize(curve, RegularDiscretization(10))
  @test nvertices(mesh) == 11
  @test nelements(mesh) == 10
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  box = Box(cart(0, 0), cart(2, 2))
  mesh = discretize(box, RegularDiscretization(10))
  @test mesh isa CartesianGrid
  @test nvertices(mesh) == 121
  @test nelements(mesh) == 100
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  box = Box(merc(0, 0), merc(2, 2))
  mesh = discretize(box, RegularDiscretization(10))
  @test mesh isa RegularGrid
  @test crs(mesh) <: Mercator
  @test nvertices(mesh) == 121
  @test nelements(mesh) == 100
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  box = Box(latlon(-50, 150), latlon(50, 30))
  mesh = discretize(box, RegularDiscretization(10))
  @test mesh isa RegularGrid
  @test crs(mesh) <: LatLon
  @test nvertices(mesh) == 121
  @test nelements(mesh) == 100
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  ball = Ball(cart(0, 0), T(1))
  mesh = discretize(ball, RegularDiscretization(10))
  @test nvertices(mesh) == 11 * 10 + 1
  @test nelements(mesh) == 10 * 10 + 10
  @test eltype(mesh) <: Ngon
  @test nvertices.(mesh) ⊆ [3, 4]

  ball = Ball(cart(0, 0, 0), T(1))
  mesh = discretize(ball, RegularDiscretization(10))
  @test nvertices(mesh) == 11 * 11 * 10 + 2 * 11 + 1
  @test nelements(mesh) == 10 * 10 * 10 + 2 * 10 * 10 + 10 * 10 + 2 * 10
  @test eltype(mesh) <: Polyhedron
  @test nvertices.(mesh) ⊆ [4, 5, 6, 8]
  @test measure(mesh) ≈ measure(simplexify(mesh))

  sphere = Sphere(cart(0, 0), T(1))
  mesh = discretize(sphere, RegularDiscretization(10))
  @test nvertices(mesh) == 10
  @test nelements(mesh) == 10
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  sphere = Sphere(cart(0, 0, 0), T(1))
  mesh = discretize(sphere, RegularDiscretization(10))
  @test nvertices(mesh) == 11 * 10 + 2
  @test nelements(mesh) == 10 * 10 + 2 * 10
  @test eltype(mesh) <: Ngon
  @test nvertices.(mesh) ⊆ [3, 4]

  ellip = Ellipsoid((T(3), T(2), T(1)))
  mesh = discretize(ellip, RegularDiscretization(10))
  @test nvertices(mesh) == 11 * 10 + 2
  @test nelements(mesh) == 10 * 10 + 2 * 10
  @test eltype(mesh) <: Ngon
  @test nvertices.(mesh) ⊆ [3, 4]

  disk = Disk(Plane(cart(0, 0, 0), vector(0, 0, 1)), T(1))
  mesh = discretize(disk, RegularDiscretization(10))
  @test nvertices(mesh) == 11 * 10 + 1
  @test nelements(mesh) == 10 * 10 + 10
  @test eltype(mesh) <: Ngon
  @test nvertices.(mesh) ⊆ [3, 4]

  cyl = Cylinder(Plane(cart(0, 0, 0), vector(0, 0, 1)), Plane(cart(1, 1, 1), vector(0, 0, 1)), T(1))
  mesh = discretize(cyl, RegularDiscretization(10))
  @test nvertices(mesh) == 11 * 10 * 11 + 11
  @test nelements(mesh) == 11 * 10 * 10
  @test eltype(mesh) <: Polyhedron
  @test nvertices.(mesh) ⊆ [6, 8]

  cylsurf = CylinderSurface(Plane(cart(0, 0, 0), vector(0, 0, 1)), Plane(cart(1, 1, 1), vector(0, 0, 1)), T(1))
  mesh = discretize(cylsurf, RegularDiscretization(10))
  @test nvertices(mesh) == 10 * 11 + 2
  @test nelements(mesh) == 10 * 10 + 2 * 10
  @test eltype(mesh) <: Ngon
  @test nvertices.(mesh) ⊆ [3, 4]

  cone = Cone(Disk(Plane(cart(0, 0, 0), vector(0, 0, 1)), T(1)), cart(0, 0, 1))
  mesh = discretize(cone, RegularDiscretization(10))
  @test nvertices(mesh) == 11 * 10 * 11 + 11 + 1
  @test nelements(mesh) == 10 * 10 * 10 + 10 * 10 + 10 * 10 + 10
  @test eltype(mesh) <: Polyhedron
  @test nvertices.(mesh) ⊆ [4, 5, 6, 8]
  @test measure(mesh) ≈ measure(simplexify(mesh))

  consurf = ConeSurface(Disk(Plane(cart(0, 0, 0), vector(0, 0, 1)), T(1)), cart(0, 0, 1))
  mesh = discretize(consurf, RegularDiscretization(10))
  @test nvertices(mesh) == 10 * 11 + 2
  @test nelements(mesh) == 10 * 10 + 2 * 10
  @test eltype(mesh) <: Ngon
  @test nvertices.(mesh) ⊆ [3, 4]

  frust = Frustum(Disk(Plane(cart(0, 0, 0), vector(0, 0, 1)), T(2)), Disk(Plane(cart(0, 0, 1), vector(0, 0, 1)), T(1)))
  mesh = discretize(frust, RegularDiscretization(10))
  @test nvertices(mesh) == 11 * 10 * 11 + 11
  @test nelements(mesh) == 11 * 10 * 10
  @test eltype(mesh) <: Polyhedron
  @test nvertices.(mesh) ⊆ [6, 8]
  @test measure(mesh) ≈ measure(simplexify(mesh))

  parab = rand(Paraboloid)
  mesh = discretize(parab, RegularDiscretization(10))
  @test nvertices(mesh) == 10 * (10 + 1) + 1
  @test nelements(mesh) == 10 * (10 + 1)
  @test eltype(mesh) <: Ngon
  @test nvertices.(mesh) ⊆ [3, 4]

  poly = Pgon(cart.([(0, 0), (0, 1), (1, 2), (2, 1), (2, 0)]))
  mesh = discretize(poly, RegularDiscretization(10))
  @test mesh isa SubGrid
  grid = parent(mesh)
  @test grid isa CartesianGrid
  @test eltype(mesh) <: Quadrangle
  @test all(intersects(poly), mesh)

  tri = Triangle(cart(0, 0), cart(1, 0), cart(0, 1))
  mesh = discretize(tri, RegularDiscretization(10))
  @test mesh isa SubGrid
  grid = parent(mesh)
  @test grid isa CartesianGrid
  @test eltype(mesh) <: Quadrangle
  @test all(intersects(tri), mesh)
end

@testitem "Discretize" setup = [Setup] begin
  bezier = BezierCurve(cart(0, 0), cart(10, 0), cart(10, 10))
  mesh = discretize(bezier)
  @test topology(mesh) == GridTopology((50,), (false,))
  @test nvertices(mesh) == 51
  @test nelements(mesh) == 50
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  bezier = BezierCurve(latlon(0, 0), latlon(0, 10), latlon(10, 10))
  mesh = discretize(bezier) |> refinemaxlen
  @test topology(mesh) == GridTopology((50,), (false,))
  @test nvertices(mesh) == 51
  @test nelements(mesh) == 50
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  bezier = BezierCurve(cart(0, 0), cart(10, 0), cart(10, 10), cart(0, 0))
  mesh = discretize(bezier)
  @test topology(mesh) == GridTopology((50,), (true,))
  @test nvertices(mesh) == 50
  @test nelements(mesh) == 50
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  bezier = BezierCurve(latlon(0, 0), latlon(0, 10), latlon(10, 10), latlon(0, 0))
  mesh = discretize(bezier) |> refinemaxlen
  @test topology(mesh) == GridTopology((50,), (true,))
  @test nvertices(mesh) == 50
  @test nelements(mesh) == 50
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  curve = ParametrizedCurve(t -> Point(cos(t), sin(t), T(0.2) * t), (T(0), T(4π)))
  mesh = discretize(curve)
  @test topology(mesh) == GridTopology((50,), (false,))
  @test nvertices(mesh) == 51
  @test nelements(mesh) == 50
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  curve = ParametrizedCurve(t -> Point(cospi(2t), sinpi(2t)))
  mesh = discretize(curve)
  @test topology(mesh) == GridTopology((50,), (true,))
  @test nvertices(mesh) == 50
  @test nelements(mesh) == 50
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  box = Box(cart(0, 0), cart(10, 10))
  mesh = discretize(box)
  @test topology(mesh) == GridTopology((1, 1), (false, false))
  @test nvertices(mesh) == 2 * 2
  @test nelements(mesh) == 1 * 1
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  box = Box(latlon(0, 0), latlon(10, 10))
  mesh = discretize(box) |> refinemaxlen
  @test topology(mesh) == GridTopology((4, 4), (false, false))
  @test nvertices(mesh) == 25
  @test nelements(mesh) == 16
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  box = Box(cart(0, 0, 0), cart(10, 10, 10))
  mesh = discretize(box)
  @test topology(mesh) == GridTopology((1, 1, 1), (false, false, false))
  @test nvertices(mesh) == 2 * 2 * 2
  @test nelements(mesh) == 1 * 1 * 1
  @test eltype(mesh) <: Hexahedron
  @test nvertices.(mesh) ⊆ [8]

  ball = Ball(cart(0, 0), T(1))
  mesh = discretize(ball)
  @test !(eltype(mesh) <: Triangle)
  @test !(eltype(mesh) <: Quadrangle)
  @test nelements(mesh) == 150

  ball = Ball(cart(0, 0, 0), T(1))
  mesh = discretize(ball)
  @test !(eltype(mesh) <: Hexahedron)
  @test nelements(mesh) == 7800

  sphere = Sphere(cart(0, 0, 0), T(1))
  mesh = discretize(sphere)
  @test !(eltype(mesh) <: Triangle)
  @test !(eltype(mesh) <: Quadrangle)
  @test nelements(mesh) == 2600

  cyl = Cylinder(T(1))
  mesh = discretize(cyl)
  @test !(eltype(mesh) <: Wedge)
  @test !(eltype(mesh) <: Hexahedron)
  @test nelements(mesh) == 300

  cylsurf = CylinderSurface(T(1))
  mesh = discretize(cylsurf)
  @test !(eltype(mesh) <: Triangle)
  @test !(eltype(mesh) <: Quadrangle)
  @test nelements(mesh) == 200

  cone = Cone(Disk(Plane(cart(0, 0, 0), vector(0, 0, 1)), T(1)), cart(0, 0, 1))
  mesh = discretize(cone)
  @test !(eltype(mesh) <: Hexahedron)
  @test nelements(mesh) == 450

  frust = Frustum(Disk(Plane(cart(0, 0, 0), vector(0, 0, 1)), T(2)), Disk(Plane(cart(0, 0, 1), vector(0, 0, 1)), T(1)))
  mesh = discretize(frust)
  @test !(eltype(mesh) <: Wedge)
  @test !(eltype(mesh) <: Hexahedron)
  @test nelements(mesh) == 300

  seg = Segment(cart(0, 0), cart(10, 10))
  mesh = discretize(seg)
  @test topology(mesh) == GridTopology((1,), (false,))
  @test nvertices(mesh) == 2
  @test nelements(mesh) == 1
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  seg = Segment(latlon(0, 0), latlon(10, 10))
  mesh = discretize(seg) |> refinemaxlen
  @test topology(mesh) == GridTopology((4,), (false,))
  @test nvertices(mesh) == 5
  @test nelements(mesh) == 4
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  rope = Rope(cart(0, 0), cart(10, 0), cart(0, 10))
  mesh = discretize(rope)
  @test topology(mesh) == GridTopology((2,), (false,))
  @test nvertices(mesh) == 3
  @test nelements(mesh) == 2
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  rope = Rope(latlon(0, 0), latlon(0, 10), latlon(10, 0))
  mesh = discretize(rope) |> refinemaxlen
  @test topology(mesh) == GridTopology((8,), (false,))
  @test nvertices(mesh) == 9
  @test nelements(mesh) == 8
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  ring = Ring(cart(0, 0), cart(10, 0), cart(0, 10))
  mesh = discretize(ring)
  @test topology(mesh) == GridTopology((3,), (true,))
  @test nvertices(mesh) == 3
  @test nelements(mesh) == 3
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  ring = Ring(latlon(0, 0), latlon(0, 10), latlon(10, 0))
  mesh = discretize(ring) |> refinemaxlen
  @test topology(mesh) == GridTopology((12,), (true,))
  @test nvertices(mesh) == 12
  @test nelements(mesh) == 12
  @test eltype(mesh) <: Segment
  @test nvertices.(mesh) ⊆ [2]

  tri = Triangle(cart(0, 0), cart(10, 0), cart(0, 10))
  mesh = discretize(tri)
  @test nvertices(mesh) == 3
  @test nelements(mesh) == 1
  @test eltype(mesh) <: Triangle
  @test nvertices.(mesh) ⊆ [3]

  tri = Triangle(latlon(0, 0), latlon(0, 10), latlon(10, 0))
  mesh = discretize(tri) |> refinemaxlen
  @test nvertices(mesh) == 15
  @test nelements(mesh) == 16
  @test eltype(mesh) <: Triangle
  @test nvertices.(mesh) ⊆ [3]

  quad = Quadrangle(cart(0, 0), cart(10, 0), cart(10, 10), cart(0, 10))
  mesh = discretize(quad)
  @test topology(mesh) == GridTopology((1, 1), (false, false))
  @test nvertices(mesh) == 4
  @test nelements(mesh) == 1
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  quad = Quadrangle(latlon(0, 0), latlon(0, 10), latlon(10, 10), latlon(10, 0))
  mesh = discretize(quad) |> refinemaxlen
  @test topology(mesh) == GridTopology((4, 4), (false, false))
  @test nvertices(mesh) == 25
  @test nelements(mesh) == 16
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  outer = cart.([(0, 0), (10, 0), (10, 10), (0, 10)])
  hole1 = cart.([(2, 2), (2, 4), (4, 4), (4, 2)])
  hole2 = cart.([(6, 2), (6, 4), (8, 4), (8, 2)])
  poly = Pgon([outer, hole1, hole2])
  mesh = discretize(poly)
  @test nvertices(mesh) == 12
  @test nelements(mesh) == 14
  @test eltype(mesh) <: Triangle
  @test nvertices.(mesh) ⊆ [3]

  outer = latlon.([(0, 0), (0, 10), (10, 10), (10, 0)])
  hole1 = latlon.([(2, 2), (4, 2), (4, 4), (2, 4)])
  hole2 = latlon.([(2, 6), (4, 6), (4, 8), (2, 8)])
  poly = Pgon([outer, hole1, hole2])
  mesh = discretize(poly) |> refinemaxlen
  @test nvertices(mesh) == 41
  @test nelements(mesh) == 60
  @test eltype(mesh) <: Triangle
  @test nvertices.(mesh) ⊆ [3]

  tri = Triangle(cart(-10, 0), cart(0, 0), cart(-10, 10))
  quad = Quadrangle(cart(0, 0), cart(10, 0), cart(10, 10), cart(0, 10))
  multi = Multi([tri, quad])
  mesh = discretize(multi)
  @test nvertices(mesh) == 7
  @test nelements(mesh) == 2
  @test mesh[1] == tri
  @test mesh[2] == quad

  tri = Triangle(latlon(0, -10), latlon(0, 0), latlon(10, -10))
  quad = Quadrangle(latlon(0, 0), latlon(0, 10), latlon(10, 10), latlon(10, 0))
  multi = Multi([tri, quad])
  mesh = discretize(multi) |> refinemaxlen
  @test nvertices(mesh) == 40
  @test nelements(mesh) == 48
  @test eltype(mesh) <: Triangle
  @test nvertices.(mesh) ⊆ [3]

  box = Box(cart(0, 0), cart(10, 10))
  tbox = TransformedGeometry(box, Proj(Mercator))
  mesh = discretize(tbox)
  @test topology(mesh) == GridTopology((1, 1), (false, false))
  @test nvertices(mesh) == 4
  @test nelements(mesh) == 1
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  box = Box(latlon(0, 0), latlon(10, 10))
  tbox = TransformedGeometry(box, Proj(Mercator))
  mesh = discretize(tbox)
  @test topology(mesh) == GridTopology((4, 4), (false, false))
  @test nvertices(mesh) == 25
  @test nelements(mesh) == 16
  @test eltype(mesh) <: Quadrangle
  @test nvertices.(mesh) ⊆ [4]

  grid = cartgrid(10)
  @test discretize(grid) == grid
  grid = cartgrid(10, 10)
  @test discretize(grid) == grid
  grid = cartgrid(10, 10, 10)
  @test discretize(grid) == grid

  mesh = SimpleMesh([cart(0, 0), cart(1, 0), cart(1, 1)], connect.([(1, 2, 3)]))
  @test discretize(mesh) == mesh
end

@testitem "Simplexify" setup = [Setup] begin
  # simplexify is a helper function that calls an
  # appropriate discretization method depending on
  # the geometry type that is given to it
  seg = Segment(cart(0), cart(1))
  msh = simplexify(seg)
  @test eltype(msh) <: Segment
  @test topology(msh) == GridTopology(1)
  @test nvertices(msh) == 2
  @test nelements(msh) == 1
  @test msh[1] == Segment(cart(0), cart(1))

  chn = Rope(cart.([(0, 0), (1, 0), (1, 1)]))
  msh = simplexify(chn)
  @test eltype(msh) <: Segment
  @test nvertices(msh) == 3
  @test nelements(msh) == 2
  @test msh[1] == Segment(cart(0, 0), cart(1, 0))
  @test msh[2] == Segment(cart(1, 0), cart(1, 1))
  chn = Ring(cart.([(0, 0), (1, 0), (1, 1)]))
  msh = simplexify(chn)
  @test eltype(msh) <: Segment
  @test nvertices(msh) == 3
  @test nelements(msh) == 3
  @test msh[1] == Segment(cart(0, 0), cart(1, 0))
  @test msh[2] == Segment(cart(1, 0), cart(1, 1))
  @test msh[3] == Segment(cart(1, 1), cart(0, 0))

  sph = Sphere(cart(0, 0), T(1))
  msh = simplexify(sph)
  @test eltype(msh) <: Segment
  @test nvertices(msh) == nelements(msh)

  bez = BezierCurve(cart.([(0, 0), (1, 0), (1, 1)]))
  msh = simplexify(bez)
  @test eltype(msh) <: Segment
  @test nvertices(msh) == nelements(msh) + 1

  curve = ParametrizedCurve(t -> cart(cos(t), sin(t)), (T(0), T(2π)))
  msh = simplexify(curve)
  @test eltype(msh) <: Segment
  @test nvertices(msh) == nelements(msh) + 1

  box = Box(cart(0), cart(1))
  msh = simplexify(box)
  @test eltype(msh) <: Segment
  @test nvertices(msh) == 2
  @test nelements(msh) == 1
  @test msh[1] == Segment(cart(0), cart(1))

  box = Box(cart(0, 0), cart(1, 1))
  ngon = Quadrangle(cart(0, 0), cart(1, 0), cart(1, 1), cart(0, 1))
  poly = readpoly(T, joinpath(datadir, "taubin.line"))
  for geom in [box, ngon, poly]
    bound = boundary(geom)
    mesh = simplexify(geom)
    @test Set(vertices(bound)) == Set(vertices(mesh))
    @test nelements(mesh) == length(vertices(mesh)) - 2
  end

  # triangulation of multi geometries
  box1 = Box(cart(0, 0), cart(1, 1))
  box2 = Box(cart(1, 1), cart(2, 2))
  multi = Multi([box1, box2])
  mesh = simplexify(multi)
  @test nvertices(mesh) == 8
  @test nelements(mesh) == 4

  # triangulation of spheres
  sphere = Sphere(cart(0, 0, 0), T(1))
  mesh = simplexify(sphere)
  @test eltype(mesh) <: Triangle
  xs = to.(vertices(mesh))
  @test all(x -> norm(x) ≈ oneunit(ℳ), xs)

  # triangulation of cylinder surfaces
  cylsurf = CylinderSurface(T(1))
  mesh = simplexify(cylsurf)
  @test eltype(mesh) <: Triangle
  xs = to.(vertices(mesh))
  @test all(x -> -oneunit(ℳ) ≤ x[1] ≤ oneunit(ℳ), xs)
  @test all(x -> -oneunit(ℳ) ≤ x[2] ≤ oneunit(ℳ), xs)
  @test all(x -> zero(ℳ) ≤ x[3] ≤ oneunit(ℳ), xs)

  # triangulation of balls
  ball = Ball(cart(0, 0), T(1))
  mesh = simplexify(ball)
  @test eltype(mesh) <: Triangle
  xs = to.(vertices(mesh))
  @test all(x -> norm(x) ≤ oneunit(ℳ) + eps(T) * u"m", xs)

  # triangulation of meshes
  grid = cartgrid(3, 3)
  mesh = simplexify(grid)
  gpts = vertices(grid)
  mpts = vertices(mesh)
  @test nvertices(mesh) == 16
  @test nelements(mesh) == 18
  @test collect(mpts) == collect(gpts)
  @test eltype(mesh) <: Triangle
  @test measure(mesh) == measure(grid)

  # https://github.com/JuliaGeometry/Meshes.jl/issues/499
  quad = Quadrangle(cart(0, 1, -1), cart(0, 1, 1), cart(0, -1, 1), cart(0, -1, -1))
  mesh = simplexify(quad)
  @test vertices(mesh) == collect(eachvertex(quad))

  # tetrahedralization
  box = Box(cart(0, 0, 0), cart(1, 1, 1))
  hex = Hexahedron(
    cart(0, 0, 0),
    cart(1, 0, 0),
    cart(1, 1, 0),
    cart(0, 1, 0),
    cart(0, 0, 1),
    cart(1, 0, 1),
    cart(1, 1, 1),
    cart(0, 1, 1)
  )
  bmesh = simplexify(box)
  hmesh = simplexify(hex)
  @test bmesh == hmesh
  @test nvertices(bmesh) == 8
  @test nelements(bmesh) == 5
end
