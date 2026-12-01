@testitem "Bounding boxes" setup = [Setup] begin
  p = cart(0, 0)
  @test boundingbox(p) == Box(p, p)
  @test @allocated(boundingbox(p)) < 50

  b = Box(cart(0, 0), cart(1, 1))
  @test boundingbox(b) == b
  @test @allocated(boundingbox(b)) < 50

  r = Ray(cart(0, 0), vector(1, 0))
  @test boundingbox(r) == Box(cart(0, 0), cart(T(Inf), 0))
  @test @allocated(boundingbox(r)) < 50
  r = Ray(cart(1, 1), vector(0, 1))
  @test boundingbox(r) == Box(cart(1, 1), cart(1, T(Inf)))
  @test @allocated(boundingbox(r)) < 50
  r = Ray(cart(1, 1), vector(-1, -1))
  @test boundingbox(r) == Box(cart(T(-Inf), T(-Inf)), cart(1, 1))
  @test @allocated(boundingbox(r)) < 50
  r = Ray(cart(-1, 1), vector(1, -1))
  @test boundingbox(r) == Box(cart(-1, T(-Inf)), cart(T(Inf), 1))
  @test @allocated(boundingbox(r)) < 50

  l = Line(cart(1, 1), cart(2, 2))
  @test boundingbox(l) == Box(cart(T(-Inf), T(-Inf)), cart(T(Inf), T(Inf)))
  l = Line(cart(1, 3), cart(2, 3))
  @test boundingbox(l) == Box(cart(T(-Inf), 3), cart(T(Inf), 3))

  p = Plane(cart(1, 2, 3), vector(0, 0, 1))
  @test boundingbox(p) == Box(cart(T(-Inf), T(-Inf), 3), cart(T(Inf), T(Inf), 3))
  p = Plane(cart(0, 0, 0), vector(1, 0, -1))
  @test boundingbox(p) == Box(cart(T(-Inf), T(-Inf), T(-Inf)), cart(T(Inf), T(Inf), T(Inf)))

  b = Ball(cart(0, 0), T(1))
  @test boundingbox(b) == Box(cart(-1, -1), cart(1, 1))
  @test @allocated(boundingbox(b)) < 50
  b = Ball(cart(1, 1), T(1))
  @test boundingbox(b) == Box(cart(0, 0), cart(2, 2))
  @test @allocated(boundingbox(b)) < 50

  s = Sphere(cart(0, 0), T(1))
  @test boundingbox(s) == Box(cart(-1, -1), cart(1, 1))
  @test @allocated(boundingbox(s)) < 50
  s = Sphere(cart(1, 1), T(1))
  @test boundingbox(s) == Box(cart(0, 0), cart(2, 2))
  @test @allocated(boundingbox(s)) < 50

  p = Plane(cart(1, 2, 3), vector(0, 0, 1))
  b = Box(cart(-1, 0, 3), cart(3, 4, 3))
  @test boundingbox(Circle(p, T(2))) == b
  @test boundingbox(Disk(p, T(2))) == b

  p = Plane(cart(0, 0, 0), vector(1, 1, 0))
  δ = sqrt(T(2))
  b = Box(cart(-δ, -δ, -2), cart(δ, δ, 2))
  @test boundingbox(Circle(p, T(2))) ≈ b

  p = Plane(cart(0, 0, 0), vector(0, 0, 1))
  δ = T(0.002)
  b = Box(cart(-δ, -δ, 0), cart(δ, δ, 0))
  @test boundingbox(Circle(p, T(2) * u"mm")) ≈ b

  p = cart(1, 2, 3)
  radii = (T(3), T(2), T(1))
  e = Ellipsoid(radii, p)
  @test boundingbox(e) == Box(cart(-2, 0, 2), cart(4, 4, 4))

  e = Ellipsoid(radii, p, RotZ(T(π / 4)))
  δ = sqrt(T(13) / 2)
  @test boundingbox(e) ≈ Box(cart(1 - δ, 2 - δ, 2), cart(1 + δ, 2 + δ, 4))

  c = Cylinder(T(1))
  b = boundingbox(c)
  @test b == Box(cart(-1, -1, 0), cart(1, 1, 1))

  c = CylinderSurface(T(1))
  b = boundingbox(c)
  @test b == Box(cart(-1, -1, 0), cart(1, 1, 1))

  c = Cone(Disk(Plane(cart(0, 0, 0), vector(0, 0, 1)), T(1)), cart(0, 0, 1))
  b = boundingbox(c)
  @test b == Box(cart(-1, -1, 0), cart(1, 1, 1))

  c = ConeSurface(Disk(Plane(cart(0, 0, 0), vector(0, 0, 1)), T(1)), cart(0, 0, 1))
  b = boundingbox(c)
  @test b == Box(cart(-1, -1, 0), cart(1, 1, 1))

  bot = Disk(Plane(cart(1, 2, 3), vector(0, 0, 1)), T(2))
  top = Disk(Plane(cart(5, 0, 7), vector(0, 0, 1)), T(1))
  b = Box(cart(-1, -1, 3), cart(6, 4, 7))
  @test boundingbox(FrustumSurface(bot, top)) == b
  @test boundingbox(Frustum(bot, top)) == b

  p = Paraboloid(cart(1, 2, 3), T(5), T(4))
  @test boundingbox(p) ≈ Box(cart(-4, -3, 3), cart(6, 7, 73 / 16))

  b = Box(cart(-3, -1), cart(0.5, 0.5))
  s = Sphere(cart(0, 0), T(2))
  m = Multi([b, s])
  d = GeometrySet([b, s])
  @test boundingbox(m) == Box(cart(-3, -2), cart(2, 2))
  @test boundingbox(d) == Box(cart(-3, -2), cart(2, 2))
  if Sys.iswindows() && VERSION < v"1.10"
    @test @allocated(boundingbox(m)) < 4100
    @test @allocated(boundingbox(d)) < 4100
  else
    @test @allocated(boundingbox(m)) < 2600
    @test @allocated(boundingbox(d)) < 2600
  end

  b1 = Box(cart(0, 0), cart(1, 1))
  b2 = Box(cart(-1, -1), cart(0.5, 0.5))
  m = Multi([b1, b2])
  d = GeometrySet([b1, b2])
  @test boundingbox(m) == Box(cart(-1, -1), cart(1, 1))
  @test boundingbox(d) == Box(cart(-1, -1), cart(1, 1))
  @test @allocated(boundingbox(m)) < 50
  @test @allocated(boundingbox(d)) < 50

  d = PointSet(cart(0, 0), cart(1, 2), cart(2, 1))
  @test boundingbox(d) == Box(cart(0, 0), cart(2, 2))
  @test @allocated(boundingbox(d)) < 50
  d = PointSet(cart(1, 2), cart(2, 1))
  @test boundingbox(d) == Box(cart(1, 1), cart(2, 2))
  @test @allocated(boundingbox(d)) < 50

  d = cartgrid(10, 10)
  @test boundingbox(d) == Box(cart(0, 0), cart(10, 10))
  @test @allocated(boundingbox(d)) < 50
  d = cartgrid(100, 200)
  @test boundingbox(d) == Box(cart(0, 0), cart(100, 200))
  @test @allocated(boundingbox(d)) < 50
  d = CartesianGrid(cart(1, 1), cart(11, 11))
  @test boundingbox(d) == Box(cart(1, 1), cart(11, 11))
  @test @allocated(boundingbox(d)) < 50

  d = PointSet(cart(0, 0), cart(1, 2), cart(2, 1))
  v = view(d, 1:2)
  @test boundingbox(v) == Box(cart(0, 0), cart(1, 2))
  @test @allocated(boundingbox(v)) < 50

  d = cartgrid(10, 10)
  v = view(d, 1:2)
  @test boundingbox(v) == Box(cart(0, 0), cart(2, 1))
  @test @allocated(boundingbox(v)) < 10000

  g = cartgrid(10, 10)
  d = convert(RectilinearGrid, g)
  @test boundingbox(d) == Box(cart(0, 0), cart(10, 10))
  @test @allocated(boundingbox(d)) < 50

  g = cartgrid(10, 10)
  d = TransformedGrid(g, Rotate(T(π / 2)))
  @test boundingbox(d) ≈ Box(cart(-10, 0), cart(0, 10))
  @test @allocated(boundingbox(d)) < 3000

  g = cartgrid(10, 10)
  rg = convert(RectilinearGrid, g)
  d = TransformedGrid(rg, Rotate(T(π / 2)))
  @test boundingbox(d) ≈ Box(cart(-10, 0), cart(0, 10))
  @test @allocated(boundingbox(d)) < 3000

  g = cartgrid(10, 10)
  m = convert(SimpleMesh, g)
  @test boundingbox(m) == Box(cart(0, 0), cart(10, 10))
  @test @allocated(boundingbox(m)) < 50

  # latlon coordinates
  t = Triangle(latlon(0, 0), latlon(0, 2), latlon(1, 1))
  @test boundingbox(t) == Box(latlon(0, 0), latlon(1, 2))
  @test @allocated(boundingbox(t)) < 50

  p = Pentagon(latlon(1, 6), latlon(10, 2), latlon(16, 10), latlon(10, 18), latlon(1, 14))
  @test boundingbox(p) == Box(latlon(1, 2), latlon(16, 18))
  @test @allocated(boundingbox(p)) < 50

  d = PointSet(latlon(0, 0), latlon(2, 1), latlon(1, 2))
  @test boundingbox(d) == Box(latlon(0, 0), latlon(2, 2))
  @test @allocated(boundingbox(d)) < 50

  # CRS propagation
  r = Ray(merc(-1, 1), vector(1, -1))
  @test crs(boundingbox(r)) === crs(r)
  g = CartesianGrid(merc(0, 0), merc(10, 10))
  m = convert(SimpleMesh, g)
  @test crs(boundingbox(m)) === crs(m)

  # 1D segment
  s = Segment(cart(0), cart(1))
  b = boundingbox(s)
  @test b == Box(cart(0), cart(1))
end
