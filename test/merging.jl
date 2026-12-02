@testitem "Merging" setup = [Setup] begin
  s = Sphere(cart(0, 0, 0), T(1))
  c = CylinderSurface(T(1))
  m = merge(s, c)
  @test m isa Multi
  @test eltype(parent(m)) <: Primitive

  s = Sphere(cart(0, 0, 0), T(1))
  b = Box(cart(0, 0, 0), cart(1, 1, 1))
  ms = Multi([s])
  mb = Multi([b])
  @test merge(ms, b) == merge(ms, mb) == merge(s, mb)
  m = merge(ms, mb)
  @test m isa Multi
  @test eltype(parent(m)) <: Primitive

  m1 = SimpleMesh([cart(0, 0, 0), cart(1, 0, 0), cart(0, 1, 0)], [connect((1, 2, 3))])
  m2 = SimpleMesh([cart(0, 0, 0), cart(1, 0, 0), cart(1, 1, 0), cart(0, 1, 0)], [connect((1, 2, 3, 4))])
  m = merge(m1, m2)
  @test m isa Mesh
  @test eltype(m) <: Ngon

  m = reduce(merge, [m1, m2, m1])
  @test vertices(m) == [vertices(m1); vertices(m2); vertices(m1)]
  @test collect(elements(topology(m))) == [connect((1, 2, 3)), connect((4, 5, 6, 7)), connect((8, 9, 10))]
end
