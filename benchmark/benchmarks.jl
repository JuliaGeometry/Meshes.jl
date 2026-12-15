using BenchmarkTools
using Meshes
using Unitful
using LinearAlgebra

# auxiliary variables
point = Point(0, 0)
points = rand(Point, 100)
sphere = Sphere((0, 0), 1)
seg1 = Segment((1, 2, 3), (4, 6, 5))
seg2 = Segment((7, 1, 5), (2, 3, 8))
ring1 = Ring([sphere(t) for t in range(0.1, 1.0, length=5)])
ring2 = Ring([sphere(t) for t in range(0.1, 1.0, length=1500)])
poly1 = Pgon([sphere(t) for t in 0.1:0.1:1.0])
poly2 = Pgon([sphere(t) + Vec(1, 0) for t in 0.1:0.1:1.0])
poly3 = Pgon((3.5, 0.25), (4.5, 0.25), (4.5, 1.25), (3.5, 1.25))
multi1 = Multi([Pgon((3i, 0), (3i+1, 0), (3i+1, 1), (3i, 1)) for i in 1:32])
multi2 = Multi([Pgon((3i + 0.5, 0.25), (3i + 1.5, 0.25), (3i+1.5, 1.25), (3i + 0.5, 1.25)) for i in 1:32])
grid = CartesianGrid(100, 100)
mesh = discretize(Sphere((0, 0, 0), 1))
ray = Ray((-1, -1, -1), (0, 0, 1))
tri = Triangle((0, 0, 0), (1, 0, 0), (0, 1, 0))
tet = Tetrahedron((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
box1 = Box((0.0, 0.0), (1.0, 1.0))
box2 = Box((0.5, 0.5), (1.5, 1.5))
box3 = Box((2.0, 2.0), (3.0, 3.0))
poly = Pgon((0, 0), (1, 0), (1, 1), (0.5, 2), (0, 1))
search1 = KNearestSearch(grid, 20)
search2 = BallSearch(grid, MetricBall(30))
search3 = KBallSearch(grid, 20, MetricBall(30))

# initialize benchmark suite
const SUITE = BenchmarkGroup()

# ---------
# CLIPPING
# ---------

SUITE["clipping"] = BenchmarkGroup()

SUITE["clipping"]["SutherlandHodgman"] = @benchmarkable clip($poly1, $poly2, SutherlandHodgmanClipping())
SUITE["clipping"]["GreinerHormann"] = @benchmarkable clip($poly1, $poly2, GreinerHormannClipping())

SUITE["clipping"]["GreinerHormannPruning"] = let
  rectangle(x, y) = Quadrangle((x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1))
  strip(dx, dy) = Multi([rectangle(3.0i + dx, dy) for i in 1:128])

  subject = rectangle(0.0, 0.0)
  disjoint = rectangle(2.0, 0.0)
  overlapping = rectangle(0.5, 0.25)
  multisubject = strip(0.0, 0.0)
  multidisjoint = strip(0.0, 2.0)
  multiinterleaved = strip(1.5, 0.0)
  multioverlapping = strip(0.5, 0.25)

  group = BenchmarkGroup()
  group["disjoint-rectangles"] = @benchmarkable clip($subject, $disjoint, GreinerHormannClipping())
  group["overlapping-rectangles"] = @benchmarkable clip($subject, $overlapping, GreinerHormannClipping())
  group["multi-disjoint-bounds"] = @benchmarkable clip($multisubject, $multidisjoint, GreinerHormannClipping())
  group["multi-interleaved"] = @benchmarkable clip($multisubject, $multiinterleaved, GreinerHormannClipping())
  group["multi-sparse-intersection"] =
    @benchmarkable clip($multisubject, $multioverlapping, GreinerHormannClipping())
  group["multi-sparse-union"] = @benchmarkable clip($multisubject, $multioverlapping, GreinerHormannClipping(:∪))
  group["multi-sparse-difference"] = @benchmarkable clip($multisubject, $multioverlapping, GreinerHormannClipping(:-))
  group
end

# ---------------
# DISCRETIZATION
# ---------------

SUITE["discretization"] = BenchmarkGroup()

SUITE["discretization"]["simplexify"] = @benchmarkable simplexify($mesh)

# ---------
# TOPOLOGY
# ---------

SUITE["topology"] = BenchmarkGroup()

SUITE["topology"]["half-edge"] = @benchmarkable convert(HalfEdgeTopology, topology($mesh))

# ----------------
# NEIGHBOR SEARCH
# ----------------

SUITE["neighborsearch"] = BenchmarkGroup()

SUITE["neighborsearch"]["knn"] = @benchmarkable search($point, $search1)
SUITE["neighborsearch"]["ball"] = @benchmarkable search($point, $search2)
SUITE["neighborsearch"]["knnball"] = @benchmarkable search($point, $search3)

# --------
# WINDING
# --------

SUITE["winding"] = BenchmarkGroup()

SUITE["winding"]["mesh"] = @benchmarkable winding($points, $mesh)

# -------
# SIDEOF
# -------

SUITE["sideof"] = BenchmarkGroup()

SUITE["sideof"]["ring"]["small"] = @benchmarkable sideof($point, $ring1)
SUITE["sideof"]["ring"]["large"] = @benchmarkable sideof($point, $ring2)

# -----------
# INTERSECTS
# -----------

SUITE["intersects"] = BenchmarkGroup()

SUITE["intersects"]["segment-segment"] = @benchmarkable intersects($seg1, $seg2)
SUITE["intersects"]["box-box"]["overlapping"] = @benchmarkable intersects($box1, $box2)
SUITE["intersects"]["box-box"]["disjoint"] = @benchmarkable intersects($box1, $box3)
SUITE["intersects"]["triangle-tetrahedron"] = @benchmarkable intersects($tri, $tet)

# -------------
# INTERSECTION
# -------------

SUITE["intersection"] = BenchmarkGroup()

SUITE["intersection"]["ray-triangle"] = @benchmarkable intersection($ray, $tri)

SUITE["intersection"]["multi-polygon"] = @benchmarkable intersection($multi1, $poly3)
SUITE["intersection"]["multi-multi"] = @benchmarkable intersection($multi1, $multi2)

# ---------
# DISTANCE
# ---------

SUITE["distance"] = BenchmarkGroup()

SUITE["distance"]["segment-segment"] = @benchmarkable EuclideanDistance()($seg1, $seg2)

# -------------
# DIFFERENTIATION
# -------------

SUITE["differentiation"] = BenchmarkGroup()

SUITE["differentiation"]["ray"] = @benchmarkable jacobian($ray, (0.2,))
SUITE["differentiation"]["triangle"] = @benchmarkable jacobian($tri, (0.2, 0.3))
SUITE["differentiation"]["tetrahedron"] = @benchmarkable jacobian($tet, (0.2, 0.3, 0.4))

# -------------
# INTEGRATION
# -------------

SUITE["integration"] = BenchmarkGroup()

SUITE["integration"]["ray"] = @benchmarkable integral($ray) do p
  r = ustrip(norm(to(p)))
  exp(-r^2) * u"A"
end
SUITE["integration"]["triangle"] = @benchmarkable integral(p -> 1, $tri)
SUITE["integration"]["tetrahedron"] = @benchmarkable integral(p -> 1, $tet)

# ---------
# CENTROID
# ---------

SUITE["centroid"] = BenchmarkGroup()

SUITE["centroid"]["pgon"] = @benchmarkable centroid($poly)
