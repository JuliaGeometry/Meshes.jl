# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    intersects(geometry₁, geometry₂)

Tells whether or not `geometry₁` and `geometry₂` intersect.
"""
function intersects end

intersects(g) = Base.Fix2(intersects, g)

intersects(p₁::Point, p₂::Point) = p₁ == p₂

intersects(s₁::Segment, s₂::Segment) = isapproxzero(EuclideanDistance()(s₁, s₂))

intersects(s₁::Segment{🌐}, s₂::Segment{🌐}) = someintersection(s₁, s₂)

function intersects(b₁::Box{<:𝔼}, b₂::Box{<:𝔼})
  min₁, max₁ = to.(extrema(b₁))
  min₂, max₂ = to.(extrema(b₂))

  δ = min.(promote(max₁, max₂)...) - max.(promote(min₁, min₂)...)
  δ̄ = abs.(δ)
  τ = atol(eltype(δ))

  all(>(τ), δ) || all(<(τ), δ̄) || (any(<(τ), δ̄) && δ == δ̄)
end

function intersects(b₁::Box{🌐}, b₂::Box{🌐})
  # corners in a common latitude–longitude CRS
  crs = manifoldcrs(b₁)
  min₁, max₁ = coords.(extrema(b₁ |> Proj(crs)))
  min₂, max₂ = coords.(extrema(b₂ |> Proj(crs)))

  # reject disjoint latitude intervals
  latₛ = max(min₁.lat, min₂.lat)
  latₑ = min(max₁.lat, max₂.lat)
  latₛ > latₑ && return false

  # check longitude overlap
  !isempty(lonintersects(min₁.lon, max₁.lon, min₂.lon, max₂.lon))
end

intersects(r::Ray, b::Box) = someintersection(r, b)

intersects(b::Box, r::Ray) = intersects(r, b)

intersects(l::Line, b::Box) = someintersection(l, b)

intersects(b::Box, l::Line) = intersects(l, b)

intersects(r::Ray, t::Triangle) = someintersection(r, t)

intersects(t::Triangle, r::Ray) = intersects(r, t)

function intersects(r::Ray, s::Sphere)
  u = center(s) - r(0)
  h = norm(u)
  radius(s) > h && return true
  v = r(1) - r(0)
  abs(∠(u, v)) < asin(radius(s) / h)
end

intersects(s::Sphere, r::Ray) = intersects(r, s)

intersects(r::Ray, b::Ball) = intersects(r, boundary(b))

intersects(b::Ball, r::Ray) = intersects(r, b)

intersects(p::Point, g::Geometry) = p ∈ g

intersects(g::Geometry, p::Point) = intersects(p, g)

intersects(c::Chain, s::Segment) = intersects(segments(c), [s])

intersects(s::Segment, c::Chain) = intersects(c, s)

intersects(c₁::Chain, c₂::Chain) = intersects(segments(c₁), segments(c₂))

intersects(c::Chain, g::Geometry) = any(∈(g), eachvertex(c)) || intersects(c, boundary(g))

intersects(g::Geometry, c::Chain) = intersects(c, g)

function intersects(g₁::Geometry, g₂::Geometry)
  # must have intersection of bounding boxes
  intersects(boundingbox(g₁), boundingbox(g₂)) || return false

  # handle non-convex geometries
  if !isconvex(g₁)
    d₁ = simplexify(g₁)
    return intersects(d₁, g₂)
  elseif !isconvex(g₂)
    d₂ = simplexify(g₂)
    return intersects(g₁, d₂)
  end

  gjkintersects(g₁, g₂)
end

intersects(m::Multi, g::Geometry) = intersects(parent(m), [g])

intersects(g::Geometry, m::Multi) = intersects(m, g)

intersects(m₁::Multi, m₂::Multi) = intersects(parent(m₁), parent(m₂))

intersects(d::Domain, g::Geometry) = intersects(d, [g])

intersects(g::Geometry, d::Domain) = intersects(d, g)

# fallback with iterators of geometries
function intersects(geoms₁, geoms₂)
  for g₁ in geoms₁, g₂ in geoms₂
    intersects(g₁, g₂) && return true
  end
  false
end

# -------------------------
# SOLVE METHOD AMBIGUITIES
# -------------------------

intersects(p::Point, c::Chain) = p ∈ c

intersects(c::Chain, p::Point) = intersects(p, c)

intersects(p::Point, m::Multi) = p ∈ m

intersects(m::Multi, p::Point) = intersects(p, m)

intersects(c::Chain, m::Multi) = intersects(segments(c), parent(m))

intersects(m::Multi, c::Chain) = intersects(c, m)

# ------------------
#  HELPER FUNCTIONS
# ------------------

"""
    gjkintersects(g₁::Geometry, g₂::Geometry)

Run the GJK algorithm for two convex geometries.
"""
function gjkintersects(g₁::Geometry, g₂::Geometry)
  Dim = embeddim(g₁)
  ℒ = lentype(g₁)

  # prepare geometries for GJK
  pg₁, pg₂ = gjkprepare(g₁), gjkprepare(g₂)

  # initial direction
  d = Vec(ntuple(i -> isone(i) ? oneunit(ℒ) : zero(ℒ), Dim))

  # origin of coordinate system
  O = Point(ntuple(i -> zero(ℒ), Dim))

  # first point in Minkowski difference
  P = minkowskipoint(pg₁, pg₂, d)

  # initialize simplex vertices
  points = [P]

  # move towards the origin
  d = O - P
  while true
    P = minkowskipoint(pg₁, pg₂, d)
    if isnegative((P - O) ⋅ d)
      return false
    end
    push!(points, P)

    d = gjk!(O, points)
    isnothing(d) && return true
  end
end

# fallback to points on the boundary
gjkprepare(g::Geometry) = centroid(g), boundarypoints(g)

# ball has efficient support function
gjkprepare(b::Ball) = b

# support point in Minkowski difference
function minkowskipoint(pg₁, pg₂, d)
  v = _supportfun(pg₁, d) - _supportfun(pg₂, -d)
  withcrs(_targetgeom(pg₁), v)
end

# support function for prepared geometries
_supportfun(pg::Geometry, d) = supportfun(pg, d)
_supportfun((c, p), d) = argmax(pᵢ -> (pᵢ - c) ⋅ d, p)

# target geometry to extract CRS
_targetgeom(pg::Geometry) = pg
_targetgeom((c, p)) = c

"""
    gjk!(O::Point{Dim}, points) where {Dim}

Perform one iteration of the GJK algorithm.

It returns `nothing` if the `Dim`-simplex represented by `points`
contains the origin point `O`. Otherwise, it returns a vector with
the direction for searching the next point.

If the simplex is complete, it removes one point from the set to
make room for the next point. A complete simplex must have `Dim + 1` points.

See also [`intersects`](@ref).
"""
gjk!(O::Point, points) = _gjk!(Val(embeddim(O)), O, points)

function _gjk!(::Val{2}, O, points)
  # line segment case
  if length(points) == 2
    B, A = points
    AB = B - A
    AO = O - A
    d = perphint(AB, AO)
  else
    # triangle simplex case
    C, B, A = points
    AB = B - A
    AC = C - A
    AO = O - A
    ABᵀ = -perphint(AB, AC)
    ACᵀ = -perphint(AC, AB)
    if ispositive(ABᵀ ⋅ AO)
      popat!(points, 1) # pop C
      d = ABᵀ
    elseif ispositive(ACᵀ ⋅ AO)
      popat!(points, 2) # pop B
      d = ACᵀ
    else
      d = nothing
    end
  end
  d
end

function _gjk!(::Val{3}, O, points)
  # line segment case
  if length(points) == 2
    B, A = points
    AB = B - A
    AO = O - A
    d = perphint(AB, AO)
  elseif length(points) == 3
    # triangle case
    C, B, A = points
    AB = B - A
    AC = C - A
    AO = O - A
    ABCᵀ = ucross(AB, AC)
    if isnegative(ABCᵀ ⋅ AO)
      points[1], points[2] = points[2], points[1]
      ABCᵀ = -ABCᵀ
    end
    d = ABCᵀ
  else
    # tetrahedron simplex case
    #      A
    #    / | \
    #   /  D  \
    #  / /   \ \
    # C ------- B
    # Simplex faces (with normal vectors pointing away from the centroid):
    # ABC, ADB, BDC, ACD
    # (AXY = AX × AY)
    # ACB normal vector points to vertex D
    # ABC normal vector points in the opposite direction
    D, C, B, A = points
    AB = B - A
    AC = C - A
    AD = D - A
    AO = O - A
    ABCᵀ = ucross(AB, AC)
    ADBᵀ = ucross(AD, AB)
    ACDᵀ = ucross(AC, AD)
    if ispositive(ABCᵀ ⋅ AO)
      popat!(points, 1) # pop D
      d = ABCᵀ
    elseif ispositive(ADBᵀ ⋅ AO)
      popat!(points, 2) # pop C
      points[1], points[2] = points[2], points[1]
      d = ADBᵀ
    elseif ispositive(ACDᵀ ⋅ AO)
      popat!(points, 3) # pop B
      d = ACDᵀ
    else
      d = nothing
    end
  end
  d
end

# find a vector perpendicular to `v` using vector `d` as some direction hint
# expect that `perphint(v, d) ⋅ d ≥ 0` or, in other words, that the angle
# between the result vector and `d` is less or equal than 90º
function perphint(v::Vec{2,ℒ}, d::Vec{2,ℒ}) where {ℒ}
  a = Vec(v[1], v[2], zero(ℒ))
  b = Vec(d[1], d[2], zero(ℒ))
  r = ucross(a, b, a)
  Vec(r[1], r[2])
end

perphint(v::Vec{3,ℒ}, d::Vec{3,ℒ}) where {ℒ} = ucross(v, d, v)

# type-stable check for when there is some intersection
someintersection(g₁::Geometry, g₂::Geometry) = type(intersection(g₁, g₂)) !== NotIntersecting
