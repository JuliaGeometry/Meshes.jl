# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    IntersectionType

The different types of intersection that may occur between geometries.
Type `IntersectionType` in a Julia session to see the full list.
"""
@enum IntersectionType begin
  # crossing types
  Crossing
  CornerCrossing
  EdgeCrossing

  # touching types
  Touching
  CornerTouching
  EdgeTouching

  # overlapping types
  Overlapping
  PosOverlapping
  NegOverlapping

  # no much information
  NotIntersecting
  Intersecting
end

"""
    Intersection{G}

An intersection between geometries holding a geometry of type `G`.
"""
struct Intersection{GeometryType}
  type::IntersectionType
  geom::GeometryType
end

Intersection(type, geom) = Intersection{typeof(geom)}(type, geom)

"""
    type(intersection)

Return the type of intersection computed between geometries.
"""
type(I::Intersection) = I.type

"""
    get(intersection)

Return the underlying geometry stored in the intersection object.
"""
Base.get(I::Intersection) = I.geom

# helper macro for developers in case we decide to
# change the internal representation of Intersection
macro IT(type, geom, func)
  type = esc(type)
  geom = esc(geom)
  func = esc(func)
  :(Intersection($type, $geom) |> $func)
end

"""
    intersection([f], g₁, g₂)

Compute the intersection of two geometries or domains `g₁` and `g₂`
and apply function `f` to it. Default function is `identity`.

## Examples

```julia
intersection(g₁, g₂) do I
  if type(I) == CrossingLines
    # do something
  else
    # do nothing
  end
end
```

### Notes

When a custom function `f` is used that reduces the number of
return types, Julia is able to optimize the branches of the code
and generate specialized code. This is not the case when
`f === identity`.

Not every pair of geometry or domain types has a specialized
intersection method. For an unsupported pair, the argument-swapping
fallback can repeatedly reverse the arguments and eventually raise a
`StackOverflowError`. In particular, the intersection of a two-dimensional
`Box` and `Ball` is not implemented directly. For a `Ball`, sampling its
boundary and constructing a `PolyArea` provides a polygonal approximation
that can be intersected with polygons such as the cells of a Cartesian grid.
"""
intersection(f, g₁, g₂) = intersection(f, g₂, g₁)
intersection(g₁, g₂) = intersection(identity, g₁, g₂)

# ----------------
# IMPLEMENTATIONS
# ----------------

# order of geometries according to following convention:
# https://github.com/JuliaGeometry/Meshes.jl/issues/325
include("intersections/points.jl")
include("intersections/segments.jl")
include("intersections/rays.jl")
include("intersections/lines.jl")
include("intersections/chains.jl")
include("intersections/planes.jl")
include("intersections/boxes.jl")
include("intersections/balls.jl")
include("intersections/polygons.jl")
include("intersections/multis.jl")
include("intersections/domains.jl")

# -----------------
# HELPER FUNCTIONS
# -----------------

# Williams A, Barrus S, Morley R K, et al., 2005.
# (https://dl.acm.org/doi/abs/10.1145/1198555.1198748)
function _williamsintersect(f, linelike, box::Box)
  invdir = map(inv, linelike(1) - linelike(0))
  lo, up = map(to, extrema(box))
  orig = to(linelike(0))

  tmin, tmax = _williamsinit(linelike)

  # check for intersection with slabs along with each axis
  for i in 1:embeddim(linelike)
    imin = (lo[i] - orig[i]) * invdir[i]
    imax = (up[i] - orig[i]) * invdir[i]

    # swap variables if necessary
    iinv = invdir[i]
    iinv < zero(iinv) && ((imin, imax) = (imax, imin))

    # the line is on a face of the box, avoid NaN
    (isnan(imin) || isnan(imax)) && continue

    (tmin > imax || imin > tmax) && return @IT NotIntersecting nothing f

    tmin = max(tmin, imin)
    tmax = min(tmax, imax)
  end

  tmin ≈ tmax && return @IT Touching linelike(tmin) f

  return @IT Crossing Segment(linelike(tmin), linelike(tmax)) f
end

function _williamsinit(ray::Ray)
  T = numtype(lentype(ray))
  tmin = zero(T)
  tmax = typemax(T)
  tmin, tmax
end

function _williamsinit(line::Line)
  T = numtype(lentype(line))
  tmin = typemin(T)
  tmax = typemax(T)
  tmin, tmax
end
