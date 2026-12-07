# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    boundingbox(object)

Axis-aligned bounding box of `object`.
"""
function boundingbox end

# ----------
# FALLBACKS
# ----------

boundingbox(p::Polytope) = _pboxes(eachvertex(p))

boundingbox(p::Primitive) = boundingbox(boundary(p))

boundingbox(m::Multi) = _bboxes(boundingbox(g) for g in parent(m))

boundingbox(geoms) = _bboxes(boundingbox(g) for g in geoms)

# ----------------
# SPECIALIZATIONS
# ----------------

boundingbox(p::Point) = Box(p, p)

boundingbox(b::Box) = b

function boundingbox(r::Ray)
  lower(o, v) = isnegative(v) ? typemin(o) : o
  upper(o, v) = ispositive(v) ? typemax(o) : o
  o = to(r(0))
  v = r(1) - r(0)
  lo = lower.(o, v)
  up = upper.(o, v)
  Box(withcrs(r, lo), withcrs(r, up))
end

function boundingbox(l::Line)
  lower(o, v) = iszero(v) ? o : typemin(o)
  upper(o, v) = iszero(v) ? o : typemax(o)
  o = to(l(0))
  v = l(1) - l(0)
  lo = lower.(o, v)
  hi = upper.(o, v)
  Box(withcrs(l, lo), withcrs(l, hi))
end

function boundingbox(p::Plane)
  lower(o, u, v) = iszero(u) && iszero(v) ? o : typemin(o)
  upper(o, u, v) = iszero(u) && iszero(v) ? o : typemax(o)
  o = to(p(0, 0))
  u = p(1, 0) - p(0, 0)
  v = p(0, 1) - p(0, 0)
  lo = lower.(o, u, v)
  hi = upper.(o, u, v)
  Box(withcrs(p, lo), withcrs(p, hi))
end

function boundingbox(s::Sphere)
  o = center(s)
  r = radius(s)
  d = embeddim(s)
  r⃗ = Vec(ntuple(i -> r, d))
  Box(o - r⃗, o + r⃗)
end

function boundingbox(c::Circle)
  o = center(c)
  u = c(0) - o
  v = c(1 // 4) - o
  r⃗ = hypot.(u, v)
  Box(o - r⃗, o + r⃗)
end

function boundingbox(e::Ellipsoid)
  o = center(e)
  R = rotation(e)
  r = radii(e)
  r⃗ = Vec(ntuple(i -> √((R[i, 1] * r[1])^2 + (R[i, 2] * r[2])^2 + (R[i, 3] * r[3])^2), 3))
  Box(o - r⃗, o + r⃗)
end

function boundingbox(c::CylinderSurface)
  us = (0, 1 // 4, 1 // 2, 3 // 4)
  vs = (0, 1 // 2, 1)
  ps = [c(u, v) for (u, v) in Iterators.product(us, vs)]
  boundingbox(ps)
end

function boundingbox(c::ConeSurface)
  us = (0, 1 // 4, 1 // 2, 3 // 4)
  vs = (0,)
  ps = [c(u, v) for (u, v) in Iterators.product(us, vs)]
  boundingbox([ps; apex(c)])
end

boundingbox(f::FrustumSurface) = boundingbox((bottom(f), top(f)))

function boundingbox(p::Paraboloid)
  v = apex(p)
  r = radius(p)
  f = focallength(p)
  Box(v + Vec(-r, -r, zero(r)), v + Vec(r, r, r^2 / (4f)))
end

boundingbox(t::Torus) = _pboxes(vertices(discretize(t)))

boundingbox(g::OrthoRegularGrid) = Box(extrema(g)...)

boundingbox(g::OrthoRectilinearGrid) = Box(extrema(g)...)

boundingbox(g::TransformedGrid{<:Any,<:Any,<:OrthoRegularGrid}) = boundingbox(parent(g)) |> transform(g) |> boundingbox

boundingbox(g::TransformedGrid{<:Any,<:Any,<:OrthoRectilinearGrid}) =
  boundingbox(parent(g)) |> transform(g) |> boundingbox

boundingbox(m::Mesh) = _pboxes(eachvertex(m))

# ----------------
# IMPLEMENTATIONS
# ----------------

_bboxes(boxes) = _pboxes(point for box in boxes for point in extrema(box))

_pboxes(points) = _pboxes(manifold(first(points)), points)

function _pboxes(::Type{𝔼{1}}, points)
  p = first(points)
  ℒ = lentype(p)
  xmin = typemax(ℒ)
  xmax = typemin(ℒ)
  for p in points
    c = convert(Cartesian, coords(p))
    xmin = min(c.x, xmin)
    xmax = max(c.x, xmax)
  end
  Box(withcrs(p, (xmin,)), withcrs(p, (xmax,)))
end

function _pboxes(::Type{𝔼{2}}, points)
  p = first(points)
  ℒ = lentype(p)
  xmin, ymin = typemax(ℒ), typemax(ℒ)
  xmax, ymax = typemin(ℒ), typemin(ℒ)
  for p in points
    c = convert(Cartesian, coords(p))
    xmin = min(c.x, xmin)
    ymin = min(c.y, ymin)
    xmax = max(c.x, xmax)
    ymax = max(c.y, ymax)
  end
  Box(withcrs(p, (xmin, ymin)), withcrs(p, (xmax, ymax)))
end

function _pboxes(::Type{𝔼{3}}, points)
  p = first(points)
  ℒ = lentype(p)
  xmin, ymin, zmin = typemax(ℒ), typemax(ℒ), typemax(ℒ)
  xmax, ymax, zmax = typemin(ℒ), typemin(ℒ), typemin(ℒ)
  for p in points
    c = convert(Cartesian, coords(p))
    xmin = min(c.x, xmin)
    ymin = min(c.y, ymin)
    zmin = min(c.z, zmin)
    xmax = max(c.x, xmax)
    ymax = max(c.y, ymax)
    zmax = max(c.z, zmax)
  end
  Box(withcrs(p, (xmin, ymin, zmin)), withcrs(p, (xmax, ymax, zmax)))
end

function _pboxes(::Type{🌐}, points)
  p = first(points)
  T = numtype(lentype(p))
  lonmin, latmin = T(180) * u"°", T(90) * u"°"
  lonmax, latmax = T(-180) * u"°", T(-90) * u"°"
  for p in points
    c = convert(LatLon, coords(p))
    lonmin = min(c.lon, lonmin)
    latmin = min(c.lat, latmin)
    lonmax = max(c.lon, lonmax)
    latmax = max(c.lat, latmax)
  end
  Box(withcrs(p, (latmin, lonmin)), withcrs(p, (latmax, lonmax)))
end
