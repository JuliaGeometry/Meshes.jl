# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    intersectparameters(a, b, c, d)

Compute the parameters `λ₁` and `λ₂` of the lines 
`a + λ₁ ⋅ v⃗₁`, with `v⃗₁ = b - a` and
`c + λ₂ ⋅ v⃗₂`, with `v⃗₂ = d - c` spanned by the input
points `a`, `b` resp. `c`, `d` such that to yield line
points with minimal distance or the intersection point
(if lines intersect).

Furthermore, the ranks `r` of the matrix of the linear
system `A ⋅ λ⃗ = y⃗`, with `A = [v⃗₁ -v⃗₂], y⃗ = c - a`
and the rank `rₐ` of the augmented matrix `[A y⃗]` are
calculated in order to identify the intersection type:

- Intersection: r == rₐ == 2
- Collinear: r == rₐ == 1
- No intersection: r ≠ rₐ
  - No intersection and parallel:  r == 1, rₐ == 2
  - No intersection, skew lines: r == 2, rₐ == 3
"""
function intersectparameters(a::Point, b::Point, c::Point, d::Point)
  # augmented linear system
  A = ustrip.([(b - a) (c - d) (c - a)])

  # normalize by maximum absolute coordinate
  A = A / maximum(abs, A)

  # numerical tolerance
  T = eltype(A)
  τ = atol(T)

  # check if a vector is non zero
  isnonzero(v) = !isapprox(v, zero(v), atol=τ)

  # calculate ranks by checking the zero rows of
  # the factor R in the QR matrix factorization
  _, R = qr(A)
  r = sum(isnonzero, eachrow(R[:, SVector(1, 2)]))
  rₐ = sum(isnonzero, eachrow(R))

  # calculate parameters of intersection
  if r ≥ 2
    λ = A[:, SVector(1, 2)] \ A[:, 3]
    λ₁, λ₂ = λ[1], λ[2]
  else # parallel or collinear
    λ₁, λ₂ = zero(T), zero(T)
  end

  λ₁, λ₂, r, rₐ
end

"""
    geoatol(g)

Absolute tolerance for lengths on the ellipsoid of geometry `g`,
i.e. the tolerance [`atol`](@ref) scaled by the major semi-axis.
"""
function geoatol(g)
  T = numtype(lentype(g))
  🌎 = ellipsoid(datum(crs(g)))
  T(atol(T) * ustrip(majoraxis(🌎)))
end

"""
    alongacross(a, b, p)

Compute the length walked along the geodesic from `a` towards `b`
to the point closest to `p`, and the distance from `p` to the geodesic,
positive when `p` is on the right. Both are exact when `p` is on the
geodesic. Otherwise, they are approximate and the distance is too large,
which is enough to tell if `p` is on the geodesic.
"""
function alongacross(a::Point{🌐}, b::Point{🌐}, p::Point{🌐})
  T = numtype(lentype(a))
  crs = manifoldcrs(a)
  a′, b′, p′ = map(q -> convert(crs, coords(q)), (a, b, p))
  θ = geodesicbwd(a′, p′) - geodesicbwd(a′, b′)
  s = T(ustrip(geodesicdistance(a′, p′)))
  sθ, cθ = sincosd(T(ustrip(θ)))
  s * cθ, s * sθ
end

"""
    onsegment(a, b, l, p, τ)

Compute the length walked along the geodesic segment `ab` of length `l`
to the point closest to `p`, and tell if `p` lies on the segment up to
the tolerance `τ`, as in `p ∈ Segment(a, b)`.
"""
function onsegment(a::Point{🌐}, b::Point{🌐}, l, p::Point{🌐}, τ)
  λ, h = alongacross(a, b, p)
  λ, abs(h) ≤ τ && -τ ≤ λ ≤ l + τ
end

"""
    geodesicparameters(a, b, c, d)

Compute the signed lengths `λ₁` and `λ₂` walked along the geodesics from
`a` towards `b` and from `c` towards `d` to their intersection on
the ellipsoid. If the segments `ab` and `cd` intersect, then that
intersection is returned. Otherwise, the intersection closest to
the midpoints of the segments is returned.

## References

* Karney, C. F. F. 2024. [Geodesic intersections](https://doi.org/10.1061/JSUED2.SUENG-1483)
"""
function geodesicparameters(a::Point{🌐}, b::Point{🌐}, c::Point{🌐}, d::Point{🌐})
  # geodesics in a common latitude-longitude CRS
  crs = manifoldcrs(a)
  a′, b′, c′, d′ = map(p -> convert(crs, coords(p)), (a, b, c, d))
  T = numtype(lentype(a))
  l₁ = T(ustrip(geodesicdistance(a′, b′)))
  l₂ = T(ustrip(geodesicdistance(c′, d′)))
  X = (a′, T(ustrip(geodesicbwd(a′, b′))))
  Y = (c′, T(ustrip(geodesicbwd(c′, d′))))
  𝐩 = _geoparams(ellipsoid(datum(crs)), T)

  # closest intersection to the midpoints
  p₀ = (l₁ / 2, l₂ / 2, 0)
  p = _geofixsegment(l₁, l₂, _geoclosest(𝐩, X, Y, p₀))

  # a closer intersection outside of the segments can
  # hide another one inside, so try from the corners
  if !_geoinside(l₁, l₂, p) && _geol1(p₀) ≥ _geol1(p₀, p)
    for i in 0:1, j in 0:1
      t = (i * l₁, j * l₂, 0)
      if _geol1(p, t) ≥ 2𝐩.t₁
        pₜ = _geofixcoincident(t, _geobasic(𝐩, X, Y, t))
        _geoinside(l₁, l₂, pₜ) && return pₜ[1], pₜ[2]
      end
    end
  end

  p[1], p[2]
end

# constants of the intersection algorithm in the
# length unit of the semi-axes of the ellipsoid
function _geoparams(🌎, ::Type{T}) where {T}
  a = T(ustrip(majoraxis(🌎)))
  b = T(ustrip(minoraxis(🌎)))
  e = T(eccentricity(🌎))
  # radius of the sphere with the area of the ellipsoid
  R = iszero(e) ? a : sqrt(a^2 / 2 + b^2 / 2 * atanh(e) / e)
  d = T(π) * R
  ε = 3eps(T)
  # tolerance and starting points of the iterations, where d₁ replaces
  # the distance from the pole to its semi-conjugate point used in
  # GeographicLib, which is within 0.5% of it on all ellipsoids in CoordRefSystems.jl
  (; R, ε, tol=d * eps(T)^(3 // 4), δ=d * eps(T)^(1 // 5), t₁=T(π) * b, d₁=d / 2, ℓ=R / 4)
end

# position along the geodesic X after walking the length s, the
# azimuth of the geodesic there, and a point further along the way
function _geoposition(𝐩, (c, ϕ), s)
  p = geodesicfwd(c, ϕ, s)
  q = geodesicfwd(c, ϕ, s + 𝐩.ℓ)
  p, ustrip(geodesicbwd(p, q)), q
end

# step to the intersection from the points at lengths x and y along the
# geodesics X and Y, solving the triangle that these points and the
# intersection form on the sphere of radius R
function _geostep(𝐩, X, Y, (x, y, _))
  pₓ, ϕₓ, _ = _geoposition(𝐩, X, x)
  pᵧ, ϕᵧ, qᵧ = _geoposition(𝐩, Y, y)
  z = oftype(x, ustrip(geodesicdistance(pₓ, pᵧ)))

  # the points are already at the intersection, where both azimuths
  # are taken at pₓ, because near a pole the azimuths at pₓ and pᵧ
  # are measured from meridians that can be far apart
  if z ≤ 𝐩.ε * 𝐩.R
    ω = _angdiff(oftype(ϕₓ, ustrip(geodesicbwd(pₓ, qᵧ))), ϕₓ)
    s, c = sincosd(ω)
    k = abs(s) ≤ 𝐩.ε ? (c > 0 ? 1 : -1) : 0
    return (zero(z), zero(z), k)
  end

  # angle between each geodesic and the geodesic from pₓ to pᵧ
  ωₓ = _angdiff(ϕₓ, ustrip(geodesicbwd(pₓ, pᵧ)))
  ωᵧ = _angdiff(ϕᵧ, ustrip(geodesicbwd(pᵧ, pₓ)) + 180)
  σ = copysign(one(z), _angdiff(ωₓ, ωᵧ))
  sₓ, cₓ = sincosd(σ * ωₓ)
  sᵧ, cᵧ = sincosd(σ * ωᵧ)
  sz, cz = sincos(z / 𝐩.R)

  if abs(sₓ) ≤ 𝐩.ε && abs(sᵧ) ≤ 𝐩.ε
    # geodesics on top of each other, move to the midpoint
    (cₓ * z / 2, -cᵧ * z / 2, cₓ * cᵧ > 0 ? 1 : -1)
  else
    (𝐩.R * atan(sᵧ * sz, sᵧ * cₓ * cz - cᵧ * sₓ), 𝐩.R * atan(sₓ * sz, -sₓ * cᵧ * cz + cₓ * sᵧ), 0)
  end
end

# intersection reached from the starting point p₀, where the third
# entry tells if the geodesics lie on top of each other in the same
# direction (1) or in opposite directions (-1) at the intersection
function _geobasic(𝐩, X, Y, p₀)
  p = p₀
  for _ in 1:100
    δ = _geostep(𝐩, X, Y, p)
    p = (p[1] + δ[1], p[2] + δ[2], iszero(δ[3]) ? p[3] : δ[3])
    (p[3] ≠ 0 || !(_geol1(δ) > 𝐩.tol)) && break
  end
  p
end

# intersection closest to p₀, from p₀ and four starting points around it
function _geoclosest(𝐩, X, Y, p₀)
  offsets = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))
  start(n) = (p₀[1] + offsets[n][1] * 𝐩.d₁, p₀[2] + offsets[n][2] * 𝐩.d₁, 0)
  skip = falses(length(offsets))
  p = (oftype(p₀[1], NaN), oftype(p₀[2], NaN), 0)
  for n in eachindex(offsets)
    skip[n] && continue
    pₙ = _geofixcoincident(p₀, _geobasic(𝐩, X, Y, start(n)))
    _geol1(p, pₙ) ≤ 𝐩.δ && continue
    _geol1(pₙ, p₀) < 𝐩.t₁ && return pₙ
    (n == 1 || _geol1(pₙ, p₀) < _geol1(p, p₀)) && (p = pₙ)
    for m in (n + 1):length(offsets)
      skip[m] = skip[m] || _geol1(pₙ, start(m)) < 2𝐩.t₁ - 𝐩.d₁ - 𝐩.δ
    end
  end
  p
end

# move an intersection on geodesics that lie on top of each other to
# the point of the common stretch at equal distances from p₀ in x and y
function _geofixcoincident(p₀, p)
  k = p[3]
  iszero(k) && return p
  s = ((p₀[1] + k * p₀[2]) - (p[1] + k * p[2])) / 2
  (p[1] + s, p[2] + k * s, k)
end

# move an intersection on geodesics that lie on top of each other
# inside the segments of lengths l₁ and l₂ when the common stretch
# crosses them, otherwise into the smallest gap between them
function _geofixsegment(l₁, l₂, p)
  x, y, k = p
  iszero(k) && return p
  yₐ, sₐ = y - k * x, -x
  yᵦ, sᵦ = y - k * (x - l₁), l₁ - x
  xₐ, tₐ = x - k * y, -k * y
  xᵦ, tᵦ = x - k * (y - l₂), k * (l₂ - y)
  gₐ, gᵦ = 0 ≤ yₐ ≤ l₂, 0 ≤ yᵦ ≤ l₂
  hₐ, hᵦ = 0 ≤ xₐ ≤ l₁, 0 ≤ xᵦ ≤ l₁
  s = if gₐ && gᵦ
    (sₐ + sᵦ) / 2
  elseif hₐ && hᵦ
    (tₐ + tᵦ) / 2
  elseif gₐ && hₐ
    (sₐ + tₐ) / 2
  elseif gₐ && hᵦ
    (sₐ + tᵦ) / 2
  elseif gᵦ && hₐ
    (sᵦ + tₐ) / 2
  elseif gᵦ && hᵦ
    (sᵦ + tᵦ) / 2
  elseif k > 0
    abs((x - y) + l₂) < abs((x - y) - l₁) ? (l₂ - (x + y)) / 2 : (l₁ - (x + y)) / 2
  else
    abs(x + y) < abs((x + y) - (l₁ + l₂)) ? -(x - y) / 2 : ((l₁ - l₂) - (x - y)) / 2
  end
  (x + s, y + k * s, k)
end

_geoinside(l₁, l₂, (x, y, _)) = 0 ≤ x ≤ l₁ && 0 ≤ y ≤ l₂

_geol1((x, y, _)) = abs(x) + abs(y)

_geol1(p, q) = abs(p[1] - q[1]) + abs(p[2] - q[2])

# difference ϕ₂ - ϕ₁ of azimuths in degrees, reduced to [-180, 180]
_angdiff(ϕ₁, ϕ₂) = rem(ϕ₂ - ϕ₁, oftype(ϕ₂, 360), RoundNearest)

"""
    pairwiseintersect(segments; [digits])

Compute pairwise intersections between n `segments`
with `digits` precision in O(n⋅log(n+k)) time
where k is the number of intersections, using
a sweep line algorithm. Similar to an optimal
Bentley-Ottmann algorithm in sparse systems,
and closer to O(n²) in dense systems.

Return intersection points and corresponding indices
of segments involved in the intersection.

By default, set `digits` based on the absolute
tolerance of the length type of the segments.

## Examples

```julia
points, seginds = pairwiseintersect(segments)
points[i] # i-th intersection point
seginds[i] # corresponding segments
```

## References

* Bentley & Ottmann 1979. [Algorithms for reporting and counting
  geometric intersections](https://ieeexplore.ieee.org/document/1675432)
"""
function pairwiseintersect(segments; digits=_digits(segments))
  # orient segments and round coordinates
  segs = map(segments) do s
    a, b = coordround.(extrema(s), digits=digits)
    a > b ? Segment(b, a) : Segment(a, b)
  end

  # extract first (or "x") coordinate from
  # first and last vertices of segments
  x(p) = flat(coords(p)).x
  xₛ = [x(first(vertices(s))) for s in segs]
  xₑ = [x(last(vertices(s))) for s in segs]

  # sort segments based on first coordinates
  inds = sortperm(xₛ)
  segs = segs[inds]
  xₛ = xₛ[inds]
  xₑ = xₑ[inds]

  # sweepline algorithm
  n = length(segs)
  P = eltype(vertices(first(segs)))
  D = Dict{P,Vector{Int}}()
  for i in 1:n
    for j in (i + 1):n
      # break if segments don't overlap w.r.t. first coordinate
      xₛ[i] ≤ xₛ[j] ≤ xₑ[i] || break

      # perform more expensive intersection algorithm
      intersection(segs[i], segs[j]) do I
        if type(I) == Crossing || type(I) == EdgeTouching
          p = coordround(get(I); digits)
          if haskey(D, p)
            append!(D[p], (inds[i], inds[j]))
          else
            D[p] = [inds[i], inds[j]]
          end
        end
      end
    end
  end

  # remove duplicate indices
  for p in keys(D)
    unique!(D[p])
  end

  collect(keys(D)), collect(values(D))
end

# compute the number of significant digits based on the segment type
# this is used to determine the precision of the points
function _digits(segments)
  s = first(segments)
  ℒ = lentype(s)
  τ = ustrip(eps(ℒ))
  round(Int, 0.8 * (-log10(τ))) # 0.8 is a heuristic to avoid numerical issues
end

"""
    lonintersects(minlon₁, maxlon₁, minlon₂, maxlon₂)

Check if two longitude intervals intersect, taking into account the antimeridian,
and return the intersecting longitude intervals.
"""
function lonintersects(minlon₁::T, maxlon₁::T, minlon₂::T, maxlon₂::T) where {T}
  # -180° and 180° represent the same meridian
  πdeg = T(180u"°")

  # convert range to one or two non-decreasing ranges,
  # depending on whether it crosses the antimeridian
  ranges₁ = minlon₁ ≤ maxlon₁ ? ((minlon₁, maxlon₁),) : ((-πdeg, maxlon₁), (minlon₁, πdeg))
  ranges₂ = minlon₂ ≤ maxlon₂ ? ((minlon₂, maxlon₂),) : ((-πdeg, maxlon₂), (minlon₂, πdeg))

  # compute the intersection of the two sets of ranges
  ranges = Tuple{T,T}[]
  for (a₁, b₁) in ranges₁, (a₂, b₂) in ranges₂
    a, b = max(a₁, a₂), min(b₁, b₂)
    a ≤ b && push!(ranges, (a, b))
  end

  # check if the intersection contains the antimeridian
  _hasπdeg(ranges) = any(lon -> lon[1] == -πdeg || lon[2] == πdeg, ranges)
  if _hasπdeg(ranges₁) && _hasπdeg(ranges₂) && !_hasπdeg(ranges)
    push!(ranges, (πdeg, πdeg))
  end

  # ranges meeting at the antimeridian form a single wrapped interval
  if length(ranges) ≥ 2 && first(ranges)[1] == -πdeg && last(ranges)[2] == πdeg
    a, b = last(ranges)[1], first(ranges)[2]
    return a == πdeg && b == -πdeg ? [(πdeg, πdeg)] : [(a, b)]
  end

  ranges
end
