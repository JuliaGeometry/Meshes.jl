# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

# The intersection type can be one of five types:
# 1. intersect at one inner point (Crossing -> Point)
# 2. intersect at one endpoint of one segment (EdgeTouching -> Point)
# 3. intersect at one endpoint of both segments (CornerTouching -> Point)
# 4. overlap of segments (Overlapping -> Segments)
# 5. do not overlap nor intersect (NotIntersecting -> Nothing)
function intersection(f, seg₁::Segment, seg₂::Segment)
  a, b = vertices(seg₁)
  c, d = vertices(seg₂)

  # handle degenerate segments
  if a == b && c == d
    if a ≈ c
      return @IT CornerTouching a f
    else
      return @IT NotIntersecting nothing f
    end
  elseif a == b
    if a ≈ c || a ≈ d
      return @IT CornerTouching a f
    elseif a ∈ seg₂
      return @IT EdgeTouching a f
    else
      return @IT NotIntersecting nothing f
    end
  elseif c == d
    if c ≈ a || c ≈ b
      return @IT CornerTouching c f
    elseif c ∈ seg₁
      return @IT EdgeTouching c f
    else
      return @IT NotIntersecting nothing f
    end
  end

  _segintersection(f, seg₁, seg₂)
end

function _segintersection(f, seg₁::Segment, seg₂::Segment)
  a, b = vertices(seg₁)
  c, d = vertices(seg₂)

  l₁ = ustrip(length(seg₁))
  l₂ = ustrip(length(seg₂))
  b₀ = a + 1 / l₁ * (b - a)
  d₀ = c + 1 / l₂ * (d - c)

  # arc length parameters λ₁ ∈ [0, l₁], λ₂ ∈ [0, l₂]: 
  λ₁, λ₂, r, rₐ = intersectparameters(a, b₀, c, d₀)

  if r ≠ rₐ # not in same plane or parallel
    return @IT NotIntersecting nothing f #CASE 5
  elseif r == rₐ == 1 # collinear
    # find parameters λc and λd for points c and d in seg₁
    # use dimension with largest vector component to avoid division by zero
    v = b₀ - a
    i = last(findmax(abs, v))
    vc = c - a
    vd = d - a
    λc = vc[i] / v[i]
    λd = vd[i] / v[i]
    λc = mayberound(mayberound(λc, zero(λc)), l₁)
    λd = mayberound(mayberound(λd, zero(λd)), l₁)
    if (λc > l₁ && λd > l₁) || (λc < 0 && λd < 0)
      return @IT NotIntersecting nothing f # CASE 5
    elseif (λc == 0 && λd < 0) || (λd == 0 && λc < 0)
      return @IT CornerTouching a f # CASE 3
    elseif (λc == l₁ && λd > l₁) || (λd == l₁ && λc > l₁)
      return @IT CornerTouching b f # CASE 3
    else
      t₁, t₂ = _sort4vals(zero(λc), one(λc), λc / l₁, λd / l₁)
      p₁ = seg₁(t₁)
      p₂ = seg₁(t₂)
      return @IT Overlapping Segment(p₁, p₂) f # CASE 4
    end
  else # in same plane, not parallel
    λ₁ = mayberound(mayberound(λ₁, zero(λ₁)), l₁)
    λ₂ = mayberound(mayberound(λ₂, zero(λ₂)), l₂)
    if λ₁ < 0 || λ₂ < 0 || λ₁ > l₁ || λ₂ > l₂
      return @IT NotIntersecting nothing f # CASE 5
    # 8 cases remain
    elseif λ₁ == 0
      if λ₂ == 0 || λ₂ == l₂
        return @IT CornerTouching a f # CASE 3
      else
        return @IT EdgeTouching a f # CASE 2
      end
    elseif λ₁ == l₁
      if λ₂ == 0 || λ₂ == l₂
        return @IT CornerTouching b f # CASE 3
      else
        return @IT EdgeTouching b f # CASE 2
      end
    elseif λ₂ == 0 || λ₂ == l₂
      return @IT EdgeTouching (λ₂ == 0 ? c : d) f # CASE 2
    else
      return @IT Crossing seg₁(λ₁ / l₁) f # CASE 1: equal to seg₂(λ₂/l₂)
    end
  end
end

function _segintersection(f, seg₁::Segment{🌐}, seg₂::Segment{🌐})
  a, b = vertices(seg₁)
  c, d = vertices(seg₂)

  l₁ = ustrip(length(seg₁))
  l₂ = ustrip(length(seg₂))
  τ = geoatol(seg₁)

  # positions of c and d along the geodesic of seg₁
  λc, hc = alongacross(a, b, c)
  λd, hd = alongacross(a, b, d)

  # distances from the geodesic of the longer segment,
  # whose azimuth is more accurate
  h₁, h₂ = l₁ ≥ l₂ ? (hc, hd) : (last(alongacross(c, d, a)), last(alongacross(c, d, b)))

  if abs(h₁) ≤ τ && abs(h₂) ≤ τ # same geodesic
    λc = mayberound(mayberound(λc, zero(λc), τ), l₁, τ)
    λd = mayberound(mayberound(λd, zero(λd), τ), l₁, τ)
    if (λc > l₁ && λd > l₁) || (λc < 0 && λd < 0)
      return @IT NotIntersecting nothing f # CASE 5
    elseif (λc == 0 && λd < 0) || (λd == 0 && λc < 0)
      return @IT CornerTouching a f # CASE 3
    elseif (λc == l₁ && λd > l₁) || (λd == l₁ && λc > l₁)
      return @IT CornerTouching b f # CASE 3
    else
      t₁, t₂ = _sort4vals(zero(λc), one(λc), λc / l₁, λd / l₁)
      p₁ = seg₁(t₁)
      p₂ = seg₁(t₂)
      return @IT Overlapping Segment(p₁, p₂) f # CASE 4
    end
  else
    λ₁, λ₂ = geodesicparameters(a, b, c, d)
    λ₁ = mayberound(mayberound(λ₁, zero(λ₁), τ), l₁, τ)
    λ₂ = mayberound(mayberound(λ₂, zero(λ₂), τ), l₂, τ)
    if λ₁ < 0 || λ₂ < 0 || λ₁ > l₁ || λ₂ > l₂
      return @IT NotIntersecting nothing f # CASE 5
    elseif λ₁ == 0
      if λ₂ == 0 || λ₂ == l₂
        return @IT CornerTouching a f # CASE 3
      else
        return @IT EdgeTouching a f # CASE 2
      end
    elseif λ₁ == l₁
      if λ₂ == 0 || λ₂ == l₂
        return @IT CornerTouching b f # CASE 3
      else
        return @IT EdgeTouching b f # CASE 2
      end
    elseif λ₂ == 0 || λ₂ == l₂
      return @IT EdgeTouching (λ₂ == 0 ? c : d) f # CASE 2
    else
      return @IT Crossing seg₁(λ₁ / l₁) f # CASE 1
    end
  end
end

# The intersection type can be one of five types:
# 1. intersect at one inner point (Crossing -> Point)
# 2. intersect at one end point of segment xor origin of ray (EdgeTouching -> Point)
# 3. intersects at one end point of segment and origin of ray (CornerTouching -> Point)
# 4. overlap at more than one point (Overlapping -> Segment)
# 5. do not overlap nor intersect (NotIntersecting -> Nothing)
function intersection(f, seg::Segment, ray::Ray)
  Dim = embeddim(seg)
  a, b = ray(0), ray(1)
  c, d = seg(0), seg(1)

  # normalize points to gain parameters λ₁, λ₂ corresponding to arc lengths
  l₁ = ustrip(norm(b - a))
  l₂ = ustrip(length(seg))
  b₀ = a + 1 / l₁ * (b - a)
  d₀ = c + 1 / l₂ * (d - c)

  λ₁, λ₂, r, rₐ = intersectparameters(a, b₀, c, d₀)

  # not in same plane or parallel
  if r ≠ rₐ
    return @IT NotIntersecting nothing f # CASE 5
  # collinear
  elseif r == rₐ == 1
    rc = sum((c - a) ./ (b - a)) / Dim
    rd = sum((d - a) ./ (b - a)) / Dim
    rc = mayberound(rc, zero(rc))
    rd = mayberound(rd, zero(rd))
    if rc > 0 # c ∈ ray
      if rd ≥ 0
        return @IT Overlapping seg f # CASE 4
      else
        return @IT Overlapping Segment(ray(0), c) f # CASE 4
      end
    elseif rc == 0
      if rd > 0
        return @IT Overlapping seg f # CASE 4
      else
        return @IT CornerTouching a f # CASE 3
      end
    else # rc < 0
      if rd > 0
        return @IT Overlapping (Segment(ray(0), d)) f # CASE 4
      elseif rd == 0
        return @IT CornerTouching a f # CASE 3
      else
        return @IT NotIntersecting nothing f
      end
    end
    # in same plane, not parallel
  else
    λ₁ = mayberound(λ₁, zero(λ₁))
    λ₂ = mayberound(mayberound(λ₂, zero(λ₂)), l₂)
    if λ₁ < 0 || (λ₂ < 0 || λ₂ > l₂)
      return @IT NotIntersecting nothing f
    elseif λ₁ == 0
      if λ₂ == 0 || λ₂ == l₂
        return @IT CornerTouching a f # CASE 3
      else
        return @IT EdgeTouching a f # CASE 2
      end
    else
      if λ₂ == 0 || λ₂ == l₂
        return @IT EdgeTouching (λ₂ < l₂ / 2 ? c : d) f # CASE 2
      else
        return @IT Crossing ray(λ₁ / l₁) f # CASE 1, equal to seg(λ₂/l₂)
      end
    end
  end
end

# The intersection type can be one of four types:
# 1. intersect at one inner point (Crossing -> Point)
# 2. intersect at an end point of segment (Touching -> Point)
# 3. overlap of line and segment (Overlapping -> Segment)
# 4. do not overlap nor intersect (NotIntersecting -> Nothing)
function intersection(f, seg::Segment, line::Line)
  a, b = line(0), line(1)
  c, d = seg(0), seg(1)

  # normalize points to gain parameter λ₂ corresponding to arc lengths
  l₂ = ustrip(length(seg))
  d₀ = c + 1 / l₂ * (d - c)

  _, λ₂, r, rₐ = intersectparameters(a, b, c, d₀)

  # not in same plane or parallel
  if r ≠ rₐ
    return @IT NotIntersecting nothing f # CASE 4
  # collinear
  elseif r == rₐ == 1
    return @IT Overlapping seg f # CASE 3
  # in same plane, not parallel
  else
    λ₂ = mayberound(mayberound(λ₂, zero(λ₂)), l₂)
    if λ₂ > 0 && λ₂ < l₂
      return @IT Crossing seg(λ₂ / l₂) f # CASE 1, equal to line(λ₁)
    elseif λ₂ == 0 || λ₂ == l₂
      return @IT Touching ((λ₂ == 0) ? c : d) f # CASE 2
    else
      return @IT NotIntersecting nothing f # CASE 4
    end
  end
end

# The intersection type can be one of five types:
# 1. overlap with the polygon interior (Intersecting -> Segment or Multi)
# 2. overlap with a polygon edge only (EdgeTouching -> Segment or Multi)
# 3. intersect at a polygon vertex (CornerTouching -> Point)
# 4. intersect at a single non-vertex point (Touching -> Point)
# 5. do not overlap nor intersect (NotIntersecting -> Nothing)
function intersection(f, seg::Segment{𝔼{2}}, poly::Polygon{𝔼{2}})
  # early exit if bounding boxes do not intersect
  sbox = boundingbox(seg)
  pbox = boundingbox(poly)
  intersects(sbox, pbox) || return @IT NotIntersecting nothing f

  # collect and classify boundary events, which are of the
  # form (point, iscrossing, endtype). The endtype is +1 if
  # the segment is entering the polygon, -1 if it is leaving
  # the polygon, and 0 otherwise
  a, b = vertices(seg)
  λ(p) = (p - a) ⋅ (b - a)
  events = [(a, false, Int8(0)), (b, false, Int8(0))]
  for ring in rings(poly)
    intersects(sbox, boundingbox(ring)) || continue
    for edge in segments(ring)
      intersects(sbox, boundingbox(edge)) || continue
      I = intersection(seg, edge)
      if type(I) == NotIntersecting
        continue
      elseif type(I) == Overlapping
        c, d = vertices(get(I))
        if λ(d) < λ(c)
          c, d = d, c
        end
        push!(events, (c, false, Int8(+1)))
        push!(events, (d, false, Int8(-1)))
      else
        p = get(I)
        push!(events, (p, true, Int8(0)))
      end
    end
  end
  sort!(events, by=e -> λ(e[1]))

  # collect unique intersection pieces
  i = 1
  depth = 0
  inpoly = false
  pieces = typeof(seg)[]
  for j in 2:length(events)
    eᵢ = events[i]
    eⱼ = events[j]
    if eᵢ[1] ≈ eⱼ[1]
      # merge coincident events
      events[i] = (eᵢ[1], eᵢ[2] || eⱼ[2], eᵢ[3] + eⱼ[3])
    else
      # event is fully merged, connect it with the next event
      piece = Segment(eᵢ[1], eⱼ[1])
      depth += eᵢ[3]
      if depth > 0
        keep = true
      elseif center(piece) ∈ poly
        inpoly = true
        keep = true
      else
        keep = false
      end

      # update pieces if necessary
      if keep
        if isempty(pieces)
          push!(pieces, piece)
        else
          a, b = vertices(last(pieces))
          c, d = vertices(piece)
          if b ≈ c
            # merge collinear segments
            pieces[end] = Segment(a, d)
          else
            # append new segment
            push!(pieces, piece)
          end
        end
      end

      i += 1
      events[i] = eⱼ
    end
  end
  resize!(events, i)

  # number of crossing events
  ncrosses = count(e -> e[2], events)

  # classify intersection
  if inpoly
    return @IT Intersecting maybemulti(pieces) f
  elseif !isempty(pieces)
    return @IT EdgeTouching maybemulti(pieces) f
  elseif ncrosses == 1
    i = findfirst(e -> e[2], events)
    p = events[i][1]
    if any(≈(p), eachvertex(poly))
      return @IT CornerTouching p f
    else
      return @IT Touching p f
    end
  elseif ncrosses > 1
    points = [e[1] for e in events if e[2]]
    return @IT Intersecting Multi(points) f
  else
    return @IT NotIntersecting nothing f
  end
end

# Algorithm 4 of Jiménez, J., Segura, R. and Feito, F. 2009.
# (https://www.sciencedirect.com/science/article/pii/S0925772109001448?via%3Dihub)
function intersection(f, seg::Segment{𝔼{3}}, tri::Triangle{𝔼{3}})
  Q1, Q2 = vertices(seg)
  V1, V2, V3 = vertices(tri)

  # according to theorem 1, the algorithm only works
  # when Q1 is not coplanar with the triangle, we need
  # to swap Q1 with Q2 in that case
  if iscoplanar(Q1, V1, V2, V3)
    (Q1, Q2) = (Q2, Q1)
  end

  A = Q1 - V3
  B = V1 - V3
  C = V2 - V3

  W₁ = B × C
  w = A ⋅ W₁

  D = Q2 - V3
  s = D ⋅ W₁

  if w > atol(w)
    # rejection 2
    if s > atol(s)
      return @IT NotIntersecting nothing f
    end

    W₂ = A × D
    t = W₂ ⋅ C

    # rejection 3
    if t < -atol(t)
      return @IT NotIntersecting nothing f
    end

    u = -(W₂ ⋅ B)

    # rejection 4
    if u < -atol(u)
      return @IT NotIntersecting nothing f
    end

    # rejection 5
    if w < (s + t + u)
      return @IT NotIntersecting nothing f
    end
  elseif w < -atol(w)
    # rejection 2
    if s < -atol(s)
      return @IT NotIntersecting nothing f
    end

    W₂ = A × D
    t = W₂ ⋅ C

    # rejection 3
    if t > atol(t)
      return @IT NotIntersecting nothing f
    end

    u = -(W₂ ⋅ B)

    # rejection 4
    if u > atol(u)
      return @IT NotIntersecting nothing f
    end

    # rejection 5
    if w > (s + t + u)
      return @IT NotIntersecting nothing f
    end
  else # w ≈ 0
    if s > atol(s)
      W₂ = D × A
      t = W₂ ⋅ C

      # rejection 3
      if t < -atol(t)
        return @IT NotIntersecting nothing f
      end

      u = -(W₂ ⋅ B)

      # rejection 4
      if u < -atol(u)
        return @IT NotIntersecting nothing f
      end

      # rejection 5
      if -s < (t + u)
        return @IT NotIntersecting nothing f
      end
    elseif s < -atol(s)
      W₂ = D × A
      t = W₂ ⋅ C

      # rejection 3
      if t > atol(t)
        return @IT NotIntersecting nothing f
      end

      u = -(W₂ ⋅ B)

      # rejection 4
      if u > atol(u)
        return @IT NotIntersecting nothing f
      end

      # rejection 5
      if -s > (t + u)
        return @IT NotIntersecting nothing f
      end
    else # s ≈ 0
      # rejection 1, coplanar segment
      return @IT NotIntersecting nothing f
    end
  end

  λ = w / (w - s)
  λ = clamp(λ, zero(λ), one(λ))

  p = Segment(Q1, Q2)(λ)

  return @IT Intersecting p f
end

# sorts four numbers using a sorting network 
# and returns the 2nd and 3rd
function _sort4vals(a, b, c, d)
  a > c && ((a, c) = (c, a))
  b > d && ((b, d) = (d, b))
  a > b && ((a, b) = (b, a))
  c > d && ((c, d) = (d, c))
  b > c && ((b, c) = (c, b))
  b, c
end
