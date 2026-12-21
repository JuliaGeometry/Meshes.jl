# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    GreinerHormannClipping(operation=:∩)

The Greiner-Hormann algorithm for clipping polygons, with the extension
of Foster et al. for degenerate intersections. Optionally, specify the
type of clipping `operation` to perform, which can be `:∩`, `:∪`, or `:-`.

## References

* Greiner, G. & Hormann, K. 1998. [Efficient clipping of arbitrary
  polygons](https://dl.acm.org/doi/pdf/10.1145/274363.274364)

* Foster, E. L., Hormann, K. & Popa, R. T. 2019. [Clipping simple polygons
  with degenerate intersections](https://doi.org/10.1016/j.cagx.2019.100007)

### Notes

In contrast to [`SutherlandHodgmanClipping`](@ref), the clipping geometry
can be non-convex, and vertices of one geometry can lie on edges of the
other geometry.
"""
struct GreinerHormannClipping <: ClippingMethod
  operation::Symbol
end

GreinerHormannClipping() = GreinerHormannClipping(:∩)

function clip(subject, other, method::GreinerHormannClipping)
  # determine the type of clipping operation to perform
  op = method.operation

  if op ==:∩
    sbox = boundingbox(subject)
    obox = boundingbox(other)
    intersects(sbox, obox) || return nothing

    flags, s = _ghprune(subject, obox)
    flags || return nothing

    flago, o = _ghprune(other, sbox)
    flago || return nothing

    srings = _ghunionrings(s)
    orings = _ghunionrings(o)
  else
    srings = _ghunionrings(subject)
    orings = _ghunionrings(other)
  end

  # the difference is the intersection with the complement of the other polygon
  _ghclip(srings, op == :- ? reverse.(orings) : orings, op)
end

function _ghclip(srings, orings, op)
  # intersection phase
  slist, olist = _ghintersect(srings, orings)

  # labeling phase
  _ghcrossing!(slist, olist, srings, orings, op)
  _ghentry!(slist, orings)
  _ghentry!(olist, srings)
  op == :∩ || _ghinvert!(slist)
  op == :∪ && _ghinvert!(olist)

  # tracing phase
  crings = _ghtrace(slist, olist)
  append!(crings, _ghinner(slist, orings, inside=(op == :∩), common=true))
  append!(crings, _ghinner(olist, srings, inside=(op ≠ :∪), common=false))

  isempty(crings) ? nothing : _ghpolygons(crings)
end

# swap entry and exit points
function _ghinvert!(list)
  for v in list.verts
    v.crossing && (v.entry = !v.entry)
  end
end

_ghrings(p::Polygon) = p |> Repair(11) |> rings

_ghrings(m::Multi) = mapreduce(_ghrings, vcat, parent(m))

_ghunionrings(p::Polygon) = _ghrings(p)

# The crossing phase only compares rings from opposite operands. Union the
# members of each operand first, keeping each polygon's holes with its outer ring.
function _ghunionrings(m::Multi)
  polys = parent(m)
  length(polys) ≤ 1 && return _ghrings(m)

  boxes = map(boundingbox, polys)
  tree = BVHTree(boxes)
  seen = falses(length(polys))
  groups = Vector{Int}[]
  for i in eachindex(polys)
    seen[i] && continue
    group = [i]
    seen[i] = true
    for j in group
      foreachcandidate(boxes[j], tree) do k
        if !seen[k]
          push!(group, k)
          seen[k] = true
        end
      end
    end
    push!(groups, group)
  end

  mapreduce(vcat, groups) do group
    reduce((r₁, r₂) -> rings(_ghclip(r₁, r₂, :∪)), (_ghrings(polys[i]) for i in group))
  end
end

# vertex of the doubly-linked lists of the algorithm
@kwdef mutable struct GHVertex{P<:Point}
  point::P
  intersect::Bool
  neighbor::Int = 0
  crossing::Bool = false
  entry::Bool = false
  visited::Bool = false
end

# doubly-linked list of vertices split into components (rings)
struct GHList{P<:Point}
  verts::Vector{GHVertex{P}}
  comps::Vector{UnitRange{Int}}
  compof::Vector{Int}
end

# -------------------
# INTERSECTION PHASE
# -------------------

# insert the intersections of the two sets of rings as vertices in both lists
function _ghintersect(rings₁, rings₂)
  # common point type of both polygons, and alpha/beta type
  p₁ = first(eachvertex(first(rings₁)))
  p₂ = first(eachvertex(first(rings₂)))
  P = eltype(promote(p₁, p₂))
  T = numtype(lentype(P))

  vs₁ = [_ghvertices(P, r) for r in rings₁]
  vs₂ = [_ghvertices(P, r) for r in rings₂]

  boxes₁ = map(_ghpaddedbox, vs₁)
  boxes₂ = map(_ghpaddedbox, vs₂)
  candidates = map(boxes₁) do (box₁, prune₁)
    findall(boxes₂) do (box₂, prune₂)
      !prune₁ || !prune₂ || intersects(box₁, box₂)
    end
  end

  # events attached to original vertices, and inserted along edges
  tag₁ = [Vector{Vector{Int}}(undef, length(v)) for v in vs₁]
  tag₂ = [Vector{Vector{Int}}(undef, length(v)) for v in vs₂]
  ins₁ = [[Tuple{T,P,Int}[] for _ in v] for v in vs₁]
  ins₂ = [[Tuple{T,P,Int}[] for _ in v] for v in vs₂]

  nevents = 0
  for r₁ in eachindex(vs₁), i in eachindex(vs₁[r₁])
    a₁ = vs₁[r₁][i]
    b₁ = vs₁[r₁][i + 1]
    for r₂ in candidates[r₁], j in eachindex(vs₂[r₂])
      a₂ = vs₂[r₂][j]
      b₂ = vs₂[r₂][j + 1]

      sa₁ = signarea(a₁, a₂, b₂)
      sb₁ = signarea(b₁, a₂, b₂)
      sa₂ = signarea(a₂, a₁, b₁)
      sb₂ = signarea(b₂, a₁, b₁)

      if !isapproxzero(sa₁ - sb₁) && !isapproxzero(sa₂ - sb₂) # not parallel
        α = sa₁ / (sa₁ - sb₁)
        β = sa₂ / (sa₂ - sb₂)
        (_ghinunit(α) && _ghinunit(β)) || continue
        αzero = isapproxzero(α)
        βzero = isapproxzero(β)
        if !αzero && !βzero
          # X-intersection: new vertex on both edges
          nevents += 1
          _ghins!(ins₁[r₁], i, (α, a₁ + α * (b₁ - a₁), nevents))
          _ghins!(ins₂[r₂], j, (β, a₂ + β * (b₂ - a₂), nevents))
        elseif !αzero
          # T-intersection: vertex of the second ring on an edge of the first
          nevents += 1
          _ghins!(ins₁[r₁], i, (α, a₂, nevents))
          _ghtag!(tag₂[r₂], j, nevents)
        elseif !βzero
          # T-intersection: vertex of the first ring on an edge of the second
          nevents += 1
          _ghins!(ins₂[r₂], j, (β, a₁, nevents))
          _ghtag!(tag₁[r₁], i, nevents)
        else
          # V-intersection: coincident vertices
          nevents += 1
          _ghtag!(tag₁[r₁], i, nevents)
          _ghtag!(tag₂[r₂], j, nevents)
        end
      elseif isapproxzero(sa₁) && isapproxzero(sb₁) && isapproxzero(sa₂) && isapproxzero(sb₂)
        # collinear edges, possibly overlapping
        u₁ = b₁ - a₁
        u₂ = b₂ - a₂
        α = (a₂ - a₁) ⋅ u₁ / (u₁ ⋅ u₁)
        β = (a₁ - a₂) ⋅ u₂ / (u₂ ⋅ u₂)
        αinside = _ghinunit(α) && !isapproxzero(α)
        βinside = _ghinunit(β) && !isapproxzero(β)
        if αinside && βinside
          # X-overlap: both vertices lie inside the other edge
          nevents += 1
          _ghins!(ins₁[r₁], i, (α, a₂, nevents))
          _ghtag!(tag₂[r₂], j, nevents)
          nevents += 1
          _ghins!(ins₂[r₂], j, (β, a₁, nevents))
          _ghtag!(tag₁[r₁], i, nevents)
        elseif βinside
          # T-overlap: vertex of the first ring inside an edge of the second
          nevents += 1
          _ghins!(ins₂[r₂], j, (β, a₁, nevents))
          _ghtag!(tag₁[r₁], i, nevents)
        elseif αinside
          # T-overlap: vertex of the second ring inside an edge of the first
          nevents += 1
          _ghins!(ins₁[r₁], i, (α, a₂, nevents))
          _ghtag!(tag₂[r₂], j, nevents)
        elseif isapproxzero(α) && isapproxzero(β)
          # V-overlap: coincident vertices
          nevents += 1
          _ghtag!(tag₁[r₁], i, nevents)
          _ghtag!(tag₂[r₂], j, nevents)
        end
      end
    end
  end

  list₁, idict₁ = _ghlist(vs₁, tag₁, ins₁)
  list₂, idict₂ = _ghlist(vs₂, tag₂, ins₂)

  # link the two copies of each intersection vertex
  for (event, i) in idict₁
    if haskey(idict₂, event)
      j = idict₂[event]
      list₁.verts[i].neighbor = j
      list₂.verts[j].neighbor = i
    end
  end

  # vertices without a neighbor are not intersections
  for list in (list₁, list₂), v in list.verts
    iszero(v.neighbor) && (v.intersect = false)
  end

  list₁, list₂
end

# return the ring box and whether it can be used for pruning
function _ghpaddedbox(vs::CircularVector)
  shortest, longest = extrema(norm(vs[i + 1] - vs[i]) for i in eachindex(vs))
  iszero(shortest) && return nothing

  ℒ = lentype(first(vs))
  τλ = atol(numtype(ℒ))
  τarea = atol(typeof(oneunit(ℒ)^2))

  padding = τλ * longest + 2 * τarea / shortest + atol(ℒ)
  box = boundingbox(vs)

  if isnothing(padding) 
    box, false
  else
    lo, hi = extrema(box)
    offset = Vec(padding, padding)
    Box(lo - offset, hi + offset), true
  end
end

# prune polygons in a Multi that do not intersect the given box
_ghprune(geom, box) = geom

function _ghprune(multi::Multi, box)
  polys = filter(parent(multi)) do poly
    intersects(boundingbox(poly), box)
  end
  if isempty(polys)
    true, multi
  else
    false, maybemulti(polys)
  end
end

# vertices of the ring in the point type `P`
_ghvertices(P, r) = eltype(vertices(r)) === P ? vertices(r) : CircularVector(collect(P, vertices(r)))

_ghinunit(λ) = (λ > 0 || isapproxzero(λ)) && (λ < 1 && !isapproxone(λ))

_ghtag!(tag, i, event) = isassigned(tag, i) ? push!(tag[i], event) : (tag[i] = [event])

_ghins!(ins, i, event) = push!(ins[i], event)

# build the list of vertices with the intersections inserted along the edges
function _ghlist(vs, tag, ins)
  P = eltype(first(vs))
  verts = GHVertex{P}[]
  comps = UnitRange{Int}[]
  idict = Dict{Int,Int}()
  for r in eachindex(vs)
    start = length(verts) + 1
    for i in eachindex(vs[r])
      thispoint = vs[r][i]
      if isassigned(tag[r], i)
        # a vertex on more than one ring of the other polygon gets
        # a copy for each ring, so that every ring has its own link
        for event in tag[r][i]
          push!(verts, GHVertex(point=thispoint, intersect=true))
          idict[event] = length(verts)
        end
      else
        push!(verts, GHVertex(point=thispoint, intersect=false))
      end
      for (_, point, event) in sort(ins[r][i], by=first)
        push!(verts, GHVertex(point=point, intersect=true))
        idict[event] = length(verts)
      end
    end
    push!(comps, start:length(verts))
  end

  compof = zeros(Int, length(verts))
  for (c, range) in enumerate(comps), i in range
    compof[i] = c
  end

  list = GHList(verts, comps, compof)

  list, idict
end

# ---------------
# LABELING PHASE
# ---------------

# mark intersection vertices as crossing or bouncing
function _ghcrossing!(list₁, list₂, rings₁, rings₂, op)
  types = map(eachindex(list₁.verts)) do i
    list₁.verts[i].intersect ? _ghlocaltype(list₁, list₂, i) : :none
  end

  for i in eachindex(list₁.verts)
    if types[i] == :crossing
      list₁.verts[i].crossing = true
    elseif types[i] ∈ (:lefton, :righton)
      # chain of vertices along a common segment
      x = types[i] == :lefton ? :left : :right
      j = _ghchainnext(list₁, list₂, i)
      while types[j] == :onon
        j = _ghchainnext(list₁, list₂, j)
      end
      y = types[j] == :onleft ? :left : (types[j] == :onright ? :right : :none)
      # delayed crossing if the polygon changes side along the chain
      x ≠ y && y ≠ :none && (list₁.verts[j].crossing = true)
      # delayed bouncing otherwise, crossed at both ends if the result skips it
      if x == y && _ghskips(list₁, list₂, i, rings₁, rings₂, op)
        list₁.verts[i].crossing = true
        list₁.verts[j].crossing = true
      end
    end
  end

  # the other polygon crosses at the same vertices
  for i in eachindex(list₁.verts)
    v = list₁.verts[i]
    v.intersect && (list₂.verts[v.neighbor].crossing = v.crossing)
  end
end

# vertex at the next point that is linked to the same ring of the other polygon
function _ghchainnext(list₁, list₂, i)
  ring = list₂.compof[list₁.verts[i].neighbor]
  j = _ghnextpoint(list₁, i)
  k = j
  while list₁.verts[k].point ≈ list₁.verts[j].point
    v = list₁.verts[k]
    v.intersect && list₂.compof[v.neighbor] == ring && return k
    k = _ghnext(list₁, k)
    k == j && break
  end
  j
end

# whether the result skips the delayed bouncing chain that starts at the vertex,
# which happens when the chain is not on the boundary of the result, but the edges
# of both polygons that reach the chain are
function _ghskips(list₁, list₂, i, rings₁, rings₂, op)
  p₋ = list₁.verts[_ghprevpoint(list₁, i)]
  p₀ = list₁.verts[i]
  p₊ = list₁.verts[_ghnextpoint(list₁, i)]

  q₊ = list₂.verts[_ghnextpoint(list₂, p₀.neighbor)]

  # both polygons are on the left of their rings, so the chain is on the
  # boundary of the result when they walk it in the same direction
  p₊.point ≈ q₊.point && return false

  # these edges have no intersections between their end points, but one can still
  # lie on the other polygon when a hole touches the outer ring, so keep the chain
  m₁ = _ghmidpoint(p₋.point, p₀.point)
  m₂ = _ghmidpoint(q₊.point, p₀.point)
  (any(r -> m₁ ∈ r, rings₂) || any(r -> m₂ ∈ r, rings₁)) && return false

  inside₁ = _ghinside(m₁, rings₂)
  inside₂ = _ghinside(m₂, rings₁)

  (op == :∩ ? inside₁ : !inside₁) && (op == :∪ ? !inside₂ : inside₂)
end

# local position of the first polygon with respect to the second one
function _ghlocaltype(list₁, list₂, i)
  p₋ = list₁.verts[_ghprevpoint(list₁, i)]
  p₀ = list₁.verts[i]
  p₊ = list₁.verts[_ghnextpoint(list₁, i)]

  k = p₀.neighbor
  q₋ = list₂.verts[_ghprevpoint(list₂, k)]
  q₊ = list₂.verts[_ghnextpoint(list₂, k)]

  # edges of the first polygon that overlap with the second one
  onnext = p₊.intersect && (p₊.point ≈ q₋.point || p₊.point ≈ q₊.point)
  onprev = p₋.intersect && (p₋.point ≈ q₋.point || p₋.point ≈ q₊.point)

  if onnext && onprev
    :onon
  elseif onnext
    q = p₊.point ≈ q₊.point ? q₋ : q₊
    side = _ghsideof(q.point, p₋.point, p₀.point, p₊.point)
    side == :right ? :lefton : :righton
  elseif onprev
    q = p₋.point ≈ q₋.point ? q₊ : q₋
    side = _ghsideof(q.point, p₋.point, p₀.point, p₊.point)
    side == :right ? :onleft : :onright
  else
    s₋ = _ghsideof(q₋.point, p₋.point, p₀.point, p₊.point)
    s₊ = _ghsideof(q₊.point, p₋.point, p₀.point, p₊.point)
    s₋ ≠ s₊ ? :crossing : :bouncing
  end
end

# wrap around the next component indices
function _ghnext(list, i)
  r = list.comps[list.compof[i]]
  i == last(r) ? first(r) : i + 1
end

# wrap around the previous component indices
function _ghprev(list, i)
  r = list.comps[list.compof[i]]
  i == first(r) ? last(r) : i - 1
end

# next vertex at another point, skipping copies of the same vertex
function _ghnextpoint(list, i)
  j = _ghnext(list, i)
  while j ≠ i && list.verts[j].point ≈ list.verts[i].point
    j = _ghnext(list, j)
  end
  j
end

# previous vertex at another point, skipping copies of the same vertex
function _ghprevpoint(list, i)
  j = _ghprev(list, i)
  while j ≠ i && list.verts[j].point ≈ list.verts[i].point
    j = _ghprev(list, j)
  end
  j
end

# side of the point with respect to the chain of two edges
function _ghsideof(point, p₋, p₀, p₊)
  s₁ = signarea(point, p₋, p₀)
  s₂ = signarea(point, p₀, p₊)
  s₃ = signarea(p₋, p₀, p₊)
  if ispositive(s₃)
    ispositive(s₁) && ispositive(s₂) ? :left : :right
  elseif isnegative(s₃)
    ispositive(s₁) || ispositive(s₂) ? :left : :right
  else
    ispositive(s₁) ? :left : :right
  end
end

# label crossing vertices alternately as entry and exit points
function _ghentry!(list, rings)
  for range in list.comps
    start = _ghstart(list, range, rings)
    isnothing(start) && continue
    i, inside = start
    for _ in range
      v = list.verts[i]
      if v.crossing
        v.entry = !inside
        inside = !inside
      end
      i = _ghnext(list, i)
    end
  end
end

# first vertex of the component that is not an intersection, and its status
function _ghstart(list, range, rings)
  for i in range
    list.verts[i].intersect && continue
    point = list.verts[i].point
    any(r -> sideof(point, r) == ON, rings) && continue
    return i, _ghinside(point, rings)
  end
  # all vertices are intersections, use the midpoint of an edge, and prefer an edge
  # off the rings, as the midpoint of an edge on a ring can miss it by round-off
  for onring in (m -> any(r -> m ∈ r, rings), m -> any(r -> sideof(m, r) == ON, rings))
    for i in range
      j = _ghnext(list, i)
      m = _ghmidpoint(list.verts[i].point, list.verts[j].point)
      onring(m) && continue
      return j, _ghinside(m, rings)
    end
  end
  nothing
end

_ghmidpoint(p₁, p₂) = p₁ + (p₂ - p₁) / 2

# --------------
# TRACING PHASE
# --------------

# trace the components of the clipped polygon
function _ghtrace(list₁, list₂)
  P = typeof(first(list₁.verts).point)
  rings = Vector{P}[]
  for start in eachindex(list₁.verts)
    v = list₁.verts[start]
    # start at entry points so that components keep the orientation of the subject
    (v.intersect && v.crossing && v.entry && !v.visited) || continue

    points = P[]
    i, first₁ = start, true
    rounds = 0
    while (rounds += 1) ≤ length(list₁.verts) + length(list₂.verts)
      list, other = first₁ ? (list₁, list₂) : (list₂, list₁)
      v = list.verts[i]
      v.visited = true
      other.verts[v.neighbor].visited = true
      push!(points, v.point)

      # walk until the next crossing vertex with opposite flag
      forward = v.entry
      while true
        i = forward ? _ghnext(list, i) : _ghprev(list, i)
        w = list.verts[i]
        (w.crossing && w.entry ≠ forward) && break
        push!(points, w.point)
        w.visited = true
        w.intersect && (other.verts[w.neighbor].visited = true)
      end

      w = list.verts[i]
      w.visited = true
      other.verts[w.neighbor].visited = true

      # stop when the component is closed
      (first₁ && i == start) && break
      (!first₁ && w.neighbor == start) && break

      i = w.neighbor
      first₁ = !first₁
    end

    length(points) ≥ 3 && push!(rings, points)
  end
  rings
end

# components without crossing vertices that lie inside the other polygon
function _ghinner(list, rings; inside, common)
  P = typeof(first(list.verts).point)
  inner = Vector{P}[]
  for range in list.comps
    any(i -> list.verts[i].crossing, range) && continue
    j = _ghonring(list, range, rings)
    keep = if isnothing(j)
      start = _ghstart(list, range, rings)
      if isnothing(start)
        # every vertex and edge midpoint lies on the other polygon, so test a point inside the ring
        point = _ghinnerpoint([list.verts[i].point for i in range], rings)
        isnothing(point) ? false : _ghinside(point, rings) == inside
      else
        last(start) == inside
      end
    else
      # the component lies on a ring of the other polygon, and the two bound the
      # same region only when they wind the same way
      common && orientation(Ring([list.verts[i].point for i in range])) == orientation(rings[j])
    end
    keep && push!(inner, [list.verts[i].point for i in range])
  end
  inner
end

# centroid of an ear of the ring that is off the rings of the other polygon, if any
function _ghinnerpoint(points, rings)
  pts = CircularVector(_ghsimplify(points))
  n = length(pts)
  n < 3 && return nothing
  o = orientation(Ring(collect(pts)))
  for i in 1:n
    A, B, C = pts[i - 1], pts[i], pts[i + 1]
    s = signarea(A, B, C)
    (o == CCW ? ispositive(s) : isnegative(s)) || continue
    Δ = Triangle(A, B, C)
    any(k -> k ∉ (mod1(i - 1, n), i, mod1(i + 1, n)) && pts[k] ∈ Δ, 1:n) && continue
    G = centroid(Δ)
    any(r -> sideof(G, r) == ON, rings) && continue
    return G
  end
  nothing
end

# the ring of the other polygon that the whole component lies on, if any
function _ghonring(list, range, rings)
  all(i -> list.verts[i].intersect, range) || return nothing
  # an edge between two vertices on the ring can still cross the inside or the outside
  onring(r) = all(range) do i
    p = list.verts[i].point
    q = list.verts[_ghnext(list, i)].point
    sideof(p, r) == ON && _ghmidpoint(p, q) ∈ r
  end
  findfirst(onring, rings)
end

# ----------------
# MERGING RESULTS
# ----------------

_ghinside(point, rings) = isodd(count(r -> sideof(point, r) == IN, rings))

function _ghpolygons(rs)
  # drop collinear vertices introduced by degenerate intersections
  rings = [Ring(_ghsimplify(points)) for points in rs if length(_ghsimplify(points)) ≥ 3]
  isempty(rings) && return nothing

  outers = [r for r in rings if orientation(r) == CCW]
  inners = [r for r in rings if orientation(r) == CW]

  isempty(outers) && return nothing

  # a hole belongs to the innermost outer ring that contains it, otherwise every
  # outer ring that contains it would remove it in turn
  owner = map(inner -> _ghowner(inner, outers), inners)

  polys = map(eachindex(outers)) do i
    Pgon([outers[i]; [inners[j] for j in eachindex(inners) if owner[j] == i]])
  end

  maybemulti(polys)
end

# index of the innermost outer ring containing the inner ring, or zero
function _ghowner(inner, outers)
  i = 0
  for j in eachindex(outers)
    _ghnested(inner, outers[j]) || continue
    # the innermost of two nested rings is the one inside the other
    (i == 0 || _ghnested(outers[j], outers[i])) && (i = j)
  end
  i
end

# whether the inner ring is nested within the outer ring
function _ghnested(inner, outer)
  for v in eachvertex(inner)
    side = sideof(v, outer)
    side == ON || return side == IN
  end
  # all vertices lie on the outer ring, use the midpoints of the edges
  vs = vertices(inner)
  for i in eachindex(vs)
    side = sideof(_ghmidpoint(vs[i], vs[i + 1]), outer)
    side == ON || return side == IN
  end
  false
end

function _ghsimplify(points)
  # copies of a vertex repeat its point
  cpoints = CircularVector(points)
  repeated(i) = cpoints[i] ≈ cpoints[i - 1]
  upoints = any(repeated, eachindex(points)) ? [cpoints[i] for i in eachindex(points) if !repeated(i)] : points
  n = length(upoints)
  n < 3 && return upoints
  pts = CircularVector(upoints)
  keep = [i for i in 1:n if !isapproxzero(signarea(pts[i - 1], pts[i], pts[i + 1]))]
  length(keep) < 3 ? upoints : upoints[keep]
end
