# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    Repair(K)

Perform repairing operation with code `K`.

## Available operations

- K =  0: duplicated vertices and faces are removed
- K =  1: unused vertices are removed
- K =  2: non-manifold faces are removed
- K =  3: degenerate faces are removed
- K =  4: non-manifold vertices are removed
- K =  5: non-manifold vertices are split by threshold
- K =  6: close vertices are merged (given a radius)
- K =  7: faces are coherently oriented
- K =  8: zero-area ears are removed
- K =  9: rings of polygon are sorted
- K = 10: outer rings of polygon are expanded
- K = 11: rings of polygon are coherently oriented
- K = 12: degenerate rings of polygon are removed
- K = 13: inner rings with an edge on the outer ring are merged

## Examples

```
# remove duplicates and degenerates
mesh |> Repair(0) |> Repair(3)
```
"""
struct Repair{K} <: GeometricTransform end

Repair(K) = Repair{K}()

# --------------
# OPERATION (0)
# --------------

apply(::Repair{0}, geom::Polytope) = unique(geom), nothing

function apply(::Repair{0}, mesh::Mesh)
  # retrieve vertices and connectivities
  verts = vertices(mesh)
  elems = elements(topology(mesh))

  # remove duplicate vertices
  uverts = unique(verts)
  uindex = indexin(verts, uverts)

  # update indices of connectivities
  uelems = map(elems) do elem
    newinds = map(i -> uindex[i], indices(elem))
    connect(newinds, pltype(elem))
  end

  # remove duplicate connectivities
  uconnec = unique(elem -> Set(indices(elem)), uelems)

  # repaired mesh without duplicates
  rmesh = SimpleMesh(uverts, uconnec)

  rmesh, nothing
end

# --------------
# OPERATION (1)
# --------------

function apply(::Repair{1}, mesh::Mesh)
  # Ref to avoid boxing from map closure
  # see https://github.com/JuliaLang/julia/issues/15276
  count = Ref(0)

  # ordered list of indices
  seen = Int[]
  inds = Dict{Int,Int}()

  # reserve worst case memory need: all vertices are actually used
  sizehint!(seen, nvertices(mesh))
  sizehint!(inds, nvertices(mesh))

  topo = topology(mesh)
  elems = map(elements(topo)) do e
    elem = indices(e)
    for v in elem
      if !haskey(inds, v)
        push!(seen, v)
        count[] += 1
        inds[v] = count[]
      end
    end
    ntuple(i -> inds[elem[i]], length(elem))
  end

  points = [vertex(mesh, ind) for ind in seen]

  connec = map(connect, elems)

  rmesh = SimpleMesh(points, connec)

  rmesh, nothing
end

# --------------
# OPERATION (3)
# --------------

function apply(::Repair{3}, mesh::Mesh)
  vert = vertices(mesh)
  topo = topology(mesh)

  connec = let
    cs = elements(topo)
    gs = elements(mesh)
    [c for (c, g) in zip(cs, gs) if ispositive(measure(g))]
  end

  rmesh = SimpleMesh(vert, connec)

  rmesh, nothing
end

# --------------
# OPERATION (7)
# --------------

# HalfEdgeTopology constructor performs orientation of faces
apply(::Repair{7}, mesh::Mesh) = topoconvert(HalfEdgeTopology, mesh), nothing

# --------------
# OPERATION (8)
# --------------

function apply(::Repair{8}, poly::Pgon)
  v = poly |> rings .|> vertices .|> repair8
  Pgon(v), nothing
end

function apply(::Repair{8}, poly::Ngon)
  v = poly |> vertices |> repair8
  Ngon(ntuple(i -> @inbounds(v[i]), length(v))), nothing
end

function apply(::Repair{8}, ring::Ring)
  v = ring |> vertices |> repair8
  Ring(v), nothing
end

repair8(v::AbstractVector) = repair8(CircularVector(v))

function repair8(v::CircularVector{<:Point})
  n = length(v)
  keep = Int[]
  for i in 1:n
    t = Triangle(flat(v[i - 1]), flat(v[i]), flat(v[i + 1]))
    ispositive(area(t)) && push!(keep, i)
  end
  isempty(keep) ? v[begin] : v[keep]
end

# --------------
# OPERATION (9)
# --------------

function apply(::Repair{9}, poly::Pgon)
  newrings, indices = poly |> rings |> repair9
  Pgon(newrings), indices
end

apply(::Repair{9}, poly::Ngon) = poly, []

function repair9(r::AbstractVector{<:Ring})
  # sort vertices lexicographically
  verts = vertices.(r)
  coord = to.(reduce(vcat, verts))
  vperm = sortperm(sortperm(coord))

  # each ring has its own set of indices
  offset = 0
  indices = Vector{Int}[]
  for vert in verts
    nvert = length(vert)
    range = (offset + 1):(offset + nvert)
    push!(indices, vperm[range])
    offset += nvert
  end

  # sort rings based on leftmost vertex
  leftmost = argmin.(indices)
  minimums = getindex.(indices, leftmost)
  neworder = sortperm(minimums)
  newverts = verts[neworder]
  newinds = indices[neworder]

  Ring.(newverts), newinds
end

# ---------------
# OPERATION (10)
# ---------------

function apply(::Repair{10}, poly::Pgon)
  t = _stretch10(poly)
  r = rings(poly)
  n, c = apply(t, first(r))
  Pgon([n; r[2:end]]), (t, c)
end

function revert(::Repair{10}, poly::Pgon, c)
  r = rings(poly)
  o = revert(c[1], first(r), c[2])
  Pgon([o; r[2:end]])
end

function _stretch10(g::Geometry)
  T = numtype(lentype(g))
  Stretch(ntuple(i -> one(T) + 10atol(T), embeddim(g)))
end

# ---------------
# OPERATION (11)
# ---------------

function apply(::Repair{11}, poly::Pgon)
  rs = poly |> rings |> repair11
  Pgon(rs), nothing
end

function apply(::Repair{11}, poly::Ngon)
  vs = poly |> rings |> repair11 |> first |> vertices
  Ngon(vs...), nothing
end

function repair11(r::AbstractVector{<:Ring})
  rev(rᵢ, o) = orientation(rᵢ) == o ? rᵢ : reverse(rᵢ)
  map(i -> rev(r[i], i == 1 ? CCW : CW), 1:length(r))
end

# ---------------
# OPERATION (12)
# ---------------

function apply(::Repair{12}, poly::Pgon)
  r = rings(poly)

  # fix degeneracy
  oring = first(r)
  outer = if nvertices(oring) == 2
    A, B = vertices(oring)
    P = centroid(Segment(A, B))
    Ring(A, P, B)
  else
    oring
  end

  # remove degenerated rings
  inners = filter(r -> nvertices(r) > 2, r[2:end])

  Pgon([outer; inners]), nothing
end

# ---------------
# OPERATION (13)
# ---------------

function apply(::Repair{13}, poly::Pgon)
  # signarea needs 2D points, which flat gives for LatLon but not for 3D
  (hasholes(poly) && embeddim(flat(vertex(poly, 1))) == 2) || return poly, nothing

  r = rings(poly)

  # a merge can bring another inner ring onto the outer ring
  outer = first(r)
  inners = r[2:end]
  merged = true
  while merged
    merged = false
    for k in eachindex(inners)
      newouter = _merge13(outer, inners[k])
      isnothing(newouter) && continue
      outer = newouter
      deleteat!(inners, k)
      merged = true
      break
    end
  end

  Pgon([outer; inners]), nothing
end

apply(::Repair{13}, poly::Ngon) = poly, nothing

# outer ring with the inner ring spliced in along a shared edge, or nothing
function _merge13(outer::Ring, inner::Ring)
  o = vertices(outer)
  c = vertices(inner)
  n = length(c)

  # walk the inner ring against the outer ring
  d = orientation(inner) == orientation(outer) ? -1 : 1

  # the edges are compared in flat coordinates, as in Repair(8)
  for i in eachindex(o), j in eachindex(c)
    P, Q = flat(o[i]), flat(o[i + 1])
    R, S = flat(c[j]), flat(c[j + d])
    (isapproxzero(signarea(P, Q, R)) && isapproxzero(signarea(P, Q, S))) || continue

    # positions of the inner edge along the outer edge
    u = Q - P
    t(A) = ((A - P) ⋅ u) / (u ⋅ u)
    tₛ, tᵣ = max(t(S), zero(t(S))), min(t(R), one(t(R)))
    (tₛ < tᵣ && !isapproxzero((tᵣ - tₛ) * norm(u))) || continue

    # the shared part ends at vertices of the two edges,
    # go around the inner ring between them
    X = t(S) > 0 ? c[j + d] : o[i]
    Y = t(R) < 1 ? c[j] : o[i + 1]
    points = [o[1:i]; X; [c[j + d * k] for k in 1:n]; Y; o[(i + 1):end]]
    return Ring([p for (k, p) in enumerate(points) if k == 1 || !(p ≈ points[k - 1])])
  end
  nothing
end

# ----------
# FALLBACKS
# ----------

apply(::Repair, geom::Geometry) = geom, nothing

apply(t::Repair, multi::Multi) = Multi([t(g) for g in parent(multi)]), nothing

apply(t::Repair, dom::Domain) = GeometrySet([t(g) for g in dom]), nothing

# -----------
# IO METHODS
# -----------

Base.show(io::IO, ::Repair{K}) where {K} = print(io, "Repair(K: $K)")

function Base.show(io::IO, ::MIME"text/plain", t::Repair{K}) where {K}
  summary(io, t)
  println(io)
  print(io, "└─ K: $K")
end
