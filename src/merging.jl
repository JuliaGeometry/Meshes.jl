# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    merge(object₁, object₂)

Merge `object₁` with `object₂`, i.e. concatenate
the vertices and adjust the connectivities accordingly.
"""
function Base.merge(m₁::Mesh, m₂::Mesh)
  v₁ = vertices(m₁)
  v₂ = vertices(m₂)
  t₁ = topology(m₁)
  t₂ = topology(m₂)

  # concatenate vertices
  points = [v₁; v₂]

  # concatenate connectivities
  offset = length(v₁)
  connec₁ = collect(elements(t₁))
  connec₂ = map(elements(t₂)) do e
    PL = pltype(e)
    c = indices(e)
    c′ = ntuple(i -> c[i] + offset, length(c))
    connect(c′, PL)
  end
  connec = [connec₁; connec₂]

  SimpleMesh(points, connec)
end

# merge all meshes at once, pairwise merges copy the result again at each step
function Base.reduce(::typeof(merge), meshes::AbstractVector{<:Mesh})
  length(meshes) < 2 && return foldl(merge, meshes)

  # concatenate vertices
  points = reduce(vcat, [vertices(m) for m in meshes])

  # concatenate connectivities
  offsets = cumsum([0; [nvertices(m) for m in meshes[begin:(end - 1)]]])
  connecs = map(meshes, offsets) do m, offset
    map(elements(topology(m))) do e
      PL = pltype(e)
      c = indices(e)
      c′ = ntuple(i -> c[i] + offset, length(c))
      connect(c′, PL)
    end
  end
  connec = reduce(vcat, connecs)

  SimpleMesh(points, connec)
end

Base.merge(g::Geometry, m::Mesh) = merge(discretize(g), m)

Base.merge(m::Mesh, g::Geometry) = merge(m, discretize(g))

Base.merge(g₁::Geometry, g₂::Geometry) = Multi([g₁, g₂])

Base.merge(m₁::Multi, m₂::Multi) = Multi([parent(m₁); parent(m₂)])

Base.merge(m::Multi, g::Geometry) = Multi([parent(m); g])

Base.merge(g::Geometry, m::Multi) = Multi([g; parent(m)])
