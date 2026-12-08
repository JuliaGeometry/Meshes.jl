# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    merge(object₁, object₂, ...)

Merge the objects into a single object.

Meshes are merged into a single mesh, i.e. the vertices
are concatenated and the connectivities are adjusted
accordingly. Geometries are merged into a `Multi`
geometry. Geometries are discretized before they are
merged with meshes. A single object is returned as is.
"""
function Base.merge(m₁::Mesh, m₂::Mesh, ms::Mesh...)
  meshes = [m₁, m₂, ms...]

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

Base.merge(g₁::Geometry, g₂::Geometry, gs::Geometry...) = Multi(reduce(vcat, [_parts(g) for g in [g₁, g₂, gs...]]))

Base.merge(o₁::Union{Geometry,Mesh}, o₂::Union{Geometry,Mesh}, os::Union{Geometry,Mesh}...) =
  merge(map(discretize, [o₁, o₂, os...])...)

Base.merge(object::Union{Geometry,Mesh}) = object

_parts(m::Multi) = parent(m)
_parts(g::Geometry) = [g]
